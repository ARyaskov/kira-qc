use super::*;

impl Agg {
    /// Short-read path: one fused pass over sequence and quality feeds the
    /// per-position accumulators, the base composition and the mean quality.
    pub(super) fn update_short(
        &mut self,
        read: &ReadView<'_>,
        len: usize,
        phred_offset: u8,
        read_index: u64,
        timing: Option<&mut UpdateTimings>,
        packed: Option<(usize, Option<u64>)>,
    ) {
        let plan = self.cfg.plan;
        if plan.enabled(ModuleId::PerBaseQual) && self.per_pos_qual.len() < len {
            self.per_pos_qual.resize(len, [0u64; MAX_Q + 1]);
        }
        if plan.position_bases() && self.per_pos_base.len() < len {
            self.per_pos_base.resize(len, BaseCounts::zero());
        }

        let seq = &read.seq[..len];
        let qual = &read.qual[..len];
        let mut ungrouped = BaseCounts::zero();
        let mut called = len as u64;

        let gc_model_len = per_seq_gc::model_length(len);
        let mut gc_prefix = 0;
        let mut gc: u64 = 0;
        let mut n_count: u64 = 0;
        let mut sum_q: u64 = 0;

        let tile_key = packed.map_or_else(|| read.tile.map(u64::from), |(_, tile)| tile);
        let mut tile = tile_key
            .filter(|_| self.cfg.per_tile_enabled)
            .and_then(|key| self.per_tile.prepare(key, len));
        for i in 0..len {
            let bc = self.per_pos_base.get_mut(i).unwrap_or(&mut ungrouped);
            match BASE_LUT[(seq[i] & 0xDF) as usize] {
                0 => bc.a += 1,
                1 => {
                    bc.c += 1;
                    gc += 1;
                }
                2 => {
                    bc.g += 1;
                    gc += 1;
                }
                3 => bc.t += 1,
                4 => {
                    bc.n += 1;
                    n_count += 1;
                }
                _ => called -= 1,
            }

            if i + 1 == gc_model_len {
                gc_prefix = gc as usize;
            }

            let q = (qual[i].saturating_sub(phred_offset) as usize).min(MAX_Q);
            if let Some(acc) = tile.as_deref_mut() {
                acc.observe(i, q as u64);
            }
            if let Some(hist) = self.per_pos_qual.get_mut(i) {
                hist[q] += 1;
            }
            sum_q += q as u64;
        }

        self.called_bases += called - n_count;
        self.gc_bases += gc;
        self.n_bases += n_count;

        // FastQC averages Phred scores arithmetically for short reads.
        let mean_q = sum_q / len as u64;
        self.per_seq_mean_q_hist[(mean_q as usize).min(MAX_Q)] += 1;

        if plan.enabled(ModuleId::PerSeqGc) {
            self.short_gc.add(gc_model_len, gc_prefix);
        }

        let stride = self.adapter_stride;
        if stride != 0 {
            let cells = (len + 1) * stride;
            if self.adapter_deltas.len() < cells {
                self.adapter_deltas.resize(cells, 0);
            }
            let max_len = packed
                .map(|(max, _)| max)
                .unwrap_or_else(|| self.adapter_deltas.len() / stride - 1);
            let fastqc_limit = (max_len > self.longest_adapter_probe)
                .then(|| max_len - self.longest_adapter_probe);
            let mut starts = [None; MAX_ADAPTERS];
            let starts = &mut starts[..stride];
            self.cfg.adapters.first_matches(read.seq, starts);
            for (adapter, &start) in starts.iter().enumerate() {
                if let Some(start) = start {
                    self.adapter_deltas[start * stride + adapter] += 1;
                    self.adapter_deltas[len * stride + adapter] -= 1;
                    if fastqc_limit.is_some_and(|last| start <= last) {
                        let cell = start * stride + adapter;
                        if self.adapter_compat_starts.len() <= cell {
                            self.adapter_compat_starts.resize(cell + 1, 0);
                        }
                        self.adapter_compat_starts[cell] += 1;
                    }
                }
            }
        }

        if self.cfg.seq_tracking_enabled && self.in_dup_window(read_index) {
            self.seq_tracker.add(read.seq, read_index);
        }

        if self.cfg.kmer_enabled && len >= kmer_content::K {
            kmer_content::sample_kmer(
                read.seq,
                read_index,
                &mut self.kmer_bins,
                &mut self.kmer_bin_counts,
                &mut self.kmer_total,
                timing,
            );
        } else {
            let _ = timing;
        }
    }

    /// Long-read path: no per-position modules, and read quality is the Phred
    /// score of the mean error probability rather than the mean Phred score.
    pub(super) fn update_long(&mut self, read: &ReadView<'_>, len: usize, phred_offset: u8) {
        let (_a, c, g, _t, n) = simd::count_bases(read.seq);
        let gc = c as u64 + g as u64;
        let n_count = n as u64;
        self.gc_bases += gc;
        self.n_bases += n_count;

        let score = self.long.observe(read.qual, phred_offset);
        self.per_seq_mean_q_hist[score] += 1;
        let gc_percent = ((gc * 100) + (len as u64 / 2)) / len as u64;
        self.per_seq_gc_hist[(gc_percent as usize).min(100)] += 1;

        let n_percent = ((n_count * 100) + (len as u64 / 2)) / len as u64;
        self.per_seq_n_hist[n_percent.min(100) as usize] += 1;
        if n_count * 100 > len as u64 * 20 {
            self.reads_n_gt20 += 1;
        }
        if n_count * 100 > len as u64 * 10 {
            self.reads_n_gt10 += 1;
        }

        let n_adapters = self.adapter_stride;
        if n_adapters == 0 {
            return;
        }
        let mut hits = [false; MAX_ADAPTERS];
        self.cfg
            .adapters
            .scan_any(read.seq, &mut hits[..n_adapters]);
        for (i, hit) in hits[..n_adapters].iter().enumerate() {
            if *hit {
                self.adapter_reads_any[i] += 1;
            }
        }
    }

    #[inline]
    fn in_dup_window(&self, read_index: u64) -> bool {
        self.cfg.duplication_strategy != DuplicationStrategy::Prefix
            || self.cfg.dup_window == 0
            || read_index < self.cfg.dup_window
    }
}
