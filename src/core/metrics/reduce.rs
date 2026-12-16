use super::*;

impl Agg {
    /// Keep the larger arena and reindex only the smaller set of keys.
    pub(crate) fn merge_owned(&mut self, mut other: Self) {
        if self.seq_tracker.distinct() < other.seq_tracker.distinct() {
            std::mem::swap(&mut self.seq_tracker, &mut other.seq_tracker);
        }
        self.seq_tracker.reserve_batch(other.seq_tracker.distinct());
        self.merge_compatible(&other);
    }

    pub fn merge(&mut self, other: &Agg) {
        self.try_merge(other).expect("incompatible aggregates");
    }

    pub fn try_merge(&mut self, other: &Agg) -> anyhow::Result<()> {
        let a = &self.cfg;
        let b = &other.cfg;
        anyhow::ensure!(
            a.mode == b.mode
                && a.plan == b.plan
                && a.kmer_enabled == b.kmer_enabled
                && a.dup_window == b.dup_window
                && a.dup_length == b.dup_length
                && a.duplication_strategy == b.duplication_strategy
                && a.fastqc_compatible == b.fastqc_compatible
                && a.seq_tracking_enabled == b.seq_tracking_enabled
                && a.per_tile_enabled == b.per_tile_enabled
                && a.adapter_enabled == b.adapter_enabled
                && a.adapters.equivalent(&b.adapters)
                && a.contaminants.database() == b.contaminants.database()
                && self.long.profile == other.long.profile
                && self
                    .input_offset
                    .zip(other.input_offset)
                    .is_none_or(|(x, y)| x == y),
            "incompatible analysis settings or quality encoding"
        );
        anyhow::ensure!(
            a.duplication_strategy != DuplicationStrategy::FastQc || !a.seq_tracking_enabled,
            "ordered FastQC sequence tracking requires one input stream"
        );
        self.merge_compatible(other);
        Ok(())
    }

    fn merge_compatible(&mut self, other: &Agg) {
        self.input_offset = self.input_offset.or(other.input_offset);
        self.total_reads += other.total_reads;
        self.total_bases += other.total_bases;
        self.gc_bases += other.gc_bases;
        self.called_bases += other.called_bases;
        self.n_bases += other.n_bases;
        self.empty_reads += other.empty_reads;
        self.length_hist.merge(&other.length_hist);

        if self.per_pos_qual.len() < other.per_pos_qual.len() {
            self.per_pos_qual
                .resize(other.per_pos_qual.len(), [0u64; MAX_Q + 1]);
        }
        if self.per_pos_base.len() < other.per_pos_base.len() {
            self.per_pos_base
                .resize(other.per_pos_base.len(), BaseCounts::zero());
        }
        for (i, hist) in other.per_pos_qual.iter().enumerate() {
            let target = &mut self.per_pos_qual[i];
            for q in 0..=MAX_Q {
                target[q] += hist[q];
            }
        }
        for (i, bc) in other.per_pos_base.iter().enumerate() {
            self.per_pos_base[i].add_assign(bc);
        }
        for i in 0..self.per_seq_mean_q_hist.len() {
            self.per_seq_mean_q_hist[i] += other.per_seq_mean_q_hist[i];
        }
        self.short_gc.merge(&other.short_gc);
        for i in 0..self.per_seq_gc_hist.len() {
            self.per_seq_gc_hist[i] += other.per_seq_gc_hist[i];
        }
        for i in 0..self.per_seq_n_hist.len() {
            self.per_seq_n_hist[i] += other.per_seq_n_hist[i];
        }
        self.reads_n_gt10 += other.reads_n_gt10;
        self.reads_n_gt20 += other.reads_n_gt20;

        match self.cfg.mode {
            Mode::Short => {
                self.seq_tracker.merge(&other.seq_tracker);
                self.per_tile.merge(&other.per_tile);
                if self.adapter_deltas.len() < other.adapter_deltas.len() {
                    self.adapter_deltas.resize(other.adapter_deltas.len(), 0);
                }
                for (t, &s) in self.adapter_deltas.iter_mut().zip(&other.adapter_deltas) {
                    *t += s;
                }
                if self.adapter_compat_starts.len() < other.adapter_compat_starts.len() {
                    self.adapter_compat_starts
                        .resize(other.adapter_compat_starts.len(), 0);
                }
                for (target, other) in self
                    .adapter_compat_starts
                    .iter_mut()
                    .zip(&other.adapter_compat_starts)
                {
                    *target += other;
                }
                if self.cfg.kmer_enabled && !other.kmer_bins.is_empty() {
                    for b in 0..kmer_content::BINS {
                        self.kmer_bins[b].merge(&other.kmer_bins[b]);
                        self.kmer_bin_counts[b] += other.kmer_bin_counts[b];
                    }
                    self.kmer_total += other.kmer_total;
                }
            }
            Mode::Long => {
                self.long.merge(&other.long);
                for (t, &s) in self
                    .adapter_reads_any
                    .iter_mut()
                    .zip(&other.adapter_reads_any)
                {
                    *t += s;
                }
            }
        }
    }
}
