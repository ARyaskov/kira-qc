use super::*;

impl Agg {
    /// Number of reads that reach each 0-based position.
    fn reads_reaching(sorted: &[(u64, u64)], positions: usize) -> Vec<u64> {
        let mut lengths = sorted.iter().copied().rev().peekable();
        let mut reaching = vec![0; positions];
        let mut count = 0;
        for (position, value) in reaching.iter_mut().enumerate().rev() {
            while let Some(&(length, reads)) = lengths.peek() {
                if length <= position as u64 {
                    break;
                }
                count += reads;
                lengths.next();
            }
            *value = count;
        }
        reaching
    }

    pub fn finalize(&self, ctx: &FinalizeContext) -> FinalMetrics {
        self.try_finalize(ctx)
            .expect("inconsistent finalization context")
    }

    pub fn try_finalize(&self, ctx: &FinalizeContext) -> anyhow::Result<FinalMetrics> {
        anyhow::ensure!(
            ctx.mode == self.cfg.mode
                && (!ctx.kmer_enabled || self.cfg.kmer_enabled)
                && self
                    .input_offset
                    .is_none_or(|offset| offset == ctx.encoding.offset()),
            "finalization context does not match collected data"
        );
        self.seq_tracker.ensure_complete()?;
        Ok(self.finish(ctx))
    }

    fn finish(&self, ctx: &FinalizeContext) -> FinalMetrics {
        let lengths = self.length_hist.iter_sorted();
        let min_len = lengths.first().map_or(0, |&(length, _)| length);
        let max_len = lengths.last().map_or(0, |&(length, _)| length);
        let gc_percent = if ctx.mode == Mode::Short {
            let called = self.called_bases;
            (self.gc_bases * 100).checked_div(called).unwrap_or(0)
        } else {
            ((self.gc_bases * 100) + self.total_bases / 2)
                .checked_div(self.total_bases)
                .unwrap_or(0)
        } as u32;

        let basic = BasicStats {
            file_type: "Conventional base calls",
            encoding: match ctx.encoding {
                Encoding::Sanger => Encoding::Sanger.as_str(),
                Encoding::Illumina15 => Encoding::Illumina15.as_str(),
            },
            total_sequences: self.total_reads,
            total_bases: self.total_bases,
            poor_quality_sequences: 0,
            min_len,
            max_len,
            gc_percent,
        };

        let groups = if ctx.mode == Mode::Short {
            make_base_groups(max_len as usize, ctx.nogroup)
        } else {
            Vec::new()
        };

        let (per_base_qual, per_base_qual_status) = if self.cfg.plan.enabled(ModuleId::PerBaseQual)
        {
            self.build_per_base_quality(&groups)
        } else {
            (Vec::new(), Status::Pass)
        };
        let (per_base_content, per_base_content_status) =
            if self.cfg.plan.enabled(ModuleId::PerBaseContent) {
                self.build_per_base_content(&groups)
            } else {
                (Vec::new(), Status::Pass)
            };
        let (per_base_n, per_base_n_status) = if self.cfg.plan.enabled(ModuleId::PerBaseN) {
            self.build_per_base_n(&groups)
        } else {
            (Vec::new(), Status::Pass)
        };
        let (per_tile, per_tile_status) = self
            .per_tile
            .rows_with_missing_policy(&groups, self.cfg.fastqc_compatible);

        let per_seq_qual: Vec<PerSeqQualRow> = self
            .per_seq_mean_q_hist
            .iter()
            .enumerate()
            .filter(|(_, c)| **c > 0)
            .map(|(q, &count)| PerSeqQualRow {
                mean_q: q as u8,
                count,
            })
            .collect();
        let per_seq_qual_status = self.per_seq_quality_status(ctx.mode);

        let (gc_hist, per_seq_gc_status) = if ctx.mode == Mode::Short {
            let hist = self.short_gc.histogram();
            (hist, per_seq_gc::short_status(&hist))
        } else {
            (self.per_seq_gc_hist.map(|count| count as f64), Status::Pass)
        };
        let per_seq_gc: Vec<PerSeqGcRow> = gc_hist
            .iter()
            .enumerate()
            .filter(|(_, c)| ctx.mode == Mode::Short || **c > 0.0)
            .map(|(gc, &count)| PerSeqGcRow {
                gc: gc as u8,
                count,
            })
            .collect();

        let mut per_seq_n = Vec::new();
        let mut per_seq_n_status = Status::Pass;
        if ctx.mode == Mode::Long {
            for (i, &count) in self.per_seq_n_hist.iter().enumerate() {
                if count > 0 {
                    per_seq_n.push(PerSeqNRow {
                        n_percent: i as u8,
                        count,
                    });
                }
            }
            if self.total_reads > 0 {
                let gt20 = self.reads_n_gt20 as f64 / self.total_reads as f64 * 100.0;
                let gt10 = self.reads_n_gt10 as f64 / self.total_reads as f64 * 100.0;
                if gt20 > 5.0 {
                    per_seq_n_status = Status::Fail;
                } else if gt10 > 5.0 {
                    per_seq_n_status = Status::Warn;
                }
            }
        }

        let mut length_dist = Vec::new();
        let mut long_length = None;
        if ctx.mode == Mode::Short {
            for &(length, count) in &lengths {
                if count > 0 {
                    length_dist.push(LengthDistRow { length, count });
                }
            }
        } else {
            long_length = Some(self.build_long_length(&lengths, min_len, max_len));
        }
        let length_dist_status = self.length_status(lengths.len());

        let (duplication, overrepresented, duplication_status, overrep_status, dup_summary) =
            self.build_duplication(ctx);

        let adapter_position_coverage = Self::reads_reaching(
            &lengths,
            self.adapter_deltas
                .len()
                .checked_div(self.adapter_stride)
                .unwrap_or_default()
                .saturating_sub(1),
        );
        let (adapter_content, adapter_status) =
            self.build_adapter_content(ctx, &groups, &adapter_position_coverage);
        let (fastqc_adapter_content, fastqc_adapter_status) =
            self.build_fastqc_adapter_content(ctx, max_len as usize);

        let (kmer_rows, kmer_status) = if ctx.mode == Mode::Short && ctx.kmer_enabled {
            kmer_content::build_rows(&self.kmer_bins, &self.kmer_bin_counts, self.kmer_total, 100)
        } else {
            (Vec::new(), Status::Pass)
        };

        let statuses = Statuses {
            basic: Status::Pass,
            per_base_qual: per_base_qual_status,
            per_tile: per_tile_status,
            per_seq_qual: per_seq_qual_status,
            per_base_content: per_base_content_status,
            per_seq_gc: per_seq_gc_status,
            per_base_n: per_base_n_status,
            length_dist: length_dist_status,
            duplication: duplication_status,
            overrepresented: overrep_status,
            adapter_content: if self.cfg.fastqc_compatible {
                fastqc_adapter_status
            } else {
                adapter_status
            },
            per_seq_n: per_seq_n_status,
            kmer_content: kmer_status,
        };

        FinalMetrics {
            basic,
            fastqc_compatible: self.cfg.fastqc_compatible,
            groups,
            per_base_qual,
            per_tile,
            per_tile_available: self.per_tile.is_available(),
            per_seq_qual,
            per_base_content,
            per_seq_gc,
            per_base_n,
            length_dist,
            duplication,
            duplication_summary: dup_summary,
            overrepresented,
            contaminant_database: self.cfg.contaminants.database().to_string(),
            adapter_content,
            adapter_names: self.cfg.adapters.names(),
            fastqc_adapter_content,
            fastqc_adapter_status,
            adapter_position_coverage,
            per_seq_n,
            long_length,
            long_quality: (ctx.mode == Mode::Long).then(|| self.long.finish(self.total_bases)),
            kmer_rows,
            kmer_sampled_windows: self.kmer_total,
            statuses,
        }
    }

    fn build_per_base_quality(&self, groups: &[BaseGroup]) -> (Vec<PerBaseQualRow>, Status) {
        let mut rows = Vec::with_capacity(groups.len());
        let mut status = Status::Pass;
        for g in groups {
            let mut mean_sum = 0.0;
            let mut positions = 0;
            let mut percentiles = [0.0; 5];
            let mut covered = 0;
            for i in g.range() {
                let Some(h) = self.per_pos_qual.get(i) else {
                    continue;
                };
                let (total, sum) = h.iter().enumerate().fold((0, 0), |(total, sum), (q, &n)| {
                    (total + n, sum + n * q as u64)
                });
                if total != 0 {
                    mean_sum += sum as f64 / total as f64;
                    positions += 1;
                }
                if total > 100 {
                    for (sum, value) in percentiles
                        .iter_mut()
                        .zip(per_base_qual::position_percentiles(h, total))
                    {
                        *sum += value;
                    }
                    covered += 1;
                }
            }
            if positions == 0 {
                continue;
            }
            let mean = mean_sum / positions as f64;
            let [p10, lq, median, uq, p90] = percentiles.map(|v| v / covered as f64);

            // FastQC: warn on lower quartile < 10 or median < 25,
            // fail on lower quartile < 5 or median < 20.
            if lq < 5.0 || median < 20.0 {
                status = Status::Fail;
            } else if (lq < 10.0 || median < 25.0) && status != Status::Fail {
                status = Status::Warn;
            }

            rows.push(PerBaseQualRow {
                group: *g,
                mean,
                median,
                lower_quartile: lq,
                upper_quartile: uq,
                p10,
                p90,
            });
        }
        (rows, status)
    }

    fn build_per_base_content(&self, groups: &[BaseGroup]) -> (Vec<PerBaseContentRow>, Status) {
        let mut rows = Vec::with_capacity(groups.len());
        let mut status = Status::Pass;
        for g in groups {
            let mut acc = BaseCounts::zero();
            for i in g.range() {
                if let Some(bc) = self.per_pos_base.get(i) {
                    acc.add_assign(bc);
                }
            }
            let denom = acc.called();
            if denom == 0 {
                continue;
            }
            let d = denom as f64;
            let a = acc.a as f64 * 100.0 / d;
            let c = acc.c as f64 * 100.0 / d;
            let g_pct = acc.g as f64 * 100.0 / d;
            let t = acc.t as f64 * 100.0 / d;

            // FastQC compares the two complementary pairs, not the distance
            // from 25 %: a GC-rich genome is not a per-base bias.
            let bias = (a - t).abs().max((g_pct - c).abs());
            if bias > 20.0 {
                status = Status::Fail;
            } else if bias > 10.0 && status != Status::Fail {
                status = Status::Warn;
            }

            rows.push(PerBaseContentRow {
                group: *g,
                g: g_pct,
                a,
                t,
                c,
            });
        }
        (rows, status)
    }

    fn build_per_base_n(&self, groups: &[BaseGroup]) -> (Vec<PerBaseNRow>, Status) {
        let mut rows = Vec::with_capacity(groups.len());
        let mut status = Status::Pass;
        for g in groups {
            let mut acc = BaseCounts::zero();
            for i in g.range() {
                if let Some(bc) = self.per_pos_base.get(i) {
                    acc.add_assign(bc);
                }
            }
            let total = acc.total();
            if total == 0 {
                continue;
            }
            let n_percent = acc.n as f64 * 100.0 / total as f64;
            if n_percent > 20.0 {
                status = Status::Fail;
            } else if n_percent > 5.0 && status != Status::Fail {
                status = Status::Warn;
            }
            rows.push(PerBaseNRow {
                group: *g,
                n_percent,
            });
        }
        (rows, status)
    }

    /// FastQC uses the mode of the per-read mean quality distribution.
    fn per_seq_quality_status(&self, mode: Mode) -> Status {
        if self.total_reads == 0 {
            return Status::Pass;
        }
        match mode {
            Mode::Short => {
                let mode_q = self
                    .per_seq_mean_q_hist
                    .iter()
                    .enumerate()
                    .rev()
                    .max_by_key(|(_, c)| **c)
                    .map(|(q, _)| q)
                    .unwrap_or(0);
                if mode_q <= 20 {
                    Status::Fail
                } else if mode_q <= 27 {
                    Status::Warn
                } else {
                    Status::Pass
                }
            }
            Mode::Long => {
                let Some((fail, warn)) = self.long.profile.median_thresholds() else {
                    return Status::Pass;
                };
                let median = quantile_from_hist(&self.per_seq_mean_q_hist, 0.5);
                if median < fail {
                    Status::Fail
                } else if median < warn {
                    Status::Warn
                } else {
                    Status::Pass
                }
            }
        }
    }

    /// FastQC: warn when reads have differing lengths, fail when any read is empty.
    fn length_status(&self, distinct_lengths: usize) -> Status {
        if self.total_reads == 0 {
            return Status::Pass;
        }
        if self.empty_reads > 0 {
            return Status::Fail;
        }
        if self.cfg.mode == Mode::Short && distinct_lengths > 1 {
            Status::Warn
        } else {
            Status::Pass
        }
    }

    fn build_duplication(
        &self,
        ctx: &FinalizeContext,
    ) -> (
        Vec<DuplicationRow>,
        Vec<OverrepRow>,
        Status,
        Status,
        Option<DuplicationSummary>,
    ) {
        if ctx.mode != Mode::Short || self.seq_tracker.is_empty() {
            return (Vec::new(), Vec::new(), Status::Pass, Status::Pass, None);
        }

        let summary = self.seq_tracker.duplication_levels();
        let dup_status = duplication::duplication_status(summary.total_deduplicated_percent);

        if !self.cfg.plan.enabled(ModuleId::Overrepresented) {
            return (
                summary.rows.clone(),
                Vec::new(),
                dup_status,
                Status::Pass,
                Some(summary),
            );
        }
        let window_reads = match summary.strategy {
            DuplicationStrategy::FastQc | DuplicationStrategy::Sample { .. } => self.total_reads,
            _ => summary.observed_reads,
        }
        .max(1);
        let mut overrep = Vec::new();
        for (seq, count, _first) in self.seq_tracker.entries() {
            if u128::from(count) * 1_000 > u128::from(window_reads) {
                let (source, contaminant_matches) = self.cfg.contaminants.attribute(seq);
                overrep.push(OverrepRow {
                    sequence: String::from_utf8_lossy(seq).into_owned(),
                    count,
                    percent: count as f64 * 100.0 / window_reads as f64,
                    source,
                    contaminant_matches,
                });
            }
        }
        overrep.sort_unstable_by(|a, b| {
            b.count
                .cmp(&a.count)
                .then_with(|| a.sequence.cmp(&b.sequence))
        });
        let overrep_status =
            overrepresented::overrep_status(overrep.first().map_or(0.0, |row| row.percent));

        (
            summary.rows.clone(),
            overrep,
            dup_status,
            overrep_status,
            Some(summary),
        )
    }

    fn build_adapter_content(
        &self,
        ctx: &FinalizeContext,
        groups: &[BaseGroup],
        reaching: &[u64],
    ) -> (Vec<AdapterRow>, Status) {
        let stride = self.adapter_stride;
        let mut rows = Vec::new();
        let mut max_percent = 0.0f64;

        if ctx.mode == Mode::Long {
            let total = self.total_reads.max(1);
            let values: Vec<f64> = self
                .adapter_reads_any
                .iter()
                .map(|&c| c as f64 * 100.0 / total as f64)
                .collect();
            for &v in &values {
                if v > max_percent {
                    max_percent = v;
                }
            }
            rows.push(AdapterRow {
                group: BaseGroup { start: 1, end: 1 },
                values,
            });
            return (rows, adapter_content::adapter_status(max_percent));
        }

        if stride == 0 {
            return (rows, Status::Pass);
        }
        let positions_tracked = (self.adapter_deltas.len() / stride).saturating_sub(1);
        let mut running = [0i64; MAX_ADAPTERS];
        for g in groups {
            let mut values = vec![0.0f64; stride];
            let mut positions = 0u32;
            for i in g.range() {
                if i >= positions_tracked {
                    continue;
                }
                for (count, delta) in running
                    .iter_mut()
                    .zip(&self.adapter_deltas[i * stride..(i + 1) * stride])
                {
                    *count += delta;
                }
                // Reads that never reach this position cannot carry adapter
                // there, so they must not dilute the percentage.
                let denom = reaching.get(i).copied().unwrap_or(0);
                if denom == 0 {
                    continue;
                }
                positions += 1;
                let row = &running[..stride];
                for (v, &count) in values.iter_mut().zip(row) {
                    *v += count as f64 * 100.0 / denom as f64;
                }
            }
            if positions == 0 {
                continue;
            }
            for v in values.iter_mut() {
                *v /= positions as f64;
                if *v > max_percent {
                    max_percent = *v;
                }
            }
            rows.push(AdapterRow { group: *g, values });
        }

        (rows, adapter_content::adapter_status(max_percent))
    }

    fn build_fastqc_adapter_content(
        &self,
        ctx: &FinalizeContext,
        max_len: usize,
    ) -> (Vec<AdapterRow>, Status) {
        let stride = self.adapter_stride;
        if ctx.mode != Mode::Short || stride == 0 || self.total_reads == 0 {
            return (Vec::new(), Status::Pass);
        }
        if max_len <= self.longest_adapter_probe {
            return (Vec::new(), Status::Fail);
        }
        let positions = max_len - self.longest_adapter_probe + 1;
        let mut running = [0u64; MAX_ADAPTERS];
        let mut maximum = 0.0_f64;
        let mut rows = Vec::new();
        for group in make_base_groups(positions, ctx.nogroup) {
            let mut sums = [0.0_f64; MAX_ADAPTERS];
            for position in group.range() {
                for adapter in 0..stride {
                    running[adapter] += self
                        .adapter_compat_starts
                        .get(position * stride + adapter)
                        .copied()
                        .unwrap_or(0);
                    sums[adapter] += 100.0 * running[adapter] as f64 / self.total_reads as f64;
                }
            }
            let values = sums[..stride]
                .iter()
                .map(|sum| sum / group.range().len() as f64)
                .collect::<Vec<_>>();
            for &value in &values {
                maximum = maximum.max(value);
            }
            rows.push(AdapterRow { group, values });
        }
        (rows, adapter_content::adapter_status(maximum))
    }

    fn build_long_length(&self, sorted: &[(u64, u64)], min: u64, max: u64) -> LongLengthSummary {
        let mut bins = [0u64; LONG_LENGTH_LABELS.len()];
        let mut lower = None;
        let mut upper = None;
        let mut cumulative_reads = 0;
        let median_rank = self.total_reads.div_ceil(2);
        for &(len, count) in sorted {
            bins[long_len_bin(len)] += count;
            cumulative_reads += count;
            if cumulative_reads >= median_rank {
                lower.get_or_insert(len);
            }
            if cumulative_reads > self.total_reads / 2 {
                upper.get_or_insert(len);
            }
        }
        let total_bases = self.total_bases;
        let targets = LONG_NX_PERCENTILES
            .map(|p| (u128::from(total_bases) * u128::from(p)).div_ceil(100) as u64);
        let mut nx = [0; LONG_NX_PERCENTILES.len()];
        let mut lx = [0; LONG_NX_PERCENTILES.len()];
        let mut next = 0;
        let mut cumulative_bases = 0;
        let mut cumulative_reads = 0;
        if total_bases != 0 {
            for &(len, count) in sorted.iter().rev() {
                let previous_bases = cumulative_bases;
                cumulative_bases += len * count;
                while next < targets.len() && cumulative_bases >= targets[next] {
                    nx[next] = len;
                    lx[next] = cumulative_reads + (targets[next] - previous_bases).div_ceil(len);
                    next += 1;
                }
                if next == targets.len() {
                    break;
                }
                cumulative_reads += count;
            }
        }
        let mean = if self.total_reads == 0 {
            0.0
        } else {
            total_bases as f64 / self.total_reads as f64
        };

        LongLengthSummary {
            bins: LONG_LENGTH_LABELS
                .iter()
                .enumerate()
                .map(|(i, l)| ((*l).to_string(), bins[i]))
                .collect(),
            mean,
            median: (lower.unwrap_or(0) + upper.unwrap_or(0)) as f64 / 2.0,
            n50: nx[2],
            n90: nx[4],
            nx,
            l50: lx[2],
            l90: lx[4],
            min,
            max,
            total_bases,
        }
    }
}
