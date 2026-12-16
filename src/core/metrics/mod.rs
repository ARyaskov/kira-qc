mod collect;
mod finalize;
mod long_quality;
mod reduce;
use crate::core::analysis_plan::{AnalysisPlan, ModuleId};
use crate::core::fastq::ReadView;
use crate::core::model::{
    BaseGroup, Encoding, FinalizeContext, LengthHistogram, MAX_Q, Mode, QualHist, Status,
    error_probability_table, make_base_groups, mean_q_from_error_sum, quantile_from_hist,
};
use crate::simd;
use std::sync::Arc;
use std::time::Duration;

pub mod adapter_content;
pub mod basic;
pub mod duplication;
pub mod kmer_content;
pub mod length_dist;
pub mod overrepresented;
pub mod per_base_content;
pub mod per_base_n;
pub mod per_base_qual;
pub mod per_seq_gc;
pub mod per_seq_n;
pub mod per_seq_qual;
pub mod per_tile_qual;

pub use adapter_content::{Adapter, AdapterRow, AdapterSet, MAX_ADAPTERS};
pub use basic::BasicStats;
pub use duplication::{
    DEFAULT_DUP_WINDOW, DuplicationRow, DuplicationStrategy, DuplicationSummary, OverrepRow,
    SeqTracker,
};
pub use kmer_content::KmerRow;
pub use length_dist::{
    LONG_NX_PERCENTILES, LONG_QUALITY_THRESHOLDS, LengthDistRow, LongLengthSummary,
    LongQualitySummary, LongReadProfile,
};
pub use overrepresented::ContaminantList;
pub use per_base_content::PerBaseContentRow;
pub use per_base_n::PerBaseNRow;
pub use per_base_qual::PerBaseQualRow;
pub use per_seq_gc::PerSeqGcRow;
pub use per_seq_n::PerSeqNRow;
pub use per_seq_qual::PerSeqQualRow;
pub use per_tile_qual::{PerTileQual, PerTileRow};

#[derive(Clone, Debug, Default)]
pub struct BaseCounts {
    pub a: u64,
    pub c: u64,
    pub g: u64,
    pub t: u64,
    pub n: u64,
}

impl BaseCounts {
    fn zero() -> Self {
        Self::default()
    }

    fn add_assign(&mut self, other: &BaseCounts) {
        self.a += other.a;
        self.c += other.c;
        self.g += other.g;
        self.t += other.t;
        self.n += other.n;
    }

    fn called(&self) -> u64 {
        self.a + self.c + self.g + self.t
    }

    fn total(&self) -> u64 {
        self.called() + self.n
    }
}

/// Optional per-worker timing breakdown, gated on `KIRA_STATS=1`.
#[derive(Clone, Debug, Default)]
pub struct UpdateTimings {
    pub kmer: Duration,
    pub kmer_updates: u64,
}

#[derive(Clone, Debug)]
pub struct AggConfig {
    pub plan: AnalysisPlan,
    pub mode: Mode,
    /// K-mer content is opt-in.
    pub kmer_enabled: bool,
    /// Reads fed to the duplication estimator; 0 means "every read".
    pub dup_window: u64,
    pub dup_length: u16,
    pub duplication_strategy: DuplicationStrategy,
    pub fastqc_compatible: bool,
    pub seq_tracking_enabled: bool,
    pub adapter_enabled: bool,
    /// Collect per-tile quality when read headers carry tile numbers.
    pub per_tile_enabled: bool,
    pub adapters: Arc<AdapterSet>,
    pub contaminants: Arc<ContaminantList>,
}

impl AggConfig {
    pub fn defaults_for(mode: Mode) -> Self {
        Self {
            mode,
            plan: AnalysisPlan::new(mode, true, &[]),
            kmer_enabled: false,
            dup_window: DEFAULT_DUP_WINDOW,
            dup_length: duplication::DUP_TRUNCATE_TO as u16,
            duplication_strategy: DuplicationStrategy::Prefix,
            fastqc_compatible: false,
            seq_tracking_enabled: true,
            adapter_enabled: true,
            per_tile_enabled: mode == Mode::Short,
            adapters: AdapterSet::default_for(mode),
            contaminants: ContaminantList::builtin(),
        }
    }
}

impl Default for AggConfig {
    fn default() -> Self {
        Self::defaults_for(Mode::Short)
    }
}

#[derive(Clone, Debug)]
pub struct Agg {
    pub(crate) cfg: AggConfig,
    input_offset: Option<u8>,
    pub total_reads: u64,
    pub total_bases: u64,
    pub gc_bases: u64,
    called_bases: u64,
    pub n_bases: u64,
    pub empty_reads: u64,
    pub length_hist: LengthHistogram,
    pub per_pos_qual: Vec<QualHist>,
    pub per_pos_base: Vec<BaseCounts>,
    pub per_seq_mean_q_hist: Vec<u64>,
    pub per_seq_gc_hist: [u64; 101],
    short_gc: per_seq_gc::ShortGc,
    long: long_quality::LongQuality,
    pub per_seq_n_hist: [u64; 101],
    pub reads_n_gt10: u64,
    pub reads_n_gt20: u64,
    /// Flat matrix of interval boundaries, with one extra position for closing events.
    adapter_deltas: Vec<i64>,
    adapter_compat_starts: Vec<u64>,
    longest_adapter_probe: usize,
    pub adapter_stride: usize,
    pub adapter_reads_any: Vec<u64>,
    pub seq_tracker: SeqTracker,
    pub per_tile: PerTileQual,
    pub kmer_bins: Vec<kmer_content::BinCounts>,
    pub kmer_bin_counts: [u64; kmer_content::BINS],
    pub kmer_total: u64,
}

/// Base slot lookup: 0=A 1=C 2=G 3=T 4=N 5=other.
const fn build_base_lut() -> [u8; 256] {
    let mut lut = [5u8; 256];
    lut[b'A' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b'N' as usize] = 4;
    lut
}
static BASE_LUT: [u8; 256] = build_base_lut();

impl Agg {
    pub fn new(cfg: AggConfig) -> Self {
        Self::try_new(cfg).expect("invalid aggregate configuration")
    }

    pub fn config(&self) -> &AggConfig {
        &self.cfg
    }

    pub fn try_new(cfg: AggConfig) -> anyhow::Result<Self> {
        anyhow::ensure!(
            (1..=duplication::MAX_DUP_LENGTH).contains(&cfg.dup_length),
            "invalid duplication key length"
        );
        if let DuplicationStrategy::Sample { percent } = cfg.duplication_strategy {
            anyhow::ensure!((1..=100).contains(&percent), "invalid sampling percentage");
        }
        anyhow::ensure!(
            !cfg.kmer_enabled || (cfg.mode == Mode::Short && !cfg!(feature = "no-kmer")),
            "k-mer analysis is unavailable"
        );
        Ok(Self::from_config(cfg))
    }

    fn from_config(cfg: AggConfig) -> Self {
        let kmer_bins = if cfg.mode == Mode::Short && cfg.kmer_enabled {
            (0..kmer_content::BINS)
                .map(|_| kmer_content::BinCounts::new())
                .collect()
        } else {
            Vec::new()
        };
        let stride = if cfg.adapter_enabled {
            cfg.adapters.len()
        } else {
            0
        };
        let adapter_reads_any = vec![0u64; stride];
        let longest_adapter_probe = cfg.adapters.longest_probe();
        let long = long_quality::LongQuality::new(cfg.mode);
        let seq_tracker = SeqTracker::for_strategy(cfg.dup_length, cfg.duplication_strategy);
        Self {
            cfg,
            input_offset: None,
            total_reads: 0,
            total_bases: 0,
            gc_bases: 0,
            called_bases: 0,
            n_bases: 0,
            empty_reads: 0,
            length_hist: LengthHistogram::new(),
            per_pos_qual: Vec::new(),
            per_pos_base: Vec::new(),
            per_seq_mean_q_hist: vec![0u64; MAX_Q + 1],
            per_seq_gc_hist: [0u64; 101],
            short_gc: per_seq_gc::ShortGc::default(),
            long,
            per_seq_n_hist: [0u64; 101],
            reads_n_gt10: 0,
            reads_n_gt20: 0,
            adapter_deltas: Vec::new(),
            adapter_compat_starts: Vec::new(),
            longest_adapter_probe,
            adapter_stride: stride,
            adapter_reads_any,
            seq_tracker,
            per_tile: PerTileQual::new(),
            kmer_bins,
            kmer_bin_counts: [0u64; kmer_content::BINS],
            kmer_total: 0,
        }
    }

    pub(crate) fn with_long_profile(mut self, profile: LongReadProfile) -> Self {
        self.long.profile = profile;
        self
    }

    pub fn mode(&self) -> Mode {
        self.cfg.mode
    }

    pub fn update_read(&mut self, read: &ReadView<'_>, phred_offset: u8, read_index: u64) {
        self.try_update_read(read, phred_offset, read_index)
            .expect("invalid read");
    }

    pub fn try_update_read(
        &mut self,
        read: &ReadView<'_>,
        phred_offset: u8,
        read_index: u64,
    ) -> anyhow::Result<()> {
        self.validate_read(read, phred_offset)?;
        self.update_read_with_timings(read, phred_offset, read_index, None, None);
        Ok(())
    }

    fn validate_read(&self, read: &ReadView<'_>, offset: u8) -> anyhow::Result<()> {
        anyhow::ensure!(
            matches!(offset, 33 | 64)
                && self.input_offset.is_none_or(|existing| existing == offset),
            "invalid or inconsistent quality offset"
        );
        anyhow::ensure!(
            read.qual.iter().all(|q| (offset..=126).contains(q)),
            "quality outside selected encoding"
        );
        Ok(())
    }

    pub fn update_read_timed(
        &mut self,
        read: &ReadView<'_>,
        phred_offset: u8,
        read_index: u64,
        timing: &mut UpdateTimings,
    ) {
        self.validate_read(read, phred_offset)
            .expect("invalid read");
        self.update_read_with_timings(read, phred_offset, read_index, Some(timing), None);
    }

    pub(crate) fn update_read_with_timings(
        &mut self,
        read: &ReadView<'_>,
        phred_offset: u8,
        read_index: u64,
        timing: Option<&mut UpdateTimings>,
        packed: Option<(usize, Option<u64>)>,
    ) {
        self.input_offset = Some(phred_offset);
        let len = read.seq.len();

        // Zero-length records still count towards the library, and a length of
        // zero is what makes the length-distribution module fail.
        self.total_reads += 1;
        self.length_hist.add(len);
        if len == 0 {
            self.empty_reads += 1;
            return;
        }
        self.total_bases += len as u64;

        match self.cfg.mode {
            Mode::Short => self.update_short(read, len, phred_offset, read_index, timing, packed),
            Mode::Long => self.update_long(read, len, phred_offset),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Statuses {
    pub basic: Status,
    pub per_base_qual: Status,
    pub per_tile: Status,
    pub per_seq_qual: Status,
    pub per_base_content: Status,
    pub per_seq_gc: Status,
    pub per_base_n: Status,
    pub length_dist: Status,
    pub duplication: Status,
    pub overrepresented: Status,
    pub adapter_content: Status,
    pub per_seq_n: Status,
    pub kmer_content: Status,
}

pub struct FinalMetrics {
    pub basic: BasicStats,
    pub fastqc_compatible: bool,
    pub groups: Vec<BaseGroup>,
    pub per_base_qual: Vec<PerBaseQualRow>,
    pub per_tile: Vec<PerTileRow>,
    pub per_tile_available: bool,
    pub per_seq_qual: Vec<PerSeqQualRow>,
    pub per_base_content: Vec<PerBaseContentRow>,
    pub per_seq_gc: Vec<PerSeqGcRow>,
    pub per_base_n: Vec<PerBaseNRow>,
    pub length_dist: Vec<LengthDistRow>,
    pub duplication: Vec<DuplicationRow>,
    pub duplication_summary: Option<DuplicationSummary>,
    pub overrepresented: Vec<OverrepRow>,
    pub contaminant_database: String,
    pub adapter_content: Vec<AdapterRow>,
    pub adapter_names: Vec<String>,
    pub fastqc_adapter_content: Vec<AdapterRow>,
    pub fastqc_adapter_status: Status,
    /// Number of reads reaching each position, indexed from zero.
    pub adapter_position_coverage: Vec<u64>,
    pub per_seq_n: Vec<PerSeqNRow>,
    pub long_length: Option<LongLengthSummary>,
    pub long_quality: Option<LongQualitySummary>,
    pub kmer_rows: Vec<KmerRow>,
    pub kmer_sampled_windows: u64,
    pub statuses: Statuses,
}

const LONG_LENGTH_LABELS: [&str; 9] = [
    "0",
    "1-9",
    "10-99",
    "100-999",
    "1k-9.9k",
    "10k-99k",
    "100k-999k",
    "1M-9.9M",
    "10M+",
];

fn long_len_bin(len: u64) -> usize {
    match len {
        0 => 0,
        1..=9 => 1,
        10..=99 => 2,
        100..=999 => 3,
        1_000..=9_999 => 4,
        10_000..=99_999 => 5,
        100_000..=999_999 => 6,
        1_000_000..=9_999_999 => 7,
        _ => 8,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ctx(mode: Mode) -> FinalizeContext {
        FinalizeContext {
            encoding: Encoding::Sanger,
            encoding_source: "explicit",
            encoding_ambiguous: false,
            file_name: "test.fastq".into(),
            source_filename: "test.fastq".into(),
            sample_name: "test".into(),
            mode,
            nogroup: false,
            kmer_enabled: false,
            dup_window_reads: 0,
            dup_window_complete: true,
            ignored_modules: Vec::new(),
        }
    }

    fn agg(mode: Mode) -> Agg {
        let mut cfg = AggConfig::defaults_for(mode);
        cfg.dup_window = 0;
        Agg::new(cfg)
    }

    fn q(score: u8, len: usize) -> Vec<u8> {
        vec![33 + score; len]
    }

    #[test]
    fn gc_rich_library_is_not_a_per_base_bias() {
        // 67 % GC, but each read is paired with its complement so A==T and
        // G==C at every position. FastQC calls this a pass; the old
        // distance-from-25 % rule called it a fail.
        let mut a = agg(Mode::Short);
        let seq = b"GCGCATGCGCAT";
        let complement = b"CGCGTACGCGTA";
        let qual = q(35, seq.len());
        for i in 0..1000u64 {
            let read = if i % 2 == 0 { seq } else { complement };
            a.update_read(&ReadView::new(read, &qual), 33, i);
        }
        let m = a.finalize(&ctx(Mode::Short));
        assert_eq!(m.statuses.per_base_content, Status::Pass);
    }

    #[test]
    fn strand_bias_is_still_caught() {
        let mut a = agg(Mode::Short);
        let seq = b"AAAAAAAAAAAA";
        let qual = q(35, seq.len());
        for i in 0..100u64 {
            a.update_read(&ReadView::new(seq, &qual), 33, i);
        }
        let m = a.finalize(&ctx(Mode::Short));
        assert_eq!(m.statuses.per_base_content, Status::Fail);
    }

    #[test]
    fn unique_library_passes_duplication() {
        let mut a = agg(Mode::Short);
        let qual = q(35, 40);
        for i in 0..5000u64 {
            let seq = format!("{:A>40}", i);
            a.update_read(&ReadView::new(seq.as_bytes(), &qual), 33, i);
        }
        let m = a.finalize(&ctx(Mode::Short));
        assert_eq!(m.statuses.duplication, Status::Pass);
        let s = m.duplication_summary.unwrap();
        assert!((s.total_deduplicated_percent - 100.0).abs() < 1e-9);
    }

    #[test]
    fn duplicated_library_fails() {
        let mut a = agg(Mode::Short);
        let qual = q(35, 12);
        for i in 0..1000u64 {
            a.update_read(&ReadView::new(b"ACGTACGTACGT", &qual), 33, i);
        }
        let m = a.finalize(&ctx(Mode::Short));
        assert_eq!(m.statuses.duplication, Status::Fail);
        assert_eq!(m.statuses.overrepresented, Status::Fail);
        assert_eq!(m.overrepresented.len(), 1);
        assert!((m.overrepresented[0].percent - 100.0).abs() < 1e-9);
    }

    #[test]
    fn checked_api_rejects_malformed_reads_and_incompatible_reductions() {
        assert!(ReadView::try_new(b"AC", b"!").is_err());
        let mut a = agg(Mode::Short);
        let read = ReadView::new(b"AC", b"!!");
        assert!(a.try_update_read(&read, 64, 0).is_err());
        assert_eq!(a.total_reads, 0);
        a.try_update_read(&read, 33, 0).unwrap();
        assert!(a.try_merge(&agg(Mode::Long)).is_err());
        let mut b = agg(Mode::Short);
        b.cfg.dup_length = 20;
        assert!(a.try_merge(&b).is_err());
        assert_eq!(a.total_reads, 1);
        assert!(a.try_finalize(&ctx(Mode::Long)).is_err());
        let cfg = AggConfig {
            dup_length: u16::MAX,
            ..Default::default()
        };
        assert!(Agg::try_new(cfg).is_err());
    }

    #[test]
    fn rolling_adapter_totals_follow_group_boundaries_and_read_ends() {
        let mut agg = agg(Mode::Short);
        for (idx, len) in [120, 215, 300].into_iter().enumerate() {
            let mut seq = vec![b'C'; len];
            seq[90..102].copy_from_slice(b"AGATCGGAAGAG");
            agg.update_read(&ReadView::new(&seq, &q(31, len)), 33, idx as u64);
        }
        let metrics = agg.finalize(&ctx(Mode::Short));
        assert_eq!(metrics.adapter_position_coverage[120], 2);
        for row in metrics.adapter_content {
            let cycles = row.group.range();
            let expected =
                100.0 * cycles.clone().filter(|&i| i >= 90).count() as f64 / cycles.len() as f64;
            assert!((row.values[0] - expected).abs() < 1e-9);
        }
    }

    #[test]
    fn empty_reads_fail_length_module() {
        let mut a = agg(Mode::Short);
        let qual = q(35, 10);
        a.update_read(&ReadView::new(b"ACGTACGTAC", &qual), 33, 0);
        a.update_read(&ReadView::new(b"", b""), 33, 1);
        let m = a.finalize(&ctx(Mode::Short));
        assert_eq!(m.statuses.length_dist, Status::Fail);
        assert_eq!(m.basic.total_sequences, 2);
    }

    #[test]
    fn variable_lengths_warn() {
        let mut a = agg(Mode::Short);
        a.update_read(&ReadView::new(b"ACGTACGTAC", &q(35, 10)), 33, 0);
        a.update_read(&ReadView::new(b"ACGTACGT", &q(35, 8)), 33, 1);
        let m = a.finalize(&ctx(Mode::Short));
        assert_eq!(m.statuses.length_dist, Status::Warn);
    }

    #[test]
    fn per_base_quality_uses_quartiles() {
        let mut a = agg(Mode::Short);
        for i in 0..101u64 {
            a.update_read(&ReadView::new(b"ACGT", &q(30, 4)), 33, i);
        }
        let m = a.finalize(&ctx(Mode::Short));
        assert_eq!(m.statuses.per_base_qual, Status::Pass);

        let mut b = agg(Mode::Short);
        for i in 0..101u64 {
            b.update_read(&ReadView::new(b"ACGT", &q(4, 4)), 33, i);
        }
        let m2 = b.finalize(&ctx(Mode::Short));
        assert_eq!(m2.statuses.per_base_qual, Status::Fail);
    }

    #[test]
    fn owned_reduction_keeps_larger_arena_and_combines_case_variants() {
        let mut left = agg(Mode::Short);
        let mut right = agg(Mode::Short);
        left.seq_tracker.add(b"actg", 0);
        for (i, seq) in [b"ACTG", b"GCAT", b"TGCA"].iter().enumerate() {
            right.seq_tracker.add(*seq, i as u64 + 1);
        }
        left.merge_owned(right);
        assert_eq!(left.seq_tracker.entries_sorted()[0], (&b"ACTG"[..], 2, 0));
        assert_eq!(left.seq_tracker.distinct(), 3);
    }

    #[test]
    fn merge_matches_single_threaded_result() {
        let qual = q(30, 12);
        let seqs: Vec<Vec<u8>> = (0..200u64)
            .map(|i| format!("{:A>12}", i % 50).into_bytes())
            .collect();

        let mut single = agg(Mode::Short);
        for (i, s) in seqs.iter().enumerate() {
            single.update_read(&ReadView::new(s, &qual), 33, i as u64);
        }

        let mut first = agg(Mode::Short);
        let mut second = agg(Mode::Short);
        for (i, s) in seqs.iter().enumerate() {
            if i % 2 == 0 {
                first.update_read(&ReadView::new(s, &qual), 33, i as u64);
            } else {
                second.update_read(&ReadView::new(s, &qual), 33, i as u64);
            }
        }
        first.merge(&second);

        let a = single.finalize(&ctx(Mode::Short));
        let b = first.finalize(&ctx(Mode::Short));
        assert_eq!(a.basic.total_sequences, b.basic.total_sequences);
        assert_eq!(a.basic.gc_percent, b.basic.gc_percent);
        assert_eq!(
            a.duplication_summary.unwrap().total_deduplicated_percent,
            b.duplication_summary.unwrap().total_deduplicated_percent
        );
        assert_eq!(a.overrepresented.len(), b.overrepresented.len());
    }

    #[test]
    fn long_mode_quality_uses_error_probabilities() {
        let mut a = agg(Mode::Long);
        // Half the bases at Q30, half at Q10. The arithmetic mean would be 20;
        // the error-probability mean is about 13.
        let mut qual = vec![33 + 30u8; 50];
        qual.extend(vec![33 + 10u8; 50]);
        let seq = vec![b'A'; 100];
        a.update_read(&ReadView::new(&seq, &qual), 33, 0);
        let m = a.finalize(&ctx(Mode::Long));
        let reported = m.per_seq_qual[0].mean_q;
        assert!(
            (12..=14).contains(&reported),
            "expected ~13, got {reported}"
        );
    }

    #[test]
    fn long_mode_n50_is_exact() {
        let mut a = agg(Mode::Long);
        for (i, len) in [1000usize, 5000, 5000].iter().enumerate() {
            let seq = vec![b'A'; *len];
            let qual = q(15, *len);
            a.update_read(&ReadView::new(&seq, &qual), 33, i as u64);
        }
        let m = a.finalize(&ctx(Mode::Long));
        let ll = m.long_length.unwrap();
        assert_eq!(ll.n50, 5000);
        assert_eq!(ll.max, 5000);
        assert_eq!(ll.min, 1000);
        assert_eq!(ll.total_bases, 11_000);
    }

    #[test]
    fn adapter_readthrough_is_detected() {
        let mut a = agg(Mode::Short);
        let mut seq = vec![b'C'; 30];
        seq.extend_from_slice(b"AGATCGGAAGAGCACACG");
        let qual = q(35, seq.len());
        for i in 0..100u64 {
            a.update_read(&ReadView::new(&seq, &qual), 33, i);
        }
        let m = a.finalize(&ctx(Mode::Short));
        assert_eq!(m.statuses.adapter_content, Status::Fail);
        let last = m.adapter_content.last().unwrap();
        assert!(last.values[0] > 90.0);
    }

    #[test]
    fn base_groups_bound_row_count() {
        let mut a = agg(Mode::Short);
        let seq = vec![b'A'; 2000];
        let qual = q(35, 2000);
        a.update_read(&ReadView::new(&seq, &qual), 33, 0);
        let m = a.finalize(&ctx(Mode::Short));
        assert!(
            m.per_base_qual.len() < 100,
            "expected grouped rows, got {}",
            m.per_base_qual.len()
        );
        assert_eq!(m.per_base_qual[0].group.label(), "1");
        assert_eq!(m.per_base_qual[9].group.label(), "10-49");
    }

    #[test]
    fn dup_window_bounds_tracking() {
        let mut cfg = AggConfig::defaults_for(Mode::Short);
        cfg.dup_window = 10;
        cfg.per_tile_enabled = false;
        let mut a = Agg::new(cfg);
        let qual = q(35, 4);
        for i in 0..100u64 {
            a.update_read(&ReadView::new(b"ACGT", &qual), 33, i);
        }
        let m = a.finalize(&ctx(Mode::Short));
        let s = m.duplication_summary.unwrap();
        assert_eq!(s.observed_reads, 10);
        assert_eq!(m.basic.total_sequences, 100);
    }
}
