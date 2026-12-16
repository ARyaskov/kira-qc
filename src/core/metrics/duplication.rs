//! Sequence duplication and overrepresentation.
//!
//! FastQC keeps an exact map of observed sequences (truncated to 50 bp) and
//! derives both the duplication histogram and the overrepresented-sequence
//! table from it. The previous implementation here used a Space-Saving
//! heavy-hitter sketch, which reports every sequence as a heavy hitter once the
//! number of distinct sequences exceeds the sketch capacity: on any real
//! library with more than `DUP_TRACK_CAP` distinct reads it produced a
//! duplication level of 100 % and a spurious FAIL.
//!
//! This module counts exactly, over a bounded prefix of the file (the
//! "duplication window"). Because the window is a prefix defined by global read
//! index, the result does not depend on how chunks are distributed across
//! worker threads.

use rustc_hash::FxHashMap;
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum DuplicationStrategy {
    #[default]
    Prefix,
    FastQc,
    Sample {
        percent: u8,
    },
    Exact,
}

impl DuplicationStrategy {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Prefix => "prefix",
            Self::FastQc => "fastqc",
            Self::Sample { .. } => "sample",
            Self::Exact => "exact",
        }
    }
}

const FASTQC_UNIQUE_LIMIT: usize = 100_000;

/// Reads fed to the estimator by default. Counting is exact within the window.
pub const DEFAULT_DUP_WINDOW: u64 = 1_000_000;

/// Hard ceiling on distinct sequences in a duplication window.
pub const DUP_DISTINCT_CAP: usize = 2_000_000;

/// Largest supported comparison key. The distinct cap bounds arena offsets.
pub const MAX_DUP_LENGTH: u16 = 1024;
/// Default number of leading bases used in a comparison key.
pub const DUP_TRUNCATE_TO: usize = 50;

/// FastQC's duplication levels: exact counts 1-9, then widening buckets.
pub const DUP_LEVEL_LABELS: [&str; 16] = [
    "1", "2", "3", "4", "5", "6", "7", "8", "9", ">10", ">50", ">100", ">500", ">1k", ">5k",
    ">10k+",
];

pub fn dup_level_index(count: u64) -> usize {
    match count {
        0 => 0,
        1..=9 => count as usize - 1,
        10..=50 => 9,
        51..=100 => 10,
        101..=500 => 11,
        501..=1_000 => 12,
        1_001..=5_000 => 13,
        5_001..=10_000 => 14,
        _ => 15,
    }
}

#[derive(Clone, Debug)]
pub struct DuplicationRow {
    pub level: &'static str,
    /// Share of the deduplicated (distinct) sequences at this level, in percent.
    pub percent_of_deduplicated: f64,
    /// Share of all observed sequences at this level, in percent.
    pub percent_of_total: f64,
}

#[derive(Clone, Debug)]
pub struct OverrepRow {
    pub sequence: String,
    pub count: u64,
    pub percent: f64,
    pub source: String,
    pub contaminant_matches: Vec<super::overrepresented::ContaminantMatch>,
}

/// One tracked sequence.
#[derive(Clone, Copy, Debug)]
struct Slot {
    hash: u64,
    count: u64,
    /// Global index of the read that first produced this sequence. Used to make
    /// truncation deterministic when the distinct cap is reached.
    first_index: u64,
    seq_off: u32,
    seq_len: u16,
}

/// Exact sequence counter over a bounded window of reads.
#[derive(Clone, Debug)]
pub struct SeqTracker {
    distinct_cap: usize,
    dup_length: usize,
    strategy: DuplicationStrategy,
    freeze_after: u64,
    index: FxHashMap<u64, u32>,
    collisions: FxHashMap<u32, Vec<u32>>,
    slots: Vec<Slot>,
    /// Packed storage for the truncated sequences; avoids one allocation per slot.
    arena: Vec<u8>,
    /// Reads offered to the tracker (i.e. inside the window).
    observed_reads: u64,
    /// Reads dropped because the distinct cap was hit.
    dropped_reads: u64,
}

impl Default for SeqTracker {
    fn default() -> Self {
        Self::new()
    }
}

impl SeqTracker {
    pub fn new() -> Self {
        Self {
            distinct_cap: DUP_DISTINCT_CAP,
            dup_length: DUP_TRUNCATE_TO,
            strategy: DuplicationStrategy::Prefix,
            freeze_after: 0,
            index: FxHashMap::default(),
            collisions: FxHashMap::default(),
            slots: Vec::new(),
            arena: Vec::new(),
            observed_reads: 0,
            dropped_reads: 0,
        }
    }

    pub(crate) fn for_strategy(length: u16, strategy: DuplicationStrategy) -> Self {
        Self {
            dup_length: usize::from(length),
            strategy,
            distinct_cap: if strategy == DuplicationStrategy::FastQc {
                FASTQC_UNIQUE_LIMIT
            } else {
                DUP_DISTINCT_CAP
            },
            ..Self::new()
        }
    }

    /// Reserve for the share of the window this worker is likely to see.
    pub fn with_capacity(entries: usize) -> Self {
        let entries = entries.min(DUP_DISTINCT_CAP);
        Self {
            distinct_cap: DUP_DISTINCT_CAP,
            dup_length: DUP_TRUNCATE_TO,
            strategy: DuplicationStrategy::Prefix,
            freeze_after: 0,
            index: FxHashMap::with_capacity_and_hasher(entries, Default::default()),
            collisions: FxHashMap::default(),
            slots: Vec::with_capacity(entries),
            arena: Vec::with_capacity(entries * DUP_TRUNCATE_TO),
            observed_reads: 0,
            dropped_reads: 0,
        }
    }

    /// Reserve only for incoming records, bounded by the remaining key budget.
    pub(crate) fn reserve_batch(&mut self, records: usize) {
        let additional = records
            .min(self.distinct_cap.saturating_sub(self.distinct()))
            .min(16384);
        self.index.reserve(additional);
        self.slots.reserve(additional);
        self.arena
            .reserve(additional * self.dup_length.min(DUP_TRUNCATE_TO));
    }

    pub fn observed_reads(&self) -> u64 {
        self.observed_reads
    }

    pub(crate) fn retained_reads(&self) -> u64 {
        if self.freeze_after > 0 {
            self.slots.iter().map(|slot| slot.count).sum()
        } else {
            self.observed_reads - self.dropped_reads
        }
    }

    pub fn dropped_reads(&self) -> u64 {
        self.dropped_reads
    }

    pub(crate) fn ensure_complete(&self) -> anyhow::Result<()> {
        anyhow::ensure!(
            self.dropped_reads == 0,
            "duplication window exceeded the {} distinct sequence limit; use a smaller --dup-window",
            self.distinct_cap
        );
        Ok(())
    }

    pub fn distinct(&self) -> usize {
        self.slots.len()
    }

    pub fn is_empty(&self) -> bool {
        self.slots.is_empty()
    }

    /// Record one read. `read_index` is the read's global position in the file.
    pub fn add(&mut self, seq: &[u8], read_index: u64) {
        let truncated = &seq[..seq.len().min(self.dup_length)];
        // Most FASTQ sources are already uppercase. Borrow those bytes directly.
        let mut buffer;
        let canonical = if truncated.iter().any(u8::is_ascii_lowercase) {
            buffer = [0; MAX_DUP_LENGTH as usize];
            let normalized = &mut buffer[..truncated.len()];
            normalized.copy_from_slice(truncated);
            normalized.make_ascii_uppercase();
            &*normalized
        } else {
            truncated
        };
        let hash = xxhash_rust::xxh3::xxh3_64(canonical);
        if let DuplicationStrategy::Sample { percent } = self.strategy
            && percent < 100
            && u128::from(hash) * 100 >= (1u128 << 64) * u128::from(percent)
        {
            return;
        }
        self.observed_reads += 1;
        self.add_count(canonical, hash, 1, read_index);
        if self.strategy == DuplicationStrategy::FastQc
            && self.freeze_after == 0
            && self.distinct() == self.distinct_cap
        {
            self.freeze_after = self.observed_reads;
        }
    }

    fn sequence(&self, slot: Slot) -> &[u8] {
        &self.arena[slot.seq_off as usize..slot.seq_off as usize + slot.seq_len as usize]
    }

    fn add_count(&mut self, seq: &[u8], hash: u64, count: u64, first_index: u64) {
        let primary = self.index.get(&hash).copied();
        let existing = primary.and_then(|slot| {
            if self.sequence(self.slots[slot as usize]) == seq {
                return Some(slot);
            }
            self.collisions
                .get(&slot)?
                .iter()
                .copied()
                .find(|&idx| self.sequence(self.slots[idx as usize]) == seq)
        });
        if let Some(slot) = existing {
            let s = &mut self.slots[slot as usize];
            s.count += count;
            s.first_index = s.first_index.min(first_index);
            return;
        }

        if self.slots.len() >= self.distinct_cap {
            if self.strategy != DuplicationStrategy::FastQc {
                self.dropped_reads += count;
            }
            return;
        }

        let seq_off = self.arena.len() as u32;
        self.arena.extend_from_slice(seq);
        let idx = self.slots.len() as u32;
        self.slots.push(Slot {
            hash,
            count,
            first_index,
            seq_off,
            seq_len: seq.len() as u16,
        });
        if let Some(primary) = primary {
            self.collisions.entry(primary).or_default().push(idx);
        } else {
            self.index.insert(hash, idx);
        }
    }

    pub fn merge(&mut self, other: &SeqTracker) {
        self.observed_reads += other.observed_reads;
        self.dropped_reads += other.dropped_reads;

        for &s in &other.slots {
            self.add_count(other.sequence(s), s.hash, s.count, s.first_index);
        }
    }

    pub(super) fn entries(&self) -> impl Iterator<Item = (&[u8], u64, u64)> {
        self.slots
            .iter()
            .map(|&s| (self.sequence(s), s.count, s.first_index))
    }

    /// `(sequence, count, first_index)` in deterministic order.
    pub fn entries_sorted(&self) -> Vec<(&[u8], u64, u64)> {
        let mut out: Vec<_> = self.entries().collect();
        out.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(b.0)));
        out
    }

    /// Duplication histogram over the tracked window.
    pub fn duplication_levels(&self) -> DuplicationSummary {
        if self.strategy == DuplicationStrategy::FastQc && self.freeze_after > 0 {
            return self.fastqc_levels();
        }
        let mut distinct_at_level = [0u64; 16];
        let mut reads_at_level = [0u64; 16];
        let mut total_distinct: u64 = 0;
        let mut total_reads: u64 = 0;

        for s in &self.slots {
            let idx = dup_level_index(s.count);
            distinct_at_level[idx] += 1;
            reads_at_level[idx] += s.count;
            total_distinct += 1;
            total_reads += s.count;
        }

        let mut rows = Vec::with_capacity(16);
        for i in 0..16 {
            let pct_dedup = if total_distinct == 0 {
                0.0
            } else {
                distinct_at_level[i] as f64 * 100.0 / total_distinct as f64
            };
            let pct_total = if total_reads == 0 {
                0.0
            } else {
                reads_at_level[i] as f64 * 100.0 / total_reads as f64
            };
            rows.push(DuplicationRow {
                level: DUP_LEVEL_LABELS[i],
                percent_of_deduplicated: pct_dedup,
                percent_of_total: pct_total,
            });
        }

        let total_deduplicated_percent = if total_reads == 0 {
            100.0
        } else {
            total_distinct as f64 * 100.0 / total_reads as f64
        };

        DuplicationSummary {
            rows,
            total_deduplicated_percent,
            observed_reads: total_reads,
            distinct_reads: total_distinct,
            strategy: self.strategy,
        }
    }

    fn fastqc_levels(&self) -> DuplicationSummary {
        let mut by_count = BTreeMap::<u64, u64>::new();
        let mut observed = 0;
        for slot in &self.slots {
            *by_count.entry(slot.count).or_default() += 1;
            observed += slot.count;
        }
        let mut distinct_at_level = [0.0; 16];
        let mut reads_at_level = [0.0; 16];
        for (copies, keys) in by_count {
            let corrected =
                fastqc_corrected_count(self.freeze_after, self.observed_reads, copies, keys);
            let level = dup_level_index(copies);
            distinct_at_level[level] += corrected;
            reads_at_level[level] += corrected * copies as f64;
        }
        let distinct_total: f64 = distinct_at_level.iter().sum();
        let reads_total: f64 = reads_at_level.iter().sum();
        let rows = DUP_LEVEL_LABELS
            .iter()
            .enumerate()
            .map(|(i, &level)| DuplicationRow {
                level,
                percent_of_deduplicated: 100.0 * distinct_at_level[i] / distinct_total,
                percent_of_total: 100.0 * reads_at_level[i] / reads_total,
            })
            .collect();
        DuplicationSummary {
            rows,
            total_deduplicated_percent: 100.0 * distinct_total / reads_total,
            observed_reads: observed,
            distinct_reads: self.distinct() as u64,
            strategy: self.strategy,
        }
    }
}

/// FastQC 0.12.1, DuplicationLevel.getCorrectedCount. Divide the number of
/// observed keys by the modeled probability of seeing a key before freezing.
fn fastqc_corrected_count(freeze: u64, total: u64, copies: u64, keys: u64) -> f64 {
    if freeze == total || total - freeze < keys || copies > total - freeze {
        return keys as f64;
    }
    let keys = keys as f64;
    let cutoff = 1.0 - keys / (keys + 0.01);
    let mut miss = 1.0;
    for remaining in (total - freeze + 1..=total).rev() {
        miss *= (remaining - copies) as f64 / remaining as f64;
        if miss < cutoff {
            return keys;
        }
    }
    keys / (1.0 - miss)
}

#[derive(Clone, Debug)]
pub struct DuplicationSummary {
    pub rows: Vec<DuplicationRow>,
    /// FastQC's headline number: what fraction of the library would remain
    /// after deduplication.
    pub total_deduplicated_percent: f64,
    pub observed_reads: u64,
    pub distinct_reads: u64,
    pub strategy: DuplicationStrategy,
}

/// FastQC status thresholds: warn when more than 30 % of the library is
/// duplicated, fail beyond 50 %.
pub fn duplication_status(total_deduplicated_percent: f64) -> crate::core::model::Status {
    use crate::core::model::Status;
    if total_deduplicated_percent < 50.0 {
        Status::Fail
    } else if total_deduplicated_percent < 70.0 {
        Status::Warn
    } else {
        Status::Pass
    }
}

#[inline]
pub fn truncate(seq: &[u8]) -> &[u8] {
    &seq[..seq.len().min(DUP_TRUNCATE_TO)]
}

/// Case-folded hash of ASCII sequence bytes.
#[inline]
pub fn hash_seq(seq: &[u8]) -> u64 {
    let mut buf: [u8; 128] = [0; 128];
    if seq.len() <= buf.len() {
        for (i, &b) in seq.iter().enumerate() {
            buf[i] = b.to_ascii_uppercase();
        }
        return xxhash_rust::xxh3::xxh3_64(&buf[..seq.len()]);
    }
    let folded = seq.to_ascii_uppercase();
    xxhash_rust::xxh3::xxh3_64(&folded)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fastqc_freezes_keys_and_corrects_their_frequency_distribution() {
        let mut tracker = SeqTracker {
            distinct_cap: 2,
            ..SeqTracker::for_strategy(50, DuplicationStrategy::FastQc)
        };
        for (i, seq) in [b"AA", b"CC", b"GG", b"AA", b"TT"].into_iter().enumerate() {
            tracker.add(seq, i as u64);
        }
        assert_eq!(tracker.freeze_after, 2);
        assert_eq!(tracker.retained_reads(), 3);
        assert_eq!(tracker.distinct(), 2);
        // A singleton appears in the first two of five slots with probability 2/5.
        // A doublet appears there with probability 1 - C(3,2)/C(5,2) = 7/10.
        let (single, double) = (2.5, 10.0 / 7.0);
        let expected = 100.0 * (single + double) / (single + 2.0 * double);
        let summary = tracker.duplication_levels();
        assert!((summary.total_deduplicated_percent - expected).abs() < 1e-12);
    }

    #[test]
    fn sequence_key_sampling_retains_all_or_none_of_each_key() {
        let mut tracker = SeqTracker::for_strategy(50, DuplicationStrategy::Sample { percent: 50 });
        let mut expected = 0;
        for (i, &key) in [b"AA", b"CC", b"GG", b"TT"].iter().enumerate() {
            for index in 0..3 {
                tracker.add(key, (i * 3 + index) as u64);
            }
            if hash_seq(key) < 1u64 << 63 {
                expected += 1;
            }
        }
        assert_eq!(tracker.distinct(), expected);
        assert_eq!(tracker.retained_reads(), 3 * expected as u64);
        assert!(tracker.entries().all(|(_, count, _)| count == 3));
    }
    #[test]
    fn merged_counts_keep_canonical_spelling_and_distinct_hash_collisions() {
        let mut a = SeqTracker::new();
        let mut b = SeqTracker::new();
        a.add(b"acgt", 0);
        b.add(b"ACGT", 1);
        let forced_hash = hash_seq(b"ACGT");
        b.add_count(b"AAAA", forced_hash, 1, 2);
        a.add_count(b"AAAA", forced_hash, 2, 3);
        let mut ab = a.clone();
        ab.merge(&b);
        b.merge(&a);
        assert_eq!(ab.entries_sorted(), b.entries_sorted());
        assert_eq!(
            ab.entries_sorted(),
            vec![(b"AAAA".as_slice(), 3, 2), (b"ACGT", 2, 0)]
        );
    }

    #[test]
    fn a_distinct_limit_overflow_invalidates_direct_and_merged_counts() {
        let tracker = || SeqTracker {
            distinct_cap: 1,
            ..SeqTracker::new()
        };
        let mut first = tracker();
        first.add(b"AAAA", 0);
        first.add(b"AAAA", 1);
        assert!(first.ensure_complete().is_ok());
        let mut second = tracker();
        second.add(b"CCCC", 2);
        let mut merged = first.clone();
        merged.merge(&second);
        second.merge(&first);
        first.add(b"CCCC", 2);
        for result in [first, second, merged] {
            assert!(
                result
                    .ensure_complete()
                    .unwrap_err()
                    .to_string()
                    .contains("--dup-window")
            );
        }
    }

    #[test]
    fn counts_are_exact() {
        let mut t = SeqTracker::new();
        t.add(b"ACGTACGTAC", 0);
        t.add(b"ACGTACGTAC", 1);
        t.add(b"TTTTTTTTTT", 2);
        assert_eq!(t.distinct(), 2);
        assert_eq!(t.observed_reads(), 3);

        let summary = t.duplication_levels();
        // one sequence seen twice, one seen once
        assert_eq!(summary.distinct_reads, 2);
        assert_eq!(summary.observed_reads, 3);
        assert!((summary.total_deduplicated_percent - 66.666).abs() < 0.01);
    }

    #[test]
    fn high_complexity_library_is_not_flagged() {
        // The old sketch reported 100 % duplication here; every read is unique.
        let mut t = SeqTracker::new();
        for i in 0..50_000u64 {
            let seq = format!("{:A>50}", i);
            t.add(seq.as_bytes(), i);
        }
        let summary = t.duplication_levels();
        assert_eq!(summary.distinct_reads, summary.observed_reads);
        assert!((summary.total_deduplicated_percent - 100.0).abs() < 1e-9);
        assert_eq!(
            duplication_status(summary.total_deduplicated_percent),
            crate::core::model::Status::Pass
        );
    }

    #[test]
    fn merge_is_order_independent() {
        let mut a = SeqTracker::new();
        a.add(b"AAAA", 0);
        a.add(b"CCCC", 1);
        let mut b = SeqTracker::new();
        b.add(b"CCCC", 2);
        b.add(b"GGGG", 3);

        let mut ab = a.clone();
        ab.merge(&b);
        let mut ba = b.clone();
        ba.merge(&a);

        assert_eq!(ab.entries_sorted(), ba.entries_sorted());
        assert_eq!(ab.observed_reads(), 4);
    }

    #[test]
    fn long_sequences_are_truncated_like_fastqc() {
        let long = vec![b'A'; 200];
        assert_eq!(truncate(&long).len(), DUP_TRUNCATE_TO);
        let short = vec![b'A'; 60];
        assert_eq!(truncate(&short).len(), DUP_TRUNCATE_TO);
    }

    #[test]
    fn case_folding_matches() {
        assert_eq!(hash_seq(b"acgt"), hash_seq(b"ACGT"));
        assert_ne!(hash_seq(b"ACGT"), hash_seq(b"ACGA"));
    }

    #[test]
    fn duplication_levels_bucket_correctly() {
        assert_eq!(dup_level_index(1), 0);
        assert_eq!(dup_level_index(9), 8);
        assert_eq!(dup_level_index(10), 9);
        assert_eq!(dup_level_index(49), 9);
        assert_eq!(dup_level_index(50), 9);
        assert_eq!(dup_level_index(51), 10);
        assert_eq!(dup_level_index(100), 10);
        assert_eq!(dup_level_index(101), 11);
        assert_eq!(dup_level_index(10_000), 14);
        assert_eq!(dup_level_index(10_001), 15);
        assert_eq!(dup_level_index(20_000), 15);
    }
}
