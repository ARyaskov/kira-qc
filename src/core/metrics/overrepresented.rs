//! Source attribution for overrepresented sequences.
//!
//! The counting itself lives in [`crate::core::metrics::duplication`] - FastQC
//! derives both modules from one exact sequence table, and so do we. This file
//! only answers "what is this sequence?".

use crate::core::metrics::adapter_content::{parse_named_sequences, revcomp};
pub use crate::core::metrics::duplication::OverrepRow;
use anyhow::{Context, Result, ensure};
use std::path::Path;
use std::sync::{Arc, OnceLock};

/// Subset of FastQC's `contaminant_list.txt` covering the sources that actually
/// show up in Illumina, ONT and PacBio libraries.
pub const DEFAULT_CONTAMINANTS: [(&str, &str); 30] = [
    (
        "Illumina Single End Adapter 1",
        "GATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "Illumina Single End PCR Primer 1",
        "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    ),
    (
        "Illumina Paired End Adapter 1",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    ),
    (
        "Illumina Paired End Adapter 2",
        "GATCGGAAGAGCGGTTCAGCAGGAATGCCGAG",
    ),
    (
        "Illumina Paired End PCR Primer 2",
        "CAAGCAGAAGACGGCATACGAGATCGGTCTCGGCATTCCTGCTGAACCGCTCTTCCGATCT",
    ),
    (
        "Illumina TruSeq Adapter Read 1",
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
    ),
    (
        "Illumina TruSeq Adapter Read 2",
        "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    ),
    (
        "Illumina Universal Adapter",
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
    ),
    (
        "TruSeq Universal Adapter",
        "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    ),
    (
        "Nextera Transposase Sequence Read 1",
        "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
    ),
    (
        "Nextera Transposase Sequence Read 2",
        "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG",
    ),
    ("Nextera Mate Pair Adapter", "CTGTCTCTTATACACATCT"),
    ("Illumina Small RNA 3' Adapter", "TGGAATTCTCGGGTGCCAAGG"),
    (
        "Illumina Small RNA 5' Adapter",
        "GTTCAGAGTTCTACAGTCCGACGATC",
    ),
    (
        "Illumina Multiplexing Adapter 1",
        "GATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
    ),
    (
        "Illumina Multiplexing Adapter 2",
        "ACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    ),
    (
        "Illumina Multiplexing PCR Primer 2.01",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",
    ),
    (
        "Illumina DpnII expression Adapter 1",
        "ACAGGTTCAGAGTTCTACAGTCCGACGATC",
    ),
    (
        "Illumina NlaIII expression Adapter 1",
        "TCGGACTGTAGAACTCTGAAC",
    ),
    (
        "PhiX174 control spike-in",
        "GAGTTTTATCGCTTCCATGACGCAGAAGTTAACACTTTCGGATATTTCTGATGAGTCGAAAAATTATCTTGATAAAGCAGGAATTACTACTGCTTGTTTACGAATT",
    ),
    (
        "ONT Ligation Adapter (LSK top)",
        "AATGTACTTCGTTCAGTTACGTATTGCT",
    ),
    (
        "ONT Ligation Adapter (LSK bottom)",
        "GCAATACGTAACTGAACGAAGT",
    ),
    (
        "ONT Rapid Adapter (RAD)",
        "GTTTTCGCATTTATCGTGAAACGCTTTCGCGTTTTTCGTGCGCCGCTTCA",
    ),
    (
        "ONT Native Barcode Flank",
        "GGTGCTGAAGAAAGTTGTCGGTGTCTTTGTG",
    ),
    (
        "PacBio SMRTbell Adapter",
        "ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT",
    ),
    (
        "PacBio SMRTbell Adapter (v3)",
        "ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT",
    ),
    ("Oligo dT primer", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"),
    ("PolyA", "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"),
    ("PolyT", "TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"),
    ("PolyG", "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"),
];

const MIN_OVERLAP: usize = 20;
pub const BUILTIN_CONTAMINANT_DATABASE: &str = "kira-qc-contaminants-v1";

#[derive(Clone, Debug, PartialEq)]
pub struct ContaminantMatch {
    pub name: String,
    pub reverse_complement: bool,
    pub overlap: usize,
    pub mismatches: usize,
    pub reference_length: usize,
}

impl ContaminantMatch {
    pub fn identity_percent(&self) -> f64 {
        100.0 * (self.overlap - self.mismatches) as f64 / self.overlap as f64
    }

    pub fn reference_coverage_percent(&self) -> f64 {
        100.0 * self.overlap as f64 / self.reference_length as f64
    }
}

#[derive(Clone, Debug)]
struct Contaminant {
    name: String,
    forward: Vec<u8>,
    reverse: Vec<u8>,
}

impl Contaminant {
    fn new(name: String, forward: Vec<u8>) -> Self {
        let reverse = revcomp(&forward);
        Self {
            name,
            forward,
            reverse,
        }
    }
}

#[derive(Clone, Debug)]
pub struct ContaminantList {
    entries: Vec<Contaminant>,
    database: String,
}

impl ContaminantList {
    pub fn builtin() -> Arc<ContaminantList> {
        static C: OnceLock<Arc<ContaminantList>> = OnceLock::new();
        C.get_or_init(|| {
            Arc::new(ContaminantList {
                entries: DEFAULT_CONTAMINANTS
                    .iter()
                    .map(|(name, seq)| {
                        Contaminant::new((*name).to_string(), seq.as_bytes().to_vec())
                    })
                    .collect(),
                database: BUILTIN_CONTAMINANT_DATABASE.to_string(),
            })
        })
        .clone()
    }

    pub fn from_file(path: &Path) -> Result<Arc<ContaminantList>> {
        let text = std::fs::read_to_string(path)
            .with_context(|| format!("failed to read contaminant list {}", path.display()))?;
        let mut entries = Vec::new();
        for (name, sequence) in parse_named_sequences(&text)
            .with_context(|| format!("failed to parse contaminant list {}", path.display()))?
        {
            ensure!(
                sequence
                    .bytes()
                    .all(|base| matches!(base, b'A' | b'C' | b'G' | b'T' | b'N')),
                "contaminant '{}' contains unsupported symbols (allowed: A, C, G, T, literal N)",
                name
            );
            entries.push(Contaminant::new(name, sequence.into_bytes()));
        }
        let database = format!(
            "custom-{:016x}",
            xxhash_rust::xxh3::xxh3_64(text.as_bytes())
        );
        Ok(Arc::new(ContaminantList { entries, database }))
    }

    pub fn database(&self) -> &str {
        &self.database
    }

    pub(crate) fn provenance_entries(&self) -> impl Iterator<Item = (&[u8], &[u8])> {
        self.entries
            .iter()
            .map(|entry| (entry.name.as_bytes(), entry.forward.as_slice()))
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn classify(&self, seq: &[u8]) -> String {
        self.attribute(seq).0
    }

    pub fn attribute(&self, seq: &[u8]) -> (String, Vec<ContaminantMatch>) {
        if let Some(base) = homopolymer_base(seq) {
            return (format!("Poly-{}", base as char), Vec::new());
        }
        let mut hits = Vec::new();
        let mut best_rank = (0, std::cmp::Reverse(usize::MAX));
        for entry in &self.entries {
            let min_available = entry.forward.len().min(seq.len());
            let minimum = MIN_OVERLAP.min(min_available);
            if minimum == 0 || (seq.len() < 8 && seq.len() < entry.forward.len()) {
                continue;
            }
            let allow_mismatch = min_available >= MIN_OVERLAP;
            for (reverse_complement, reference) in [(false, &entry.forward), (true, &entry.reverse)]
            {
                let (overlap, mismatches) = longest_overlap(seq, reference, allow_mismatch);
                if overlap < minimum {
                    continue;
                }
                let rank = (overlap, std::cmp::Reverse(mismatches));
                if rank < best_rank {
                    continue;
                }
                if rank > best_rank {
                    hits.clear();
                    best_rank = rank;
                }
                hits.push(ContaminantMatch {
                    name: entry.name.clone(),
                    reverse_complement,
                    overlap,
                    mismatches,
                    reference_length: reference.len(),
                });
            }
        }
        hits.sort_unstable_by(|a, b| {
            (&a.name, a.reverse_complement, a.reference_length).cmp(&(
                &b.name,
                b.reverse_complement,
                b.reference_length,
            ))
        });
        hits.dedup();
        let source =
            if hits.is_empty() {
                "No Hit".to_string()
            } else {
                hits.iter().map(|hit| format!(
                "{} ({}; {} bp; {:.1}% identity; {:.1}% reference coverage; {} mismatches)",
                hit.name,
                if hit.reverse_complement { "reverse complement" } else { "forward" },
                hit.overlap,
                hit.identity_percent(),
                hit.reference_coverage_percent(),
                hit.mismatches,
            )).collect::<Vec<_>>().join(" / ")
            };
        (source, hits)
    }
}

/// Scan each ungapped alignment and keep its longest window with the allowed mismatches.
fn longest_overlap(a: &[u8], b: &[u8], allow_mismatch: bool) -> (usize, usize) {
    let mut best = (0, std::cmp::Reverse(0));
    let a_len = a.len() as isize;
    let b_len = b.len() as isize;
    for offset in -(b_len - 1)..a_len {
        let mut start = offset.max(0);
        let mut last_mismatch = None;
        let end = (offset + b_len).min(a_len);
        for position in offset.max(0)..end {
            if !a[position as usize].eq_ignore_ascii_case(&b[(position - offset) as usize]) {
                if allow_mismatch {
                    if let Some(previous) = last_mismatch.replace(position) {
                        start = previous + 1;
                    }
                } else {
                    start = position + 1;
                }
            }
            let rank = (
                (position + 1 - start) as usize,
                std::cmp::Reverse(usize::from(last_mismatch.is_some())),
            );
            best = best.max(rank);
        }
    }
    (best.0, best.1.0)
}

/// Reads made almost entirely of one base, allowing a little noise.
fn homopolymer_base(seq: &[u8]) -> Option<u8> {
    if seq.len() < MIN_OVERLAP {
        return None;
    }
    for base in *b"ACGT" {
        let matches = seq.iter().filter(|&&b| (b & 0xDF) == base).count();
        if matches * 100 >= seq.len() * 90 {
            return Some(base);
        }
    }
    None
}

/// FastQC: warn above 0.1 % of reads, fail above 1 %.
pub fn overrep_status(max_percent: f64) -> crate::core::model::Status {
    use crate::core::model::Status;
    if max_percent > 1.0 {
        Status::Fail
    } else if max_percent > 0.1 {
        Status::Warn
    } else {
        Status::Pass
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polya_is_recognised() {
        let seq = vec![b'A'; 40];
        assert_eq!(ContaminantList::builtin().classify(&seq), "Poly-A");
    }

    #[test]
    fn adapter_is_attributed_with_overlap() {
        let source = ContaminantList::builtin().classify(b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC");
        assert!(
            source.contains("Adapter") || source.contains("Universal"),
            "unexpected source: {source}"
        );
        assert!(source.contains("bp"), "overlap not reported: {source}");
    }

    #[test]
    fn random_sequence_has_no_hit() {
        let seq = b"CGTAACGTGCATTAGCCATGACTGCAAGTCCGATTACGGA";
        assert_eq!(ContaminantList::builtin().classify(seq), "No Hit");
    }

    #[test]
    fn longest_common_run_finds_the_overlap() {
        assert_eq!(longest_overlap(b"AAACGTACGTAAA", b"CGTACGT", false), (7, 0));
        assert_eq!(longest_overlap(b"AAAA", b"CCCC", false), (0, 0));
        assert_eq!(longest_overlap(b"acgtacgt", b"ACGTACGT", false), (8, 0));
    }

    #[test]
    fn ont_adapter_is_attributed() {
        let source = ContaminantList::builtin().classify(b"AATGTACTTCGTTCAGTTACGTATTGCTAAAA");
        assert!(source.contains("ONT"), "unexpected source: {source}");
    }

    #[test]
    fn status_thresholds_match_fastqc() {
        use crate::core::model::Status;
        assert_eq!(overrep_status(0.05), Status::Pass);
        assert_eq!(overrep_status(0.5), Status::Warn);
        assert_eq!(overrep_status(2.0), Status::Fail);
    }
}
