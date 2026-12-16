#![cfg(not(feature = "no-kmer"))]

use kira_qc::core::metrics::kmer_content::{
    BINS, BinCounts, K, KMER_SPACE, binomial_upper_tail, decode_kmer, update_kmers,
};

fn key_of(seq: &[u8; K]) -> u16 {
    let mut v: u64 = 0;
    for &b in seq {
        let bits: u64 = match b & 0xDF {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => panic!("test k-mer must use ACGT only"),
        };
        v = (v << 2) | bits;
    }
    v as u16
}

#[test]
fn encode_decode_round_trip_all_kmers() {
    for k in 0..(KMER_SPACE as u16) {
        let s = decode_kmer(k);
        assert_eq!(s.len(), K);
        let bytes = s.as_bytes();
        let mut buf = [b'A'; K];
        buf.copy_from_slice(bytes);
        assert_eq!(key_of(&buf), k, "round trip failed for key {k}");
    }
}

#[test]
fn update_kmers_counts_clean_read_exactly() {
    let seq = b"ACGTACGTACGTACGTACGT";
    let mut bins = (0..BINS).map(|_| BinCounts::new()).collect::<Vec<_>>();
    let mut bin_counts = [0u64; BINS];
    let mut total = 0u64;

    update_kmers(seq, seq.len(), &mut bins, &mut bin_counts, &mut total, None);
    assert_eq!(total, 14);
    assert_eq!(bin_counts.iter().sum::<u64>(), 14);

    let key = key_of(b"ACGTACG");
    let occurrences: u32 = bins.iter().map(|b| b.get(key)).sum();
    assert!(occurrences >= 1);
}

#[test]
fn update_kmers_skips_over_n() {
    let seq = b"ACGTACGNACGTACGT";
    let mut bins = (0..BINS).map(|_| BinCounts::new()).collect::<Vec<_>>();
    let mut bin_counts = [0u64; BINS];
    let mut total = 0u64;

    update_kmers(seq, seq.len(), &mut bins, &mut bin_counts, &mut total, None);
    assert_eq!(total, 3);

    let acgtacg = key_of(b"ACGTACG");
    assert_eq!(bins.iter().map(|b| b.get(acgtacg)).sum::<u32>(), 2);
    let cgtacgt = key_of(b"CGTACGT");
    assert_eq!(bins.iter().map(|b| b.get(cgtacgt)).sum::<u32>(), 1);
}

#[test]
fn update_kmers_skips_short_reads() {
    let seq = b"ACGTAC";
    let mut bins = (0..BINS).map(|_| BinCounts::new()).collect::<Vec<_>>();
    let mut bin_counts = [0u64; BINS];
    let mut total = 0u64;

    update_kmers(seq, seq.len(), &mut bins, &mut bin_counts, &mut total, None);
    assert_eq!(total, 0);
}

#[test]
fn update_kmers_tolerates_disabled_bins() {
    // With the module switched off the aggregator carries no bins at all.
    let seq = b"ACGTACGTACGT";
    let mut bins: Vec<BinCounts> = Vec::new();
    let mut bin_counts = [0u64; BINS];
    let mut total = 0u64;
    update_kmers(seq, seq.len(), &mut bins, &mut bin_counts, &mut total, None);
    assert_eq!(total, 0);
}

#[test]
fn bin_counts_merge_is_associative() {
    let mut a = BinCounts::new();
    let mut b = BinCounts::new();
    a.add(42);
    a.add(42);
    b.add(42);
    b.add(7);

    let mut merged = a.clone();
    merged.merge(&b);
    assert_eq!(merged.get(42), 3);
    assert_eq!(merged.get(7), 1);

    let mut other = b.clone();
    other.merge(&a);
    assert_eq!(other.get(42), 3);
    assert_eq!(other.get(7), 1);
}

/// The reported p-value used to be `10^(-2*(obs/exp - 1))`, which is not a
/// probability. It is now an actual binomial tail probability.
#[test]
fn p_values_are_real_probabilities() {
    assert!((binomial_upper_tail(100, 1000, 0.1) - 1.0).abs() < 1e-9);
    let enriched = binomial_upper_tail(400, 1000, 0.1);
    assert!(enriched < 1e-20, "p = {enriched}");
    for obs in [0u64, 10, 100, 900, 1000] {
        let p = binomial_upper_tail(obs, 1000, 0.25);
        assert!((0.0..=1.0).contains(&p), "obs={obs} p={p}");
    }
}

#[test]
fn insignificant_peak_does_not_hide_significant_bin() {
    use kira_qc::core::metrics::kmer_content::build_rows;
    let mut counts = vec![BinCounts::new(); BINS];
    for (bin, observations) in [(0, 1), (1, 400), (2, 599)] {
        for _ in 0..observations {
            counts[bin].add(0);
        }
    }
    let (rows, _) = build_rows(&counts, &[1, 1000, 8999, 0, 0, 0, 0, 0, 0, 0], 10_000, 100);
    assert_eq!(rows[0].max_pos, 15);
    assert_eq!(rows[0].obs_exp, 4.0);
}

#[test]
fn cli_kmer_sampling_discriminates_planted_positional_signal() {
    use std::io::Write;
    use std::process::Command;

    let directory = tempfile::tempdir().unwrap();
    for signal in [false, true] {
        let name = if signal { "signal" } else { "background" };
        let path = directory.path().join(format!("{name}.fastq"));
        let mut stream = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
        let mut random = 0x5af9_1312_fce1_d988u64;
        for i in 0..10_000 {
            let mut read = [0; 100];
            for base in &mut read {
                random = random
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                *base = b"ACGT"[(random >> 62) as usize];
            }
            if signal {
                read[..7].fill(b'T');
            }
            writeln!(
                stream,
                "@read{i}\n{}\n+\n{}",
                std::str::from_utf8(&read).unwrap(),
                "I".repeat(100)
            )
            .unwrap();
        }
        stream.flush().unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
            .args(["--quiet", "--kmers", "--no-zip", "--json", "-t", "2"])
            .arg(path)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let report_dir = directory.path().join(format!("{name}_fastqc"));
        let table = std::fs::read_to_string(report_dir.join("fastqc_data.txt")).unwrap();
        let kmer = table.split(">>Kmer Content\t").nth(1).unwrap();
        if signal {
            assert!(kmer.starts_with("fail\n"));
            assert!(
                kmer.lines()
                    .any(|row| row.starts_with("TTTTTTT\t") && row.ends_with("\t5"))
            );
        } else {
            assert!(kmer.starts_with("pass\n"));
        }
        let json = std::fs::read_to_string(report_dir.join("kira_qc.json")).unwrap();
        assert!(json.contains(r#""kmer_sampled_windows": 10000"#));
    }
}
