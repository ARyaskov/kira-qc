use kira_qc::core::metrics::duplication::{
    DUP_LEVEL_LABELS, SeqTracker, dup_level_index, duplication_status, hash_seq, truncate,
};
use kira_qc::core::model::Status;

#[test]
fn distinct_reads_are_counted_exactly() {
    let mut t = SeqTracker::new();
    t.add(b"ACGTACGTAC", 0);
    t.add(b"ACGTACGTAC", 1);
    t.add(b"TTTTTTTTTT", 2);

    let summary = t.duplication_levels();
    assert_eq!(summary.observed_reads, 3);
    assert_eq!(summary.distinct_reads, 2);
    assert!((summary.total_deduplicated_percent - (2.0 / 3.0 * 100.0)).abs() < 1e-9);
}

/// The previous Space-Saving sketch reported 100 % duplication for any library
/// with more distinct sequences than its capacity. This is the regression test
/// for that: a fully unique library must come out at 100 % deduplicated.
#[test]
fn high_complexity_library_is_not_reported_as_duplicated() {
    let mut t = SeqTracker::new();
    for i in 0..300_000u64 {
        let seq = format!("{:A>40}", i);
        t.add(seq.as_bytes(), i);
    }
    let summary = t.duplication_levels();
    assert_eq!(summary.distinct_reads, 300_000);
    assert!((summary.total_deduplicated_percent - 100.0).abs() < 1e-9);
    assert_eq!(
        duplication_status(summary.total_deduplicated_percent),
        Status::Pass
    );
}

#[test]
fn merging_is_order_independent() {
    let mut a = SeqTracker::new();
    let mut b = SeqTracker::new();
    for i in 0..500u64 {
        let seq = format!("{:A>30}", i % 120);
        if i % 2 == 0 {
            a.add(seq.as_bytes(), i);
        } else {
            b.add(seq.as_bytes(), i);
        }
    }

    let mut ab = a.clone();
    ab.merge(&b);
    let mut ba = b.clone();
    ba.merge(&a);

    assert_eq!(ab.entries_sorted(), ba.entries_sorted());
    assert_eq!(ab.observed_reads(), 500);
    assert_eq!(ab.distinct(), 120);
}

#[test]
fn merged_result_matches_single_pass() {
    let seqs: Vec<String> = (0..1000u64).map(|i| format!("{:A>30}", i % 70)).collect();

    let mut single = SeqTracker::new();
    for (i, s) in seqs.iter().enumerate() {
        single.add(s.as_bytes(), i as u64);
    }

    let mut parts = [SeqTracker::new(), SeqTracker::new(), SeqTracker::new()];
    for (i, s) in seqs.iter().enumerate() {
        parts[i % 3].add(s.as_bytes(), i as u64);
    }
    let mut merged = parts[0].clone();
    merged.merge(&parts[1]);
    merged.merge(&parts[2]);

    assert_eq!(single.entries_sorted(), merged.entries_sorted());
    assert_eq!(
        single.duplication_levels().total_deduplicated_percent,
        merged.duplication_levels().total_deduplicated_percent
    );
}

#[test]
fn duplication_levels_use_fastqc_buckets() {
    assert_eq!(DUP_LEVEL_LABELS.len(), 16);
    assert_eq!(DUP_LEVEL_LABELS[0], "1");
    assert_eq!(DUP_LEVEL_LABELS[9], ">10");
    assert_eq!(DUP_LEVEL_LABELS[15], ">10k+");
    assert_eq!(dup_level_index(1), 0);
    assert_eq!(dup_level_index(10), 9);
    assert_eq!(dup_level_index(100_000), 15);
}

#[test]
fn status_thresholds_match_fastqc() {
    assert_eq!(duplication_status(100.0), Status::Pass);
    assert_eq!(duplication_status(85.0), Status::Pass);
    assert_eq!(duplication_status(70.0), Status::Pass);
    assert_eq!(duplication_status(69.0), Status::Warn);
    assert_eq!(duplication_status(50.0), Status::Warn);
    assert_eq!(duplication_status(30.0), Status::Fail);
}

#[test]
fn long_sequences_are_truncated_like_fastqc() {
    let long = vec![b'A'; 300];
    assert_eq!(truncate(&long).len(), 50);
    let medium = vec![b'A'; 75];
    assert_eq!(truncate(&medium).len(), 50);
}

#[test]
fn hashing_folds_case() {
    assert_eq!(hash_seq(b"acgt"), hash_seq(b"ACGT"));
    assert_ne!(hash_seq(b"ACGT"), hash_seq(b"ACGA"));
}

#[test]
fn cli_uses_the_configured_comparison_length() {
    use std::process::Command;
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("reads.fastq");
    for len in [50, 51, 60, 75, 76] {
        let mut seq = "A".repeat(len);
        let first = seq.clone();
        seq.replace_range(len - 1.., "C");
        let quality = "5".repeat(len);
        std::fs::write(
            &input,
            format!("@a\n{first}\n+\n{quality}\n@b\n{seq}\n+\n{quality}\n"),
        )
        .unwrap();
        for (options, expected) in [
            (vec![], if len == 50 { 100.0 } else { 50.0 }),
            (vec!["--dup-length", "76"], 100.0),
        ] {
            let output = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
                .arg(&input)
                .args(["--quiet", "--no-zip", "-t", "1"])
                .args(options)
                .output()
                .unwrap();
            assert!(
                output.status.success(),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            let report =
                std::fs::read_to_string(root.path().join("reads_fastqc/fastqc_data.txt")).unwrap();
            assert!(report.contains(&format!("#Total Deduplicated Percentage\t{expected:.4}\n")));
        }
    }
}

#[test]
fn cli_duplication_strategies_count_late_occurrences() {
    use std::process::Command;
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("reads.fastq");
    let records = "@a\nACGT\n+\n5555\n@b\nTCCA\n+\n5555\n@c\nACGT\n+\n5555\n@d\nACGT\n+\n5555\n";
    std::fs::write(&input, records).unwrap();
    for (strategy, dedup, retained) in [
        ("prefix", "100.0000", 2),
        ("exact", "50.0000", 4),
        ("sample", "50.0000", 4),
        ("fastqc", "50.0000", 4),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
            .arg(&input)
            .args([
                "--quiet",
                "--no-zip",
                "--json",
                "-t",
                "2",
                "--dup-window",
                "2",
            ])
            .args(["--dup-strategy", strategy, "--dup-sample-percent", "100"])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let report = root.path().join("reads_fastqc");
        let data = std::fs::read_to_string(report.join("fastqc_data.txt")).unwrap();
        let json = std::fs::read_to_string(report.join("kira_qc.json")).unwrap();
        assert!(
            data.contains(&format!("#Total Deduplicated Percentage\t{dedup}\n")),
            "{strategy}"
        );
        assert!(
            json.contains(&format!("\"reads_analysed\": {retained},")),
            "{strategy}"
        );
        assert!(
            json.contains(&format!("\"strategy\": \"{strategy}\"")),
            "{strategy}"
        );
    }
}

#[test]
fn cli_attributes_reverse_complements_with_mismatches_and_ties() {
    use std::process::Command;
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("reads.fastq");
    let list = root.path().join("contaminants.txt");
    let reference = "CTTACAAGTCAGACTGGCGTCATG";
    let query = "CATGACGACAGTCTGACTTGTAAG";
    std::fs::write(&list, format!("Alpha\t{reference}\nBeta\t{reference}\n")).unwrap();
    std::fs::write(
        &input,
        format!("@read\n{query}\n+\n{}\n", "5".repeat(query.len())),
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
        .arg(&input)
        .args(["--quiet", "--json", "--no-zip", "-t", "1", "--contaminants"])
        .arg(&list)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report = root.path().join("reads_fastqc");
    let json = std::fs::read_to_string(report.join("kira_qc.json")).unwrap();
    assert!(json.contains("\"contaminant_database\": \"custom-"));
    for name in ["Alpha", "Beta"] {
        assert!(json.contains(&format!(
            "{{\"name\": \"{name}\", \"reverse_complement\": true, \"overlap_bp\": 24, \"mismatches\": 1, \"identity_percent\": 95.833333, \"reference_coverage_percent\": 100}}"
        )), "{json}");
    }
}

#[test]
fn fastqc_profile_uses_two_columns_and_fastqc_bucket_edges() {
    use std::process::Command;
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("reads.fastq");
    std::fs::write(
        &input,
        "@read\nCTGCAACTGAGTCCCGATCC\n+\n55555555555555555555\n".repeat(50),
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
        .arg(&input)
        .args([
            "--quiet",
            "--fastqc-compatible",
            "--json",
            "--no-zip",
            "-t",
            "2",
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report = root.path().join("reads_fastqc");
    let data = std::fs::read_to_string(report.join("fastqc_data.txt")).unwrap();
    assert!(
        data.contains("#Duplication Level\tPercentage of total\n>10")
            || data.contains("#Duplication Level\tPercentage of total\n1\t"),
        "{data}"
    );
    assert!(data.contains("\n>10\t100.000000\n"));
    assert!(data.contains("\n>50\t0.000000\n"));
    assert!(data.contains("\n>10k+\t0.000000\n"));
    assert!(!data.contains("Percentage of deduplicated"));
    let json = std::fs::read_to_string(report.join("kira_qc.json")).unwrap();
    assert!(json.contains("\"strategy\": \"fastqc\""));
    assert!(json.contains("\"percent_of_deduplicated\": 100"));
}

#[test]
fn exact_overrepresentation_threshold_does_not_emit_a_row() {
    use std::fmt::Write;
    use std::process::Command;
    let root = tempfile::tempdir().unwrap();
    let input = root.path().join("reads.fastq");
    let mut reads = String::new();
    for i in 0..1_000 {
        let seq = (0..5)
            .map(|shift| char::from(b"ACGT"[(i >> (2 * shift)) & 3]))
            .collect::<String>();
        writeln!(reads, "@read{i}\n{seq}\n+\n55555").unwrap();
    }
    std::fs::write(&input, reads).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
        .arg(&input)
        .args(["--quiet", "--fastqc-compatible", "--no-zip", "-t", "1"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report = std::fs::read_to_string(root.path().join("reads_fastqc/fastqc_data.txt")).unwrap();
    assert!(report.contains(">>Overrepresented sequences\tpass\n#Sequence\tCount\tPercentage\tPossible Source\n>>END_MODULE"));
}
