use std::io::Write;
use std::process::Command;

fn long_report(records: &[(usize, u8)], mode: &str, args: &[&str]) -> String {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("reads.fastq");
    let mut input = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
    for (i, &(length, quality)) in records.iter().enumerate() {
        writeln!(
            input,
            "@read{i}\n{}\n+\n{}",
            "A".repeat(length),
            (quality as char).to_string().repeat(length)
        )
        .unwrap();
    }
    input.flush().unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
        .args([
            "--quiet",
            "--phred-offset",
            "33",
            "--no-zip",
            "--mode",
            mode,
        ])
        .args(args)
        .arg(path)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    std::fs::read_to_string(directory.path().join("reads_fastqc/fastqc_data.txt")).unwrap()
}

#[test]
fn long_length_statistics_cover_dense_sparse_and_weighted_boundaries() {
    let report = long_report(
        &[(70_000, b'I'), (20_000, b'I'), (10_000, b'I')],
        "long",
        &[],
    );
    for row in [
        "Min\t10000",
        "Max\t70000",
        "Median\t20000",
        "Mean\t33333.3",
        "N50\t70000",
        "N90\t20000",
        "Total Bases\t100000",
        "10k-99k\t3",
    ] {
        assert!(report.contains(&format!("\n{row}\n")), "{row}");
    }
}

#[test]
fn long_profiles_and_quality_thresholds_use_technology_and_coverage() {
    let records = [(100, b'I'), (200, b'0')]; // Q40 and Q15
    let ont = long_report(&records, "long", &["--long-profile", "ont"]);
    let hifi = long_report(&records, "long", &["--long-profile", "pacbio-hifi"]);
    let generic = long_report(&records, "long", &[]);
    assert!(ont.contains(">>Per sequence quality scores\tpass"));
    assert!(hifi.contains(">>Per sequence quality scores\tfail"));
    assert!(generic.contains(">>Per sequence quality scores\tpass"));
    assert!(generic.contains(">>Sequence Length Distribution\tpass"));
    for row in [
        "Median\t150",
        "N10\t200",
        "N95\t100",
        "L50\t1",
        "L90\t2",
        "20\t1\t100",
    ] {
        assert!(generic.contains(&format!("\n{row}\n")), "{row}");
    }
}
