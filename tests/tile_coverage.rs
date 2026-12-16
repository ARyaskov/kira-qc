use std::io::Write;
use std::process::Command;

#[test]
fn late_tile_headers_and_unequal_cycle_coverage_are_reported() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("reads.fastq");
    let mut input = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
    let first_block = format!("@ordinary\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100));
    for _ in 0..11_000 {
        input.write_all(first_block.as_bytes()).unwrap();
    }
    writeln!(input, "@MK:1:FLOW:1:1001:1:1\nA\n+\nI").unwrap();
    writeln!(input, "@MK:1:FLOW:1:1002:1:1\nAC\n+\nII").unwrap();
    input.flush().unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
        .args(["--quiet", "--phred-offset", "33", "--no-zip", "--nogroup"])
        .arg(path)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report =
        std::fs::read_to_string(directory.path().join("reads_fastqc/fastqc_data.txt")).unwrap();
    let tile = report
        .split(">>Per tile sequence quality\t")
        .nth(1)
        .unwrap();
    let tile = tile.split(">>END_MODULE").next().unwrap();
    assert!(tile.starts_with("pass\n"));
    assert!(tile.contains("1001\t1\t0.00000\n"));
    assert!(!tile.contains("1001\t2\t"));
    assert!(tile.contains("1002\t2\t0.00000\n"));
    let html = std::fs::read_to_string(directory.path().join("reads_fastqc.html")).unwrap();
    let section = html
        .split("id=\"per_tile_sequence_quality\"")
        .nth(1)
        .unwrap();
    let figure = section
        .split("</svg>")
        .find(|svg| svg.contains("#ffffff"))
        .unwrap();
    // The uncovered cell stays blank. There are three measured, neutral cells.
    assert_eq!(figure.matches(r##"fill="#ffffff""##).count(), 3);
}

#[test]
fn repeated_tile_numbers_remain_separate_across_flowcells_and_lanes() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("reads.fastq");
    std::fs::write(
        &path,
        "@MK:1:FLOWA:1:1001:1:1\nA\n+\nI\n@MK:1:FLOWA:2:1001:1:1\nA\n+\n!\n@MK:1:FLOWB:1:1001:1:1\nA\n+\n5\n",
    ).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
        .args(["--quiet", "--phred-offset", "33", "--no-zip"])
        .arg(path)
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let report =
        std::fs::read_to_string(directory.path().join("reads_fastqc/fastqc_data.txt")).unwrap();
    let tile_section = report
        .split(">>Per tile sequence quality\t")
        .nth(1)
        .unwrap();
    let tile_section = tile_section.split(">>END_MODULE").next().unwrap();
    for tile in 1..=3 {
        assert!(tile_section.contains(&format!("\n{tile}:1001\t1\t0.00000\n")));
    }
}
