use std::process::Command;
#[test]
fn late_contradictions_do_not_publish_a_misdecoded_report() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("reads.fq");
    let record = format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "K".repeat(100));
    std::fs::write(&path, record.repeat(90_000) + "@last\nA\n+\n!\n").unwrap();
    let run = |offset: &str| {
        Command::new(env!("CARGO_BIN_EXE_kira-qc"))
            .arg(&path)
            .args(["--json", "--quiet", "--phred-offset", offset, "-t", "2"])
            .output()
            .unwrap()
    };
    let rejected = run("auto");
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("read 90001"));
    assert!(!dir.path().join("reads_fastqc.zip").exists());
    assert!(run("33").status.success());
    let json = || std::fs::read_to_string(dir.path().join("reads_fastqc/kira_qc.json")).unwrap();
    assert!(json().contains("\"encoding_ambiguous\": false"));
    std::fs::write(&path, "@read\nA\n+\nI\n").unwrap();
    assert!(run("auto").status.success());
    assert!(json().contains("\"encoding_ambiguous\": true"));
}
