use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output, Stdio};

fn run(out: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-qc"))
        .args(["--quiet", "--threads", "1", "--outdir"])
        .arg(out)
        .args(args)
        .output()
        .expect("run kira-qc")
}

fn success(result: Output) {
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
}

fn fail(result: Output, message: &str) {
    assert!(!result.status.success(), "unexpected success");
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(stderr.contains(message), "{stderr}");
}

const FIRST: &str = "@read-a/1\nACG\n+\nIII\n@read-b 1:N:0:TG\nGC\n+\n55\n";
const SECOND: &str = "@read-a/2\nACTT\n+\n5555\n@read-b 2:N:0:TG\nC\n+\nI\n";

#[test]
fn paired_files_and_interleaved_stdin_produce_equal_joint_statistics() {
    let temporary = tempfile::tempdir().unwrap();
    let root = temporary.path();
    let first = root.join("sample_R1.fastq.gz");
    let second = root.join("sample_R2.fastq");
    let mut gzip = flate2::write::GzEncoder::new(
        File::create(&first).unwrap(),
        flate2::Compression::default(),
    );
    gzip.write_all(FIRST.as_bytes()).unwrap();
    gzip.finish().unwrap();
    fs::write(&second, SECOND).unwrap();
    let paired_out = root.join("paired");
    success(run(
        &paired_out,
        &[
            "--paired",
            "--noextract",
            first.to_str().unwrap(),
            second.to_str().unwrap(),
        ],
    ));
    assert!(paired_out.join("sample_R1_fastqc.zip").is_file());
    assert!(paired_out.join("sample_R2_fastqc.zip").is_file());
    assert!(!paired_out.join("sample_R1_fastqc").exists());
    let summary = fs::read_to_string(paired_out.join("sample_paired_summary.tsv")).unwrap();
    assert!(summary.contains("Total\tNA\tNA\tNA\tNA\t2"));
    assert!(summary.contains("Length\t2\t3\t1\t1\t1"));
    assert!(summary.contains("Length\t2\t3\t4\t7\t1"));
    assert!(summary.contains("Quality\t20\t20\t40\t40\t1"));
    assert!(summary.contains("Quality\t40\t40\t20\t20\t1"));

    let piped_out = root.join("interleaved");
    let mut child = Command::new(env!("CARGO_BIN_EXE_kira-qc"))
        .args([
            "--interleaved",
            "--quiet",
            "--threads",
            "1",
            "--no-zip",
            "--sample-name",
            "piped",
            "--outdir",
        ])
        .arg(&piped_out)
        .arg("-")
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let (a, b) = FIRST.split_once("@read-b").unwrap();
    let (c, d) = SECOND.split_once("@read-b").unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(format!("{a}{c}@read-b{b}@read-b{d}").as_bytes())
        .unwrap();
    success(child.wait_with_output().unwrap());
    assert_eq!(
        fs::read_to_string(piped_out.join("piped_paired_summary.tsv")).unwrap(),
        summary
    );
    for mate in ["R1", "R2"] {
        let report =
            fs::read_to_string(piped_out.join(format!("piped_{mate}_fastqc/fastqc_data.txt")))
                .unwrap();
        assert!(report.contains(&format!("Filename\tpiped_{mate}\n")));
        assert!(report.contains("Total Sequences\t2"));
    }
}

#[test]
fn invalid_pairs_publish_no_report() {
    let temporary = tempfile::tempdir().unwrap();
    let root = temporary.path();
    let first = root.join("r1.fastq");
    let second = root.join("r2.fastq");
    fs::write(&first, FIRST).unwrap();
    let output = root.join("out");
    let args = [
        "--paired",
        first.to_str().unwrap(),
        second.to_str().unwrap(),
    ];
    for (content, message) in [
        (
            SECOND.replace("read-b", "read-c"),
            "fragment ID mismatch at pair 2",
        ),
        (
            SECOND.replace(" 2:N:", " 1:N:"),
            "unexpected CASAVA mate designation at pair 2",
        ),
        (
            SECOND.replace("/2", "/1"),
            "unexpected mate designation at pair 1",
        ),
        (
            SECOND.split_once("@read-b").unwrap().0.to_owned(),
            "different numbers of records",
        ),
    ] {
        fs::write(&second, content).unwrap();
        fail(run(&output, &args), message);
        assert!(!output.exists());
    }
    fs::write(&first, "@read-a/1\nACG\n+\nIII\n").unwrap();
    fail(
        run(&output, &["--interleaved", first.to_str().unwrap()]),
        "different numbers of records",
    );
    assert!(!output.exists());
}

#[test]
fn second_mate_quality_error_keeps_previous_reports() {
    let temporary = tempfile::tempdir().unwrap();
    let root = temporary.path();
    let first = root.join("sample_R1.fastq");
    let second = root.join("sample_R2.fastq");
    let output = root.join("out");
    let args = [
        "--paired",
        "--no-zip",
        "--phred-offset",
        "64",
        first.to_str().unwrap(),
        second.to_str().unwrap(),
    ];
    fs::write(&first, FIRST.replace("55", "II")).unwrap();
    fs::write(&second, SECOND.replace("5555", "IIII")).unwrap();
    success(run(&output, &args));
    let filenames = [
        "sample_R1_fastqc/fastqc_data.txt",
        "sample_R2_fastqc/fastqc_data.txt",
        "sample_paired_summary.tsv",
    ];
    let before = filenames.map(|filename| fs::read(output.join(filename)).unwrap());
    fs::write(&first, FIRST.replace("55", "JJ")).unwrap();
    fs::write(&second, SECOND).unwrap();
    fail(run(&output, &args), "invalid quality for Phred+64");
    assert_eq!(
        filenames.map(|filename| fs::read(output.join(filename)).unwrap()),
        before
    );
}
