# Validation and performance

The compatibility job runs the installed CLI against FastQC 0.12.1 and MultiQC
1.33 and 1.35. It compares numeric tables and module statuses for base quality, GC,
tile quality, strict adapter content, duplication, and overrepresentation.
The fixtures include mixed read lengths, duplication counts at bin boundaries,
a sample larger than the FastQC distinct-key limit, and a sequence exactly
at the overrepresentation threshold. The test compares sequence identity,
count and frequency for overrepresentation. Contaminant source names follow
the project's own catalogue and matcher.

MultiQC checks cover ZIP and extracted reports, rerunning into the same
directory, filename collisions resolved by explicit sample names, named stdin,
and imported counts, deduplication results and statuses. Run the same checks
locally from the repository root after installing the pinned MultiQC release
in a virtual environment and unpacking the official FastQC distribution.

```sh
cargo build --locked
python tests/fastqc_compatibility.py target/debug/kira-qc /path/to/FastQC
```

## Benchmarks

Use a release build on macOS or Linux. The harness requires Python 3.10 or
later and the system `/usr/bin/time` with its BSD or GNU RSS reporting option.
It generates equivalent plain FASTQ, gzip and BGZF inputs, runs the CLI at
1, 2, 4, 8 and 16 threads, and writes a JSON record.

```sh
cargo build --release --locked
python scripts/benchmark.py target/release/kira-qc --output benchmark.json
```

Provide an existing uncompressed FASTQ with `--input`. Pass existing compressed
copies with `--gzip-input` and `--bgzf-input` to benchmark their original block
layout and compression levels. The harness verifies the decoded content of
every compressed input against the uncompressed FASTQ. Use `--formats` and
`--threads` to limit the matrix, `--mode long` for long reads, and `--reads`,
`--length`, and `--seed` to select synthetic datasets.

Each sample records elapsed time, peak RSS, throughput in millions of reads
and bases per second, and available `KIRA_STATS` timings for parsing,
processing, queue wait, reduction, and report generation. ZIP output is
enabled by default and can be excluded with `--no-zip`. The harness checks
normalized JSON across the matrix and compares ZIP bytes across thread
counts for the same input format using a fixed report timestamp. Peak RSS
includes memory-mapped pages resident during the run. Parsing time includes
decompression, and summed worker times can exceed elapsed time.

Report the binary hash, input hash, CPU, operating system, compiler and
release options alongside any comparison. Repeat on the same host and input
before attributing a speed difference to a code change. The harness verifies
equivalence within one run and does not set machine-independent
performance thresholds.
