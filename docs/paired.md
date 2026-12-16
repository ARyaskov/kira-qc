# Paired-end quality control

Use `--paired` with two files in R1 and R2 order, or `--interleaved` with one
file or standard input. The same input compression formats as single-end QC
are accepted.

```sh
kira-qc --paired sample_R1.fastq.gz sample_R2.fastq.gz -o qc
kira-qc --interleaved - --sample-name sample -o qc < sample.interleaved.fastq
```

Kira QC reads the mates in lockstep, checks equal record counts and compares
fragment identifiers before writing any reports. For interleaved input, an
unmatched final read is an error. Mate numbers, when present, must match the
input order. The identifier conventions are terminal `/1` and `/2`, CASAVA
mate descriptions, and SRA accessions with spot and mate suffixes. Unmarked
identifiers must match byte-for-byte. Pair order between otherwise identical
unmarked reads cannot be inferred from their headers.

The normal mode for multiple inputs remains independent QC per file. Paired
input produces two FastQC-style reports named `<sample>_R1_fastqc` and
`<sample>_R2_fastqc`. Their report identities are distinct for MultiQC.
The sample name comes from `--sample-name` or from the first file's name
after stripping a terminal mate suffix such as `_R1`. Stdin defaults to `stdin`.

The `<sample>_paired_summary.tsv` file contains a total pair count, a joint
length histogram, and a joint quality histogram. Length intervals are
inclusive powers-of-two bins with a separate zero-length bin. Each quality
axis uses the Phred offset selected by the corresponding mate's QC. Short
mode groups by the integer arithmetic mean Phred score. Long mode groups
by the rounded Phred score of the mean error probability. Empty reads have
missing quality and appear as `NA`.

Validation streams through temporary unpacked FASTQ files, which are removed
when the run finishes. The temporary filesystem must fit both unpacked mates.
The reports and summary are published together after the validation and both
mate analyses succeed. Separate FASTQ inputs may include one standard-input
stream.
