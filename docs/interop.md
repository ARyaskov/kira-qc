# Interoperability checks

The opt-in harness uses a small synthetic FASTQ and equivalent SAM file.
Install the tools for the checks you want to run and put their executables on
`PATH`. Pass a built kira-qc executable to the harness.

```sh
python3 scripts/interop.py target/debug/kira-qc seqkit nanostat
python3 scripts/interop.py target/debug/kira-qc fastp samtools
python3 scripts/interop.py target/debug/kira-qc all
```

A missing executable or a comparison failure exits with a nonzero status.
The fixture and reports are temporary. The script does not download tools or
use sample datasets. The versions below identify the upstream contracts
reviewed when writing the checks.

| Check | Upstream documentation | Compared outputs |
|---|---|---|
| `seqkit` | [SeqKit 2.14.0](https://github.com/shenwei356/seqkit/releases/tag/v2.14.0), [stats](https://bioinf.shenwei.me/seqkit/usage/#stats) | Read and base counts, min, mean, max and N50 length |
| `nanostat` | [NanoStat 1.6.0](https://pypi.org/project/NanoStat/1.6.0/), [summary format](https://github.com/wdecoster/nanostat) | Read and base counts, mean length and N50 |
| `fastp` | [fastp 1.4.0](https://github.com/OpenGene/fastp/releases/tag/v1.4.0), [JSON summary](https://github.com/OpenGene/fastp/blob/v1.4.0/src/jsonreporter.cpp) | Read and base counts before and after single-end minimum-length filtering |
| `samtools` | [samtools 1.25](https://github.com/samtools/samtools/releases/tag/1.25), [fastq command](https://www.htslib.org/doc/samtools-fasta.html) | Basic statistics, length summary and quality distribution of stdin against the identical file input |

Mean length comparisons allow for one-decimal rounding by the reference tool.
The samtools check uses single-end unmapped reads with qualities preserved.
For paired BAM inputs, group the alignments by query name and choose the
appropriate mate outputs according to the samtools manual.

## Workflow examples

The examples take one Phred+33 FASTQ and put a ZIP and standalone HTML in the
chosen output directory. The archive contains `kira_qc.json` and the tabular
reports. Specify a distinct sample name per run. Run with kira-qc available on
the workflow worker's `PATH`.

[Nextflow 26.10.8](https://github.com/nextflow-io/nextflow/releases/tag/v26.10.8)
supports the DSL2 [process syntax](https://docs.seqera.io/nextflow/process) used
by the example.

```sh
nextflow run examples/workflows/main.nf --reads reads.fastq.gz --sample sample_R1 --outdir qc
```

[Snakemake 9.27.2](https://github.com/snakemake/snakemake/releases/tag/v9.27.2)
supports the [rule and shell syntax](https://snakemake.readthedocs.io/en/stable/snakefiles/rules.html)
used by the example.

```sh
snakemake --snakefile examples/workflows/Snakefile --cores 2 \
  --config reads=reads.fastq.gz sample=sample_R1 outdir=qc
```
