# FastQC compatibility

The duplication and overrepresentation modules use the first 50 bases of
each read as the sequence key by default. Set `--dup-length` to choose a
different comparison length from 1 through 1024. Reads shorter than the
comparison length contribute their full sequence.

## Duplication strategies

`--dup-strategy prefix` counts sequence keys in the first `--dup-window`
reads. `--dup-strategy exact` counts keys throughout the file. Both fail if
the distinct key budget is exceeded.

`--dup-strategy fastqc` tracks the first 100,000 distinct keys and continues
counting them in the rest of the file. Its duplication estimate corrects for
unobserved keys using the FastQC 0.12.1 model. Overrepresentation uses the
total number of reads as its denominator.

`--dup-strategy sample` retains all occurrences of each sampled sequence key
across the file. The default inclusion rate is 10%, adjustable with
`--dup-sample-percent`. This deterministic sample estimates the deduplicated
fraction as the ratio of distinct retained keys to retained reads. This ratio
can be noisy for small samples and libraries dominated by a few sequence
keys. Overrepresentation percentages use the full input count and report
only the sampled keys.

## Adapter content

For short reads, `adapter_content` in JSON divides counts at each cycle by
the number of reads reaching that cycle. The `adapter_position_coverage`
array records those denominators starting at cycle 1.

The `fastqc_adapter_content` table divides counts by the total number of
reads and reports adapter start coordinates through the last position that
can fit the longest probe. Once an adapter is found, it contributes at
every subsequent reported start coordinate. `fastqc_adapter_status` applies
the 5% and 10% thresholds to that table.

## Contaminant attribution

The versioned built-in catalogue and custom lists are searched on both
strands. An ungapped overlap of at least 20 bases allows one mismatch.
Shorter matches require an exact match across the shorter sequence.
Candidates are ranked by overlap length and then by the number of
mismatches, retaining every tied match. JSON records orientation, overlap,
mismatches, percent identity, and coverage of the reference separately.
Attribution is based on the reported sequence key.

## Compatibility profile

Use `--fastqc-compatible` with short reads to select the FastQC duplication
strategy, library-normalized adapter content, and the two-column FastQC
0.12.1 duplication table. JSON retains both adapter rate definitions and
both duplication fractions. K-mer analysis and long-read mode are excluded
from this profile. The profile targets the supported report modules and
does not implement every FastQC input format or command-line option.

Explicit sample names override the FastQC Filename field for both files and
stdin so MultiQC can distinguish identically named inputs. JSON keeps the
original filename. The FastQC text exchange format always includes Basic
Statistics as required metadata even if this section is hidden elsewhere.
