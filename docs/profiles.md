# QC profiles

## Tile coverage

The standard tile analysis compares each tile to the mean of tiles with
observations at the same cycle, then averages the deviations within each
reported base group. Groups with no observations on a tile are omitted. The
baseline gives equal weight to each covered tile and includes the current tile.
A cycle covered by a single tile cannot contribute evidence of a deviation.
Headers are evaluated through the end of the input. Flowcell and lane each
contribute to the group identity, and each group has an independent baseline.
When more than one group is present, the tile label uses a one-based group
index in input order followed by the original tile number.

## Long reads

Use `--mode long --long-profile generic-long|ont|pacbio-hifi`. The default
`generic-long` keeps the quality distribution descriptive. The optional
profiles provide review defaults for the median of the rounded read quality
histogram. ONT fails below Q7 and warns below Q10. PacBio HiFi fails below Q20
and warns below Q25. These defaults are screening heuristics. Each laboratory
should review the distributions against its platform, chemistry and pipeline.

A variable length distribution is expected for long reads. Empty reads fail
the length check, and GC shape is descriptive because a normal distribution
need not fit a long-read library. Reported N10, N25, N50, N75, N90, N95, L50 and
L90 use the full read-length distribution. Median length is the mean of the middle
observations when there are two middle reads.

JSON includes the fractions of analyzed reads and bases at Q7, Q10, Q20 and
Q30, the mean error probability across bases and a sparse length-by-read-quality
histogram. Read fractions use probability-averaged quality before rounding and
exclude empty reads. The joint histogram uses rounded read-quality bins. Base
fractions use the individual base qualities.

## Positional k-mer enrichment

`--kmers` samples one k-mer start per eligible read using a fixed hash of the
input read index. Windows containing ambiguous bases are omitted. Counts reflect
the sample, and positions are the midpoints of relative bins, expressed as
percentages of read length. The bound uses random placement conditional on the
sampled motif total and bin sizes, adjusted over all motifs and bins. It assumes
a homogeneous background across bins and independent reads. PCR duplicates and
mixtures of libraries can violate those assumptions. Each bin is evaluated, and
only bins meeting both the enrichment and adjusted probability criteria are
eligible for reporting.
