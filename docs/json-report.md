# JSON report version 1.0

Pass `--json` to write `kira_qc.json` alongside the other report artifacts.
Its `schema_version` describes the format independently of the binary's
`version`. Use the [JSON schema](schema/kira-qc-1.0.json) to check metadata,
statuses and provenance. Module payloads are optional and depend on the active
analysis modules. Readers should allow additional properties.

Read and base totals and integer histogram counts are written as decimal
integers, including values above 2^53. Consumers should parse those fields
as integers to preserve every digit. Earlier builds could emit a decimal
fraction for large totals and lose precision through floating-point conversion.

The `analysis` object records the effective QC profile, sample identity used
by compatible reports, positional grouping, sampling and thresholds. Each
module is either active, ignored via a limits file, or unavailable with a
reason. The duplication sampling block is shared with overrepresentation even
when the duplication module is hidden. A prefix setting of zero means every
input read. The retained-read fraction describes actual coverage. It is
distinct from the configured percentage of sampled sequence keys.

Thresholds apply to built-in rules. A null threshold means that rule does not
set the corresponding status. For k-mers, the probability rule is required
in addition to the enrichment ratio. Encoding metadata distinguishes explicit
selection, an automatic estimate, and the default for long reads. Thread count
is omitted because changing it leaves scientific results and report bytes
unchanged when the timestamp is fixed with `SOURCE_DATE_EPOCH`.

The `provenance` object records adapter and contaminant libraries. Fingerprints
are an XXH3 128-bit checksum of the loaded records in their original order.
Each record contributes its UTF-8 name and the probe sequence. Each field is
prefixed with its byte length as an unsigned little-endian 64-bit integer.
Comments and delimiters in source files are outside the fingerprint. For
reproducibility, retain the original input and any custom reference files.
Rust library callers can provide a `Provenance` value to
`write_with_provenance`. Legacy library methods omit references and runtime
settings they do not receive.
