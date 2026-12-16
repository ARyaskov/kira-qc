"""Exercise the versioned JSON metadata through the compiled CLI."""

import argparse
import json
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from jsonschema import Draft202012Validator, FormatChecker


def run_checks(binary):
    schema = json.loads((Path(__file__).resolve().parents[1] / "docs/schema/kira-qc-1.0.json").read_text())
    Draft202012Validator.check_schema(schema)
    validator = Draft202012Validator(schema, format_checker=FormatChecker())
    with TemporaryDirectory() as temporary:
        root = Path(temporary)
        reads = root / "reads.fastq"
        reads.write_text("@read\nACGTACGT\n+\nIIIIIIII\n" * 4)
        adapters = root / "adapters.txt"
        adapters.write_text("adapter\tACGTACGT\n")
        contaminants = root / "contaminants.txt"
        contaminants.write_text("known reference\tACGTACGT\n")
        limits = root / "limits.txt"
        limits.write_text("duplication ignore 1\n")

        def report(sample, *args):
            subprocess.run(
                [str(binary), str(reads), "-t", "1", "--sample-name", sample,
                 "--quiet", "--json", "--no-zip", *args],
                check=True,
            )
            document = json.loads((root / f"{sample}_fastqc/kira_qc.json").read_text())
            validator.validate(document)
            return document

        builtin = report("builtin")
        observed = report(
            "custom", "--adapters", str(adapters), "--contaminants", str(contaminants),
            "--limits", str(limits), "--dup-window", "2", "--nogroup",
        )
        assert observed["schema_version"] == "1.0"
        assert re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ", observed["generated_at"])
        assert observed["encoding_source"] == "automatic"
        assert observed["phred_offset"] == 33
        assert observed["encoding_ambiguous"] is True
        assert observed["filename"] == "reads.fastq"
        analysis = observed["analysis"]
        assert analysis["memory_limit_mib"] == 2048
        strict = report("strict", "--fastqc-compatible")
        assert strict["analysis"]["duplication_sampling"]["strategy"] == "fastqc"
        assert analysis["report_sample_key"] == "custom"
        assert analysis["position_grouping"] == "per-cycle"
        assert analysis["input_source"] == "file"
        assert set(analysis["active_modules"]) == set(observed["statuses"])
        assert analysis["ignored_modules"] == ["sequence_duplication_levels"]
        assert "overrepresented_sequences" in analysis["active_modules"]
        assert "duplication" not in observed
        assert analysis["duplication_sampling"] == {
            "strategy": "prefix", "comparison_bases": 50, "prefix_reads": 2,
            "reads_retained": 2, "total_reads": 4, "retained_read_fraction": 0.5,
            "whole_file": False,
        }
        assert analysis["kmer_sampling"] is None
        assert {
            "module": "per_tile_sequence_quality", "reason": "no_usable_tile_data"
        } in analysis["unavailable_modules"]
        assert {
            "module": "per_base_sequence_quality", "metric": "lower_quartile_q",
            "operator": "<", "warn": 10, "fail": 5,
        } in analysis["thresholds"]
        for reference in ["adapters", "contaminants"]:
            supplied = observed["provenance"][reference]
            assert supplied["source"] == "custom"
            assert supplied["entries"] == 1
            assert re.fullmatch("[a-f0-9]{32}", supplied["fingerprint"])
            assert supplied["fingerprint_algorithm"] == "xxh3-128-length-prefixed-v1"
            assert supplied["fingerprint"] != builtin["provenance"][reference]["fingerprint"]

        adapters.write_text("# Comment outside the effective reference set\nadapter\tACGTACGT\n")
        same = report("same", "--adapters", str(adapters))
        adapters.write_text("adapter\tACGTACGA\n")
        changed = report("changed", "--adapters", str(adapters))
        assert same["provenance"]["adapters"] == observed["provenance"]["adapters"]
        assert changed["provenance"]["adapters"] != same["provenance"]["adapters"]
        threshold_profile = report("long", "--mode", "long", "--long-profile", "pacbio-hifi")
        assert threshold_profile["analysis"]["profile"] == "pacbio-hifi"
        assert threshold_profile["analysis"]["duplication_sampling"] is None
        assert threshold_profile["encoding_source"] == "long-read default"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    arguments = parser.parse_args()
    run_checks(arguments.binary.resolve())
