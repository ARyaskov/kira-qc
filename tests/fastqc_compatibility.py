"""Compare CLI reports with FastQC 0.12.1 and import them through MultiQC."""

import argparse
import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile


def run(*command, **kwargs):
    subprocess.run(command, check=True, **kwargs)


def sections(archive_path, sample):
    with ZipFile(archive_path) as archive:
        text = archive.read(f"{sample}_fastqc/fastqc_data.txt").decode("utf-8")
    assert text.splitlines()[0] == "##FastQC\t0.12.1"
    data = {}
    for module in text.split(">>END_MODULE"):
        lines = module.splitlines()
        for index, line in enumerate(lines):
            if line.startswith(">>"):
                name, status = line[2:].split("\t")
                data[name] = (status, [row.split("\t") for row in lines[index + 1:]])
                break
    return data


def multiqc(root, archives):
    run(
        sys.executable, "-m", "multiqc", "-m", "fastqc", "--require-logs",
        "--no-report", "--outdir", str(root), *map(str, archives),
    )
    source = root / "multiqc_data/multiqc_fastqc.txt"
    with source.open(encoding="utf-8", newline="") as table:
        rows = list(csv.DictReader(table, delimiter="\t"))
    assert len({row["Sample"] for row in rows}) == len(rows)
    return {row["Sample"]: row for row in rows}


def reference_report(fastqc, sample, reference):
    reference.mkdir(exist_ok=True)
    run(
        "java", "-Djava.awt.headless=true", "-Dfastqc.quiet=true",
        f"-Dfastqc.output_dir={reference}", "-cp", f"{fastqc}{os.pathsep}{fastqc / '*'}",
        "uk.ac.babraham.FastQC.FastQCApplication", str(sample),
    )
    return reference / f"{sample.stem}_fastqc.zip"


def compare_section(expected, actual, columns, tolerance):
    assert len(expected[1]) > 1, "empty reference table"
    assert actual[0] == expected[0], (expected[0], actual[0])
    for lhs, rhs in zip(expected[1][1:], actual[1][1:], strict=True):
        assert lhs[:columns] == rhs[:columns], (lhs, rhs)
        for a, b in zip(map(float, lhs[columns:]), map(float, rhs[columns:]), strict=True):
            assert math.isclose(a, b, rel_tol=0, abs_tol=tolerance), (lhs, rhs)


def verify_gc(binary, fastqc, root):
    sample = root / "gc.fastq"
    with sample.open("wb") as out:
        for i, seq in enumerate([b"A" * 100 + b"G" * 50] * 20 +
                                [b"G" * 21 + b"A" * 30] * 80 +
                                [b"G" * 24 + b"A" * 27] * 150 +
                                [b"G" * 29 + b"A" * 22] * 35):
            out.write(f"@read{i}\n".encode() + seq + b"\n+\n" + b"5" * len(seq) + b"\n")
    expected = reference_report(fastqc, sample, root / "metrics-reference")
    run(str(binary), str(sample), "--quiet", "-o", str(root / "metrics-candidate"))
    module = "Per sequence GC content"
    compare_section(sections(expected, "gc")[module],
                    sections(root / "metrics-candidate/gc_fastqc.zip", "gc")[module], 1, 1e-9)


def verify_tiles(binary, fastqc, root):
    sample = root / "tiles.fastq"
    with sample.open("wb") as out:
        for tile, count, quality in [(1001, 900, b"?"), (1002, 100, b"3")]:
            for i in range(count):
                out.write(f"@MK:1:FLOW:1:{tile}:{i}:1\n".encode()
                          + b"ACGT" * 10 + b"\n+\n" + quality * 40 + b"\n")
    expected = reference_report(fastqc, sample, root / "metrics-reference")
    run(str(binary), str(sample), "--quiet", "-o", str(root / "metrics-candidate"))
    module = "Per tile sequence quality"
    actual = sections(root / "metrics-candidate/tiles_fastqc.zip", "tiles")[module]
    assert actual[0] == "warn"
    compare_section(sections(expected, "tiles")[module], actual, 2, 0.005)


def verify_imported_metric_statuses(root):
    candidate = multiqc(root / "multiqc-metrics-candidate", [root / "metrics-candidate"])
    reference = multiqc(root / "multiqc-metrics-reference", [root / "metrics-reference"])
    assert set(candidate) == set(reference) == {"gc", "tiles"}
    key_by_sample = {
        "gc": "per_sequence_gc_content",
        "tiles": "per_tile_sequence_quality",
    }
    for sample, key in key_by_sample.items():
        assert candidate[sample][key] == reference[sample][key], (
            sample, key, candidate[sample][key], reference[sample][key]
        )
        assert candidate[sample]["Total Sequences"] == reference[sample]["Total Sequences"]


def verify_directory_import(binary, root):
    sample = root / "rerun.fastq"
    reports = root / "rerun-reports"
    command = (str(binary), str(sample), "--quiet", "-o", str(reports))
    record = b"@read\nACGT\n+\n5555\n"
    sample.write_bytes(record * 5)
    run(*command, "--json")
    extracted = reports / "rerun_fastqc"
    unrelated = extracted / "notes.txt"
    unrelated.write_text("keep", encoding="utf-8")

    sample.write_bytes(record * 7)
    run(*command, "--noextract")
    assert not (extracted / "fastqc_data.txt").exists()
    assert not (extracted / "kira_qc.json").exists()
    assert unrelated.read_text(encoding="utf-8") == "keep"
    imported = multiqc(root / "multiqc-rerun-zip", [reports])
    assert set(imported) == {"rerun"}
    assert float(imported["rerun"]["Total Sequences"]) == 7

    sample.write_bytes(record * 9)
    run(*command, "--no-zip")
    assert not (reports / "rerun_fastqc.zip").exists()
    imported = multiqc(root / "multiqc-rerun-extracted", [reports])
    assert set(imported) == {"rerun"}
    assert float(imported["rerun"]["Total Sequences"]) == 9


def write_record(stream, sequence):
    stream.write(f"@read\n{sequence}\n+\n{'5' * len(sequence)}\n")


def compare_duplication(expected, actual):
    label, value = expected[1][0]
    actual_label, actual_value = actual[1][0]
    assert label == actual_label == "#Total Deduplicated Percentage"
    assert math.isclose(float(value), float(actual_value), rel_tol=0, abs_tol=0.0001)
    header = ["#Duplication Level", "Percentage of total"]
    assert expected[1][1] == actual[1][1] == header
    compare_section((expected[0], expected[1][1:]), (actual[0], actual[1][1:]), 1, 0.000001)
    return float(value)


def compare_overrepresentation(expected, actual):
    assert expected[0] == actual[0], (expected[0], actual[0])
    expected_rows = {row[0]: row[1:3] for row in expected[1][1:]}
    actual_rows = {row[0]: row[1:3] for row in actual[1][1:]}
    assert expected_rows.keys() == actual_rows.keys(), (expected_rows.keys(), actual_rows.keys())
    for key, (count, percentage) in expected_rows.items():
        actual_count, actual_percentage = actual_rows[key]
        assert int(count) == int(actual_count), (key, count, actual_count)
        assert math.isclose(float(percentage), float(actual_percentage), rel_tol=0, abs_tol=1e-9)


def verify_strict_profile(binary, fastqc, root):
    sample = root / "strict.fastq"
    prefix = "ATGCGGTACA" * 5
    with sample.open("w", encoding="ascii") as stream:
        for _ in range(25):
            write_record(stream, prefix + "CCGTTCGAGC")
            write_record(stream, prefix + "TCGTTCGAGC")
        for _ in range(100):
            write_record(stream, "CACTAGATCGGAAGAGAGGTCATGACG")
    expected = reference_report(fastqc, sample, root / "strict-reference")
    output = root / "strict-candidate"
    run(str(binary), str(sample), "--fastqc-compatible", "--quiet", "-t", "2", "-o", str(output))
    actual = output / "strict_fastqc.zip"
    reference = sections(expected, "strict")
    candidate = sections(actual, "strict")
    module = "Sequence Duplication Levels"
    deduplicated = compare_duplication(reference[module], candidate[module])
    assert math.isclose(deduplicated, 100 * 2 / 150)
    bins = {level: float(value) for level, value in candidate[module][1][2:]}
    assert math.isclose(bins[">10"], 100 / 3, abs_tol=0.000001)
    assert math.isclose(bins[">50"], 200 / 3, abs_tol=0.000001)

    module = "Adapter Content"
    assert reference[module][1][0] == candidate[module][1][0]
    compare_section(reference[module], candidate[module], 1, 0.051)
    # Require a real match among the shorter reads.
    assert any(float(value) > 0 for row in candidate[module][1][1:] for value in row[1:])

    module = "Overrepresented sequences"
    compare_overrepresentation(reference[module], candidate[module])
    assert len(candidate[module][1]) == 3
    return expected, actual, deduplicated


def verify_freeze(binary, fastqc, root):
    sample = root / "freeze.fastq"
    with sample.open("w", encoding="ascii") as stream:
        for values in (range(100_020), range(1_000)):
            for n in values:
                key = "".join("ACGT"[(n >> (2 * i)) & 3] for i in range(10))
                write_record(stream, key + "CGTACGAATCGT")
    expected = reference_report(fastqc, sample, root / "freeze-reference")
    output = root / "freeze-candidate"
    run(str(binary), str(sample), "--fastqc-compatible", "--quiet", "-t", "4", "-o", str(output))
    module = "Sequence Duplication Levels"
    actual = output / "freeze_fastqc.zip"
    deduplicated = compare_duplication(
        sections(expected, "freeze")[module], sections(actual, "freeze")[module]
    )
    assert 99.0 < deduplicated < 99.02


def verify_exact_overrepresentation_boundary(binary, fastqc, root):
    sample = root / "boundary.fastq"
    with sample.open("w", encoding="ascii") as stream:
        for n in range(1_000):
            write_record(stream, "".join("ACGT"[(n >> (2 * i)) & 3] for i in range(5)))
    expected = reference_report(fastqc, sample, root / "boundary-reference")
    output = root / "boundary-candidate"
    run(str(binary), str(sample), "--fastqc-compatible", "--quiet", "-t", "1", "-o", str(output))
    module = "Overrepresented sequences"
    reference = sections(expected, "boundary")[module]
    actual = sections(output / "boundary_fastqc.zip", "boundary")[module]
    compare_overrepresentation(reference, actual)
    assert actual == ("pass", [["#Sequence", "Count", "Percentage", "Possible Source"]])


def verify_strict_import(root, expected, actual, deduplicated):
    for name, archive in [("reference", expected), ("candidate", actual)]:
        imported = multiqc(root / f"multiqc-strict-{name}", [archive])
        assert set(imported) == {"strict"}
        row = imported["strict"]
        assert int(float(row["Total Sequences"])) == 150
        assert math.isclose(
            float(row["total_deduplicated_percentage"]), deduplicated, rel_tol=0, abs_tol=0.0001
        )
        assert row["sequence_duplication_levels"] == "fail"
        assert row["overrepresented_sequences"] == "fail"


def verify_pair_import(binary, root):
    paired = root / "paired"
    reads = root / "interleaved.fq"
    reads.write_bytes(b"@pair/1\nACGT\n+\n5555\n@pair/2\nGGGGGG\n+\n555555\n")
    run(str(binary), "--interleaved", str(reads), "--sample-name", "mates",
        "-o", str(paired), "--quiet")
    archives = sorted(paired.glob("*.zip"))
    assert len(archives) == 2
    imported = multiqc(root / "multiqc-paired", archives)
    assert {name: float(row["%GC"]) for name, row in imported.items()} == {
        "mates_R1": 50.0, "mates_R2": 100.0
    }, imported


def verify_named_files(binary, root):
    output = root / "named"
    limits = root / "limits.txt"
    limits.write_text("basic_statistics ignore 1\n")
    for idx in (1, 2):
        sample = root / f"lane{idx}" / "reads.fastq"
        sample.parent.mkdir()
        sample.write_bytes(b"@read\nACGT\n+\n5555\n" * idx)
        run(str(binary), str(sample), "--sample-name", f"patient{idx}", "-o",
            str(output), "--json", "--quiet", "--limits", str(limits))
        data = json.loads((output / f"patient{idx}_fastqc/kira_qc.json").read_text())
        assert data["filename"] == "reads.fastq"
        assert "basic_statistics" not in data
    rows = multiqc(root / "multiqc-named", sorted(output.glob("*.zip")))
    assert {k: int(float(v["Total Sequences"])) for k, v in rows.items()} == {
        "patient1": 1, "patient2": 2
    }


def verify(binary, fastqc, root):
    sample = root / "oracle.fastq"
    sequence = b"GCNN" + b"ACGT" * 24
    quality = b"I" * 9 + b"5H" + b"I" * 89
    records = [
        f"@MK:1:FLOW:1:1001:{i}:1\n".encode() + sequence + b"\n+\n" + quality + b"\n"
        for i in range(120)
    ]
    records.append(b"@MK:1:FLOW:1:1001:120:1\n" + sequence + b"A\n+\n" + quality + b"!\n")
    sample.write_bytes(b"".join(records))
    reference = root / "reference"
    reference_report(fastqc, sample, reference)
    candidate = root / "candidate"
    options = ["--dup-window", "10", "--noextract", "--json", "--quiet",
               "-t", "2", "--outdir", str(candidate)]
    run(str(binary), str(sample), *options)
    for name in ["stdin_a", "stdin_b"]:
        with sample.open("rb") as stream:
            run(str(binary), "-", "--sample-name", name, *options, stdin=stream)

    reference_zip = reference / "oracle_fastqc.zip"
    candidate_zip = candidate / "oracle_fastqc.zip"
    lhs = sections(reference_zip, "oracle")
    rhs = sections(candidate_zip, "oracle")
    reference_basic = dict(lhs["Basic Statistics"][1][1:])
    candidate_basic = dict(rhs["Basic Statistics"][1][1:])
    for key in ["Filename", "Total Sequences", "Sequence length", "%GC"]:
        assert reference_basic[key] == candidate_basic[key], (key, reference_basic, candidate_basic)

    reference_status, reference_rows = lhs["Per base sequence quality"]
    candidate_status, candidate_rows = rhs["Per base sequence quality"]
    assert reference_status == candidate_status
    assert len(reference_rows) == len(candidate_rows)
    for expected, actual in zip(reference_rows[1:], candidate_rows[1:], strict=True):
        assert expected[0] == actual[0], (expected, actual)
        for a, b in zip(map(float, expected[1:]), map(float, actual[1:]), strict=True):
            assert (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, abs_tol=0.005), (a, b)

    archives = sorted(candidate.glob("*_fastqc.zip"))
    assert len(archives) == 3
    imported = multiqc(root / "multiqc-kira", archives)
    assert set(imported) == {"oracle", "stdin_a", "stdin_b"}, imported.keys()
    for row in imported.values():
        assert float(row["Total Sequences"]) == len(records), row
        assert float(row["%GC"]) == float(reference_basic["%GC"]), row
        assert float(row["total_deduplicated_percentage"]) == 10.0, row
    assert set(multiqc(root / "multiqc-fastqc", [reference_zip])) == {"oracle"}
    with ZipFile(candidate_zip) as archive:
        report = json.loads(archive.read("oracle_fastqc/kira_qc.json"))
        assert report["duplication"]["reads_analysed"] == 10
        assert report["duplication"]["whole_file"] is False
        assert (candidate / "oracle_fastqc.html").read_bytes() == archive.read(
            "oracle_fastqc/fastqc_report.html"
        )
    print("FastQC numeric checks and MultiQC import passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("fastqc_directory", type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve()
    fastqc = args.fastqc_directory.resolve()
    with TemporaryDirectory() as temp:
        root = Path(temp)
        verify_gc(binary, fastqc, root)
        verify_tiles(binary, fastqc, root)
        expected, actual, deduplicated = verify_strict_profile(binary, fastqc, root)
        verify_freeze(binary, fastqc, root)
        verify_exact_overrepresentation_boundary(binary, fastqc, root)
        verify_strict_import(root, expected, actual, deduplicated)
        verify_named_files(binary, root)
        verify_pair_import(binary, root)
        verify_imported_metric_statuses(root)
        verify_directory_import(binary, root)
        verify(binary, fastqc, root)
