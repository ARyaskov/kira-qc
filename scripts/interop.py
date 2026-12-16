"""Run small, independent compatibility checks with installed bioinformatics tools."""

import argparse
import csv
from io import StringIO
import json
import math
from pathlib import Path
import random
import shutil
import subprocess
from tempfile import TemporaryDirectory


INPUT_LENGTHS = (96, 480, 500, 520, 650, 1000)
FIXTURE_SEED = 2026
EXECUTABLES = {
    "seqkit": "seqkit",
    "nanostat": "NanoStat",
    "fastp": "fastp",
    "samtools": "samtools",
}


def read_json(path):
    with path.open(encoding="utf-8") as stream:
        return json.load(stream)


def read_kira_report(binary, source, directory, name, stdin=None):
    subprocess.run(
        [
            binary, str(source), "--sample-name", name, "--outdir", str(directory),
            "--mode", "long", "--threads", "2", "--phred-offset", "33", "--no-zip", "--json",
        ],
        stdin=stdin,
        check=True,
    )
    return read_json(directory / f"{name}_fastqc" / "kira_qc.json")


def reported_totals(report):
    basic = report["basic_statistics"]
    return basic["total_sequences"], basic["total_bases"]


def check_value(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label}: expected {expected!r}, got {actual!r}")


def check_mean(label, actual, expected):
    if not math.isclose(actual, expected, rel_tol=0.0, abs_tol=0.051):
        raise ValueError(f"{label}: expected {expected!r}, got {actual!r}")


def parse_seqkit(text):
    rows = list(csv.DictReader(StringIO(text), delimiter="\t"))
    check_value("SeqKit rows", len(rows), 1)
    row = rows[0]
    integers = ("num_seqs", "sum_len", "min_len", "max_len", "N50")
    return {key: int(row[key]) for key in integers} | {"avg_len": float(row["avg_len"])}


def parse_nanostat(text):
    rows = dict(line.strip().split(": ", 1) for line in text.splitlines() if ": " in line)
    integers = ("Number of reads", "Total bases", "Read length N50")
    return {key: int(rows[key].replace(",", "")) for key in integers} | {
        "Mean read length": float(rows["Mean read length"].replace(",", "")),
    }


def write_fixture(root):
    fastq = root / "fixture.fastq"
    sam = root / "fixture.sam"
    rng = random.Random(FIXTURE_SEED)
    with fastq.open("w", encoding="ascii") as fastq_out, sam.open("w", encoding="ascii") as sam_out:
        sam_out.write("@HD\tVN:1.6\tSO:queryname\n")
        for index, length in enumerate(INPUT_LENGTHS, start=1):
            name = f"fixture{index}"
            sequence = "".join(rng.choices("ACGT", k=length))
            quality = "I" * length
            fastq_out.write(f"@{name}\n{sequence}\n+\n{quality}\n")
            sam_out.write(f"{name}\t4\t*\t0\t0\t*\t*\t0\t0\t{sequence}\t{quality}\n")
    return fastq, sam


def check_seqkit(tool, fastq, reference):
    stats = parse_seqkit(subprocess.check_output(
        [tool, "stats", "--all", "--tabular", str(fastq)], text=True,
    ))
    summary = reference["length_summary"]
    check_value("SeqKit count and bases", (stats["num_seqs"], stats["sum_len"]), reported_totals(reference))
    for seqkit_name, report_name in (("min_len", "min"), ("max_len", "max"), ("N50", "n50")):
        check_value(f"SeqKit {seqkit_name}", stats[seqkit_name], summary[report_name])
    check_mean("SeqKit mean length", stats["avg_len"], summary["mean"])


def check_nanostat(tool, fastq, reference):
    stats = parse_nanostat(subprocess.check_output(
        [tool, "--fastq", str(fastq), "--threads", "1"], text=True,
    ))
    summary = reference["length_summary"]
    check_value(
        "NanoStat count and bases",
        (stats["Number of reads"], stats["Total bases"]),
        reported_totals(reference),
    )
    check_value("NanoStat N50", stats["Read length N50"], summary["n50"])
    check_mean("NanoStat mean length", stats["Mean read length"], summary["mean"])


def check_fastp(tool, fastq, reference, binary, root):
    filtered = root / "filtered.fastq"
    stats = root / "fastp.json"
    subprocess.run(
        [
            tool, "--in1", str(fastq), "--out1", str(filtered), "--json", str(stats),
            "--html", str(root / "fastp.html"), "--thread", "1", "--length_required", "100",
            "--disable_adapter_trimming", "--disable_quality_filtering", "--disable_trim_poly_g",
        ],
        check=True,
    )
    summary = read_json(stats)["summary"]
    after = read_kira_report(binary, filtered, root, "fastp_after")
    check_value("Filtered fixture", reported_totals(after), (5, 3150))
    for step, report in (("before_filtering", reference), ("after_filtering", after)):
        counts = summary[step]
        check_value(f"fastp {step}", (counts["total_reads"], counts["total_bases"]), reported_totals(report))


def check_samtools(tool, sam, reference, binary, root):
    command = [tool, "fastq", "-n", str(sam)]
    with subprocess.Popen(command, stdout=subprocess.PIPE) as producer:
        try:
            piped = read_kira_report(binary, "-", root, "sam_stream", stdin=producer.stdout)
        finally:
            producer.stdout.close()
        if producer.wait() != 0:
            raise subprocess.CalledProcessError(producer.returncode, command)
    for section in ("basic_statistics", "length_summary", "per_sequence_quality"):
        check_value(f"samtools streamed {section}", piped[section], reference[section])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path, help="Path to a built kira-qc executable")
    parser.add_argument(
        "checks", nargs="+", choices=tuple(EXECUTABLES) + ("all",),
        help="Compatibility checks to run. A missing executable is an error.",
    )
    args = parser.parse_args()
    selected = tuple(EXECUTABLES) if "all" in args.checks else tuple(dict.fromkeys(args.checks))
    found = {name: shutil.which(EXECUTABLES[name]) for name in selected}
    missing = [EXECUTABLES[name] for name, path in found.items() if path is None]
    if missing:
        parser.error(f"Required executables are missing from PATH: {', '.join(missing)}")
    binary = args.binary.resolve(strict=True)

    with TemporaryDirectory(prefix="kira-qc-interop-") as workspace:
        root = Path(workspace)
        fastq, sam = write_fixture(root)
        reference = read_kira_report(binary, fastq, root, "direct")
        check_value("Direct fixture count and bases", reported_totals(reference), (6, 3246))
        for name, tool in found.items():
            if name == "seqkit":
                check_seqkit(tool, fastq, reference)
            elif name == "nanostat":
                check_nanostat(tool, fastq, reference)
            elif name == "fastp":
                check_fastp(tool, fastq, reference, binary, root)
            else:
                check_samtools(tool, sam, reference, binary, root)
            print(f"PASS {name}")


if __name__ == "__main__":
    main()
