#!/usr/bin/env python3
"""Measure kira-qc on equivalent FASTQ inputs and check report invariance."""

import argparse
import gzip
import hashlib
import json
import os
import platform
import random
import re
import shutil
import struct
import subprocess
import sys
import time
import zlib
from pathlib import Path
from tempfile import TemporaryDirectory

FORMATS = ("plain", "gzip", "bgzf")
DEFAULT_THREADS = (1, 2, 4, 8, 16)


def positive(value):
    parsed = int(value)
    if parsed < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return parsed


def synthetic(path, reads, length, seed):
    rng = random.Random(seed)
    lookup = bytes(b"ACGT"[i % 4] for i in range(256))
    quality = b"5" * length
    with path.open("wb") as out:
        for read in range(reads):
            tile = 1101 + read % 8
            sequence = rng.randbytes(length).translate(lookup)
            out.write(f"@BENCH:1:FLOW:1:{tile}:{read}:1\n".encode("ascii"))
            out.write(sequence + b"\n+\n" + quality + b"\n")


def bgzf_block(data):
    # One BGZF member with the BC extra field and standard gzip footer.
    compressor = zlib.compressobj(wbits=-15)
    deflated = compressor.compress(data) + compressor.flush()
    header = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
    block_size = len(header) + 2 + len(deflated) + 8
    return (
        header
        + struct.pack("<H", block_size - 1)
        + deflated
        + struct.pack("<II", zlib.crc32(data), len(data))
    )


def prepare_inputs(args, root, length):
    plain = args.input.resolve() if args.input else root / "reads.fastq"
    if not args.input:
        synthetic(plain, args.reads, length, args.seed)

    paths = {"plain": plain}
    if "gzip" in args.formats:
        compressed = args.gzip_input.resolve() if args.gzip_input else root / "reads.fastq.gz"
        if not args.gzip_input:
            with plain.open("rb") as source, compressed.open("wb") as out:
                with gzip.GzipFile(fileobj=out, mode="wb", filename="", mtime=0) as archive:
                    shutil.copyfileobj(source, archive)
        paths["gzip"] = compressed

    if "bgzf" in args.formats:
        compressed = args.bgzf_input.resolve() if args.bgzf_input else root / "reads.fastq.bgz"
        if not args.bgzf_input:
            with plain.open("rb") as source, compressed.open("wb") as out:
                while block := source.read(60 * 1024):
                    out.write(bgzf_block(block))
                out.write(bgzf_block(b""))
        paths["bgzf"] = compressed
    return paths


def digest(path, opener):
    sha256 = hashlib.sha256()
    with opener(path, "rb") as stream:
        while block := stream.read(1024 * 1024):
            sha256.update(block)
    return sha256.hexdigest()


def time_command():
    path = Path("/usr/bin/time")
    if path.exists() and sys.platform == "darwin":
        return [str(path), "-l"], re.compile(r"^\s*(\d+)\s+maximum resident set size", re.MULTILINE), 1
    if path.exists() and sys.platform.startswith("linux"):
        return [str(path), "-v"], re.compile(r"Maximum resident set size \(kbytes\):\s*(\d+)"), 1024
    raise RuntimeError("peak RSS measurement requires macOS BSD time or Linux GNU time")


def parse_engine_stats(stderr):
    output = {}
    for line in stderr.splitlines():
        if not line.startswith("KIRA_STATS "):
            continue
        fields = dict(re.findall(r"(\S+)=([^\s]+)", line))
        if "stage" in fields:
            output[f"stage.{fields['stage']}"] = fields["time"]
        else:
            output.update((key, value) for key, value in fields.items() if key != "input")
    return output


def measure(binary, source, format_name, workers, iteration, root, args, timer):
    time_prefix, rss_pattern, multiplier = timer
    output = root / f"{format_name}-{workers}-{iteration}"
    command = [
        *time_prefix, str(binary), str(source), "--sample-name", "benchmark",
        "--json", "--quiet", "--threads", str(workers), "--mode", args.mode,
        "--outdir", str(output),
    ]
    if args.no_zip:
        command.append("--no-zip")
    if args.kmers:
        command.append("--kmers")
    if args.dup_window is not None:
        command.extend(["--dup-window", str(args.dup_window)])
    environment = dict(os.environ, KIRA_STATS="1", SOURCE_DATE_EPOCH="0", LC_ALL="C")
    started = time.perf_counter()
    result = subprocess.run(command, capture_output=True, text=True, env=environment, check=False)
    elapsed = time.perf_counter() - started
    if result.returncode != 0:
        raise RuntimeError(
            f"kira-qc failed for {format_name} with {workers} workers\n{result.stderr}"
        )
    rss = rss_pattern.search(result.stderr)
    if not rss:
        raise RuntimeError(f"peak RSS missing from time output\n{result.stderr}")
    stats = parse_engine_stats(result.stderr)
    if not {"producer.parse", "worker.process", "reducer.merge_cost", "stage.finalize"} <= stats.keys():
        raise RuntimeError(f"kira-qc did not provide the required KIRA_STATS timings\n{result.stderr}")
    report_file = output / "benchmark_fastqc" / "kira_qc.json"
    report = json.loads(report_file.read_text(encoding="utf-8"))
    report.pop("filename")
    basic = report["basic_statistics"]
    reads = int(basic["total_sequences"])
    bases = int(basic["total_bases"])
    archive = output / "benchmark_fastqc.zip"
    archive_hash = digest(archive, Path.open) if archive.exists() else None
    row = {
        "format": format_name,
        "threads": workers,
        "iteration": iteration,
        "elapsed_seconds": elapsed,
        "peak_rss_bytes": int(rss[1]) * multiplier,
        "reads": reads,
        "bases": bases,
        "million_reads_per_second": reads / elapsed / 1e6,
        "million_bases_per_second": bases / elapsed / 1e6,
        "engine_stats": stats,
    }
    shutil.rmtree(output)
    return row, report, archive_hash


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--input", type=Path, help="Use an existing uncompressed FASTQ")
    parser.add_argument("--gzip-input", type=Path, help="Use an existing gzip copy of the FASTQ")
    parser.add_argument("--bgzf-input", type=Path, help="Use an existing BGZF copy of the FASTQ")
    parser.add_argument("--formats", choices=FORMATS, nargs="+", default=FORMATS)
    parser.add_argument("--threads", type=positive, nargs="+", default=DEFAULT_THREADS)
    parser.add_argument("--reads", type=positive, default=250_000, help="Synthetic reads")
    parser.add_argument("--length", type=positive, help="Synthetic read length")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--mode", choices=("short", "long"), default="short")
    parser.add_argument("--repeat", type=positive, default=1)
    parser.add_argument("--dup-window", type=int)
    parser.add_argument("--kmers", action="store_true")
    parser.add_argument("--no-zip", action="store_true")
    parser.add_argument("--output", type=Path, help="Write the JSON result to this path")
    args = parser.parse_args()
    binary = args.binary.resolve()
    timer = time_command()
    length = args.length or (150 if args.mode == "short" else 4_000)
    results = []
    expected_report = None
    archive_hashes = {}
    with TemporaryDirectory(prefix="kira-qc-benchmark-") as directory:
        root = Path(directory)
        paths = prepare_inputs(args, root, length)
        source_hash = digest(paths["plain"], Path.open)
        for label in dict.fromkeys(args.formats):
            path = paths[label]
            if label != "plain" and digest(path, gzip.open) != source_hash:
                raise RuntimeError(f"{label} input does not decode to the reference FASTQ")
            for workers in dict.fromkeys(args.threads):
                for iteration in range(1, args.repeat + 1):
                    row, report, archive_hash = measure(
                        binary, path, label, workers, iteration, root, args, timer,
                    )
                    if expected_report is None:
                        expected_report = report
                    if report != expected_report:
                        raise RuntimeError(f"JSON metrics differ for {label} and {workers} workers")
                    prior_archive = archive_hashes.setdefault(label, archive_hash)
                    if prior_archive != archive_hash:
                        raise RuntimeError(f"ZIP bytes differ for {label} and {workers} workers")
                    if not args.input and (row["reads"], row["bases"]) != (args.reads, args.reads * length):
                        raise RuntimeError(f"synthetic read and base counts are incorrect in {label}")
                    results.append(row)
        version = subprocess.check_output([str(binary), "--version"], text=True).strip()
        payload = {
            "tool": version,
            "binary_sha256": digest(binary, Path.open),
            "platform": platform.platform(),
            "processor": platform.machine(),
            "logical_cpus": os.cpu_count(),
            "mode": args.mode,
            "duplicate_window": args.dup_window,
            "kmers": args.kmers,
            "zip": not args.no_zip,
            "source_sha256": source_hash,
            "synthetic": None if args.input else {
                "reads": args.reads, "bases_per_read": length, "seed": args.seed,
            },
            "results": results,
        }
    report = json.dumps(payload, indent=2) + "\n"
    if args.output:
        args.output.write_text(report, encoding="utf-8")
    else:
        sys.stdout.write(report)


if __name__ == "__main__":
    main()
