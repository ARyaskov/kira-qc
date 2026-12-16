"""Unit tests for the opt-in interoperability harness."""

import importlib.util
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "interop.py"
SPEC = importlib.util.spec_from_file_location("kira_qc_interop", SCRIPT)
interop = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(interop)


class InteropTests(unittest.TestCase):
    def test_seqkit_stats_parser_requires_one_record(self):
        header = "file\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\tN50\n"
        row = "fixture.fastq\t6\t3246\t96\t541.0\t1000\t650\n"
        parsed = interop.parse_seqkit(header + row)
        self.assertEqual(parsed["N50"], 650)
        self.assertEqual(parsed["num_seqs"], 6)
        for incomplete in (header, header + row + row):
            with self.assertRaisesRegex(ValueError, "SeqKit rows"):
                interop.parse_seqkit(incomplete)

    def test_nanostat_stats_parser_parses_padded_values(self):
        text = (
            "General summary:\n"
            "Mean read length:     541.0\n"
            "Number of reads:          6\n"
            "Read length N50:        650\n"
            "Total bases:          3,246\n"
        )
        self.assertEqual(interop.parse_nanostat(text)["Total bases"], 3246)
        self.assertEqual(interop.parse_nanostat(text)["Mean read length"], 541.0)

    def test_sam_fixture_and_fastq_use_identical_reads(self):
        with TemporaryDirectory() as directory:
            fastq, sam = interop.write_fixture(Path(directory))
            lines = fastq.read_text().splitlines()
            fastq_reads = list(zip(lines[::4], lines[1::4], lines[3::4], strict=True))
            sam_reads = []
            for line in sam.read_text().splitlines()[1:]:
                name, flag, *_fields, sequence, qualities = line.split("\t")
                self.assertEqual(flag, "4")
                sam_reads.append((f"@{name}", sequence, qualities))
            self.assertEqual(fastq_reads, sam_reads)
            self.assertEqual([len(sequence) for _, sequence, _ in sam_reads], [96, 480, 500, 520, 650, 1000])

    def test_cli_rejects_missing_tools(self):
        result = subprocess.run(
            [sys.executable, "-B", str(SCRIPT), "unused", "all"],
            env={"PATH": ""},
            text=True,
            capture_output=True,
            check=False,
        )
        self.assertEqual(result.returncode, 2)
        for tool in ("seqkit", "NanoStat", "fastp", "samtools"):
            self.assertIn(tool, result.stderr)
        self.assertNotIn("PASS", result.stdout)


if __name__ == "__main__":
    unittest.main()
