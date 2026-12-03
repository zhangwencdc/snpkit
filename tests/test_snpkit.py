"""Offline unit tests for snpkit (no external binaries required)."""
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
sys.path.insert(0, str(SRC))

from snpkit.core import _split_line, base_qualities, decode_bases  # noqa: E402
from snpkit.snp_status import annotate, parse_snp_table  # noqa: E402
from snpkit.utils import base_name, detect_ftype, parse_region  # noqa: E402


class TestCli(unittest.TestCase):
    def _run(self, *args):
        env = os.environ.copy()
        env["PYTHONPATH"] = str(SRC) + os.pathsep + env.get("PYTHONPATH", "")
        return subprocess.run([sys.executable, "-m", "snpkit.cli", *args],
                              capture_output=True, text=True, env=env)

    def test_version(self):
        p = self._run("--version")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertIn("snpkit 0.1.0", p.stdout)

    def test_help(self):
        for cmd in ([], ["shared-snp", "--help"], ["depth", "--help"],
                    ["snp-status", "--help"], ["extract", "--help"]):
            p = self._run(*(cmd + ["--help"] if cmd else ["--help"]))
            self.assertEqual(p.returncode, 0, (cmd, p.stderr))

    def test_extract_requires_position(self):
        p = self._run("extract", "-r", "ref.fa", "-i", "a.bam", "-o", "out")
        self.assertNotEqual(p.returncode, 0)


class TestUtils(unittest.TestCase):
    def test_detect_ftype(self):
        self.assertEqual(detect_ftype("a.fa"), "genome")
        self.assertEqual(detect_ftype("a.fna.gz"), "genome")
        self.assertEqual(detect_ftype("a.fastq.gz"), "reads")
        self.assertEqual(detect_ftype("a.bam"), "bam")
        self.assertEqual(detect_ftype("a.txt"), "unknown")

    def test_parse_region(self):
        self.assertEqual(parse_region("chr1:10"), ("chr1", 10, None))
        self.assertEqual(parse_region("chr1:10-20"), ("chr1", 10, 20))
        with self.assertRaises(ValueError):
            parse_region("chr1")

    def test_base_name(self):
        self.assertEqual(base_name("/data/sample.fastq.gz"), "sample")
        self.assertEqual(base_name("isolate.bam"), "isolate")


class TestCore(unittest.TestCase):
    def test_decode_bases(self):
        c = decode_bases(".,AacC+2AG*$*N")
        self.assertEqual(c["REF"], 2)
        self.assertEqual(c["A"], 2)
        self.assertEqual(c["C"], 2)
        self.assertEqual(c["DEL"], 2)
        self.assertEqual(c["N"], 1)

    def test_base_qualities(self):
        vals = list(base_qualities(".,A", "III"))
        self.assertEqual([v[0] for v in vals], [".", ",", "A"])
        self.assertEqual([v[1] for v in vals], [40, 40, 40])

    def test_split_line(self):
        got = _split_line("chr1\t10\tA\t5\t.,A,a\tIIIII", False)
        self.assertEqual(got[0:3], ("chr1", 10, "A"))
        self.assertEqual(got[3], 5)
        self.assertEqual(got[4], ".,A,a")
        self.assertEqual(got[5], "IIIII")


class TestSnpTable(unittest.TestCase):
    def test_header_with_alt_and_extra(self):
        with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
            fh.write("CHROM\tPOS\tREF\tALT\tNOTE\nchr1\t10\tA\tG\tfoo\n")
            path = fh.name
        try:
            rows, header = parse_snp_table(path)
            self.assertEqual(header, ["CHROM", "POS", "REF", "ALT", "NOTE"])
            self.assertEqual(rows[0]["alt"], "G")
            self.assertEqual(rows[0]["extra"], ["foo"])
        finally:
            os.unlink(path)

    def test_headerless_whitespace(self):
        with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as fh:
            fh.write("chr1 10 A G\nchr2 20 C T\n")
            path = fh.name
        try:
            rows, header = parse_snp_table(path)
            self.assertEqual(header, ["CHROM", "POS", "REF", "ALT"])
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[1]["pos"], 20)
        finally:
            os.unlink(path)

    def test_annotate(self):
        self.assertEqual(annotate({"REF": 2, "G": 3}, 5, "A", "reads"), "A2:G3")
        self.assertEqual(annotate({"G": 3}, 3, "A", "genome"), "G")
        self.assertEqual(annotate({}, 0, "A", "reads"), ".")


if __name__ == "__main__":
    unittest.main()
