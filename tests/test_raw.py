"""Offline integration tests for the FASTQ command. No external references needed."""
import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COMMAND = [sys.executable, "-B", str(ROOT / "armcheck/mirarmaudit.py"), "run"]
DEMO = [sys.executable, "-B", str(ROOT / "examples/raw_demo.py")]


class RawRun(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.d = Path(scratch.name)

    def cli(self, *args, success=True):
        out = subprocess.run(
            COMMAND + ["--input", self.d, "--samples", self.d / "samples.tsv",
                       "--panel", self.d / "panel.tsv", "--out", self.d / "res", *args],
            text=True, capture_output=True)
        if success:
            self.assertEqual(out.returncode, 0, out.stderr)
            return json.loads(out.stdout)
        self.assertNotEqual(out.returncode, 0)
        self.assertNotIn("Traceback", out.stderr)
        self.assertFalse((self.d / "res/run.json").exists())
        return out.stderr

    def stub(self, text):
        (self.d / "samples.tsv").write_text("sample\tgroup\nx\tone\n", encoding="ascii")
        (self.d / "x.fastq").write_text(text, encoding="ascii")
        (self.d / "panel.tsv").write_text("pair\tarm\trule\tsequence\n" + "".join(
            f"test\t{arm}\t{rule}\t{s}\n"
            for rule in ("archive", "pool") for arm, s in [("5p", "A"*18), ("3p", "C"*18)]
        ), encoding="ascii")

    @staticmethod
    def record(sequence="A"*18, adapter="TGGAATTCTCGG"):
        s = sequence + adapter
        return f"@r\n{s}\n+\n{'I'*len(s)}\n"

    def test_raw_automated_pairing_and_quality(self):
        run = subprocess.run(DEMO + [self.d], text=True, capture_output=True)
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn("PASS", run.stdout)
        self.assertTrue((self.d / "analysis/report.html").is_file())
        with (self.d / "analysis/audit/within.tsv").open(encoding="utf8") as f:
            rows = [r for r in csv.DictReader(f, delimiter="\t") if r["pair"] == "contrast"]
        self.assertEqual([r["dominance"] for r in rows], ["same"] * 4)

    def test_explicit_adapter_and_name_inference(self):
        self.stub(self.record(adapter="GTTACGTA") + self.record("C"*18, "GTTACGTA"))
        out = self.cli("--adapter", "GTTACGTA", "--minimum", "1")
        self.assertEqual(out["common_pairs"], 1)
        self.assertEqual(out["rules"], ["archive", "pool"])
        self.assertEqual(out["reads"], 2)
        self.assertFalse((self.d / "res/ranges").exists())

    def test_absent_coverage_is_not_zero_affected(self):
        self.stub(self.record()*15)
        out = self.cli()
        self.assertEqual(out["common_pairs"], 0)
        self.assertIsNone(out["full"]["affected"])

    def test_adapter_ambiguous_stops(self):
        self.stub(self.record()*14 + self.record(adapter="AGATCGGAAGAG")*14)
        self.assertIn("mixed adapter", self.cli(success=False))

    def test_trimmed_or_missing_adapter_stops(self):
        self.stub(self.record(adapter="")*50)
        self.assertIn("insufficient", self.cli(success=False))

    def test_truncated_fastq_stops(self):
        self.stub(self.record()*10 + "@r\nAAAA\n+\nI\n")
        self.assertIn("malformed FASTQ record 11", self.cli(success=False))

    def test_unbalanced_pairs_stop(self):
        self.stub(self.record()*10)
        (self.d / "samples.tsv").write_text("sample\tgroup\tdonor\nx\tone\td1\ny\ttwo\td2\n",
                                           encoding="ascii")
        (self.d / "y.fastq").write_text(self.record()*10, encoding="ascii")
        self.assertIn("one sample in each", self.cli("--paired", success=False))

    def test_single_pair_rejects_missing_donor_identifiers(self):
        self.stub(self.record()*10)
        (self.d / "y.fastq").write_text(self.record()*10, encoding="ascii")
        for donor in ("NA", "n/a", "NULL", "none", "NaN", "Missing", "unknown"):
            with self.subTest(donor=donor):
                (self.d / "samples.tsv").write_text(
                    f"sample\tgroup\tdonor\nx\tone\t{donor}\ny\ttwo\t{donor}\n", encoding="ascii")
                self.assertIn("Missing donor identifier", self.cli("--paired", success=False))

    def test_single_verified_pair(self):
        reads = (self.record() + self.record("C"*18))*12
        self.stub(reads)
        (self.d / "y.fastq").write_text(reads, encoding="ascii")
        (self.d / "samples.tsv").write_text(
            "sample\tgroup\tdonor\nx\tone\td1\ny\ttwo\td1\n", encoding="ascii")
        self.assertTrue(self.cli("--paired")["paired"])

    def test_repeated_source_stops(self):
        self.stub(self.record()*10)
        (self.d / "samples.tsv").write_text("sample\tgroup\tpath\nx\tone\tx.fastq\ny\ttwo\tx.fastq\n",
                                           encoding="ascii")
        self.assertIn("Repeated sample or input", self.cli(success=False))

    def test_panel_nesting_and_custom_rule_names(self):
        self.stub(self.record()*10)
        panel = self.d / "panel.tsv"
        panel.write_text(panel.read_text(encoding="ascii").replace("pool\tAAA", "pool\tTTT"),
                         encoding="ascii")
        self.assertIn("nested", self.cli("--rules", "archive", "pool", success=False))

    def test_pinned_hash_failure_offline(self):
        self.stub(self.record()*10)
        (self.d / "mature.fa").write_bytes(b">invalid\nACGT\n")
        run = subprocess.run(COMMAND + ["--input", self.d, "--samples", self.d / "samples.tsv",
                                        "--refs", self.d, "--out", self.d / "res"],
                             text=True, capture_output=True)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("SHA-256 mismatch", run.stderr)


if __name__ == "__main__":
    unittest.main()
