"""Deterministic count, tie, coverage and output checks for both shortlists."""

import argparse
import json
import math
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
with mock.patch.object(sys, "path", [str(ROOT / "armcheck"), *sys.path]):
    import mirarmaudit as m
    import ranges


class Shortlists(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)

    def audit(self, groups, rows):
        out = self.root / "audit"
        panel = []
        for arm, seq, original, counts in rows:
            if original:
                panel.append(("exact", "toy", arm, seq))
            panel.append(("pool", "toy", arm, seq))
        m.emit(self.root / "panel.tsv", "rule pair arm sequence", panel)
        meta = []
        for j, g in enumerate(groups):
            path = self.root / f"s{j}.tsv"
            m.emit(path, "sequence count", [(seq, c[j]) for a, seq, orig, c in rows])
            meta.append((f"s{j}", g, path.name))
        m.emit(self.root / "sheet.tsv", "sample group path", meta)
        m.run(
            argparse.Namespace(
                panel=self.root / "panel.tsv",
                manifest=self.root / "sheet.tsv",
                out=out,
                minimum=10,
                format="tsv",
                shared="allow",
                contrast=["A", "B"],
                variants=["exact", "pool"],
            )
        )
        return out

    def test_executable_offline_example(self):
        subprocess.run(
            [sys.executable, "-B", ROOT / "examples/shortlists.py", self.root],
            check=True,
            capture_output=True,
        )
        out = self.root / "ranges"
        data = json.loads((out / "summary.json").read_text("utf-8"))
        self.assertEqual(
            (
                data["top2_pairs_with_missed_endpoint"],
                data["fraction_pairs_with_missed_endpoint"],
                data["fraction_closest_abs_missed"],
            ),
            (1, 0, 1),
        )
        trials = ranges._read(out / "trials.tsv")
        self.assertEqual([r["fraction"] for r in trials], ["1", "0", "1"])
        self.assertEqual([r["top2"] for r in trials], ["1", "1", "0"])
        self.assertEqual([r["full_closest"] for r in trials], ["0", "1", "0"])
        self.assertAlmostEqual(float(trials[1]["margin"]), 0.00441498340096)

    def test_fraction_uses_group_means_not_pooled_counts(self):
        # A has two libraries with different depths, B one. Fractions 1/3,
        # 0 and 1/4 give a difference of 1/6 - 1/4 = -1/12.
        audit = self.audit(
            "ABA",
            [
                ("5p", "AA", True, [20, 30, 90]),
                ("5p", "AAA", False, [10, 10, 0]),
                ("3p", "CC", True, [20, 20, 20]),
            ],
        )
        info = json.loads((audit / "run.json").read_text("utf8"))
        scores = ranges.fraction_scores(
            audit, info, ranges._read(audit / "variants.tsv")
        )
        self.assertEqual(scores[("toy", "5p", "AAA")], Fraction(-1, 12))
        summary = ranges.from_audit(audit, self.root / "out")
        self.assertEqual(summary["fraction_trials"], 1)

    def test_exact_zero_with_negative_binary_residue(self):
        # After removing AAA, A ratios are 2/3 and 3/2; B ratios are both 1.
        audit = self.audit(
            "AABB",
            [
                ("5p", "AA", True, [20, 30, 20, 20]),
                ("5p", "AAA", False, [10, 0, 0, 0]),
                ("3p", "CC", True, [20, 20, 20, 20]),
                ("3p", "CCC", False, [10, 0, 0, 0]),
            ],
        )
        out = self.root / "ranges"
        ranges.from_audit(audit, out)
        (trial,) = (r for r in ranges._read(out / "trials.tsv") if r["arm"] == "5p")
        self.assertLess(abs(float(trial["revised"])), 1e-12)
        self.assertEqual(trial["changed_opposite"], "0")
        self.assertEqual(trial["full_closest"], "1")
        self.assertEqual(trial["fraction_closest"], "1")

    def test_sign_boundary_roundtrip_and_endpoint_tolerance(self):
        below = math.nextafter(1e-12, 0)
        self.assertEqual(m.sign(float(m.val(-below))), 0)
        self.assertEqual(m.sign(float(m.val(-1e-12))), -1)
        rows, detail = ranges.intervals(
            {"p": (1.0, 0.5)},
            [
                ("p", "5p", "A", 1, -below),
                ("p", "5p", "AA", 2, -1e-12),
                ("p", "5p", "AAA", 3, -5e-11),
            ],
        )
        self.assertEqual([r["changed_opposite"] for r in detail], [0, 1, 1])
        self.assertGreater(rows[0]["top2_E"], 0)
        self.assertEqual(rows[0]["lower_missed"], 0)

    def test_fraction_ties_resolve_by_abundance_then_sequence(self):
        # Exact scores are all zero, despite differing depths across groups.
        audit = self.audit(
            "AB",
            [
                ("5p", "AA", True, [20, 40]),
                ("5p", "AAT", False, [10, 20]),
                ("5p", "AAG", False, [10, 20]),
                ("5p", "AAC", False, [5, 10]),
                ("3p", "CC", True, [10, 20]),
            ],
        )
        out = self.root / "ranges"
        ranges.from_audit(audit, out)
        trials = ranges._read(out / "trials.tsv")
        self.assertEqual(
            {r["removed"]: r["rank"] for r in trials if r["fraction"] == "1"},
            {"AAG": "1", "AAT": "2"},
        )
        (row,) = ranges._read(out / "ranges.tsv")
        self.assertEqual(row["closest_driver"], "intact")

    def test_extrema_with_ties_and_no_promotion_after_exclusion(self):
        tags = ["TT", "AC", "GA", "GG"]
        trials = [
            ("p", "5p", t, k, z)
            for k, (t, z) in enumerate(
                zip(tags, [None, 0.25, 0.5, -0.2], strict=True), 1
            )
        ]
        scores = {("p", "5p", t): v for t, v in zip(tags, [-1, -1, 1, 1], strict=True)}
        rows, detail = ranges.intervals({"p": (1.0, 0.9)}, trials, scores)
        self.assertEqual([r["removed"] for r in detail if r["fraction"]], ["GA"])
        self.assertEqual(rows[0]["fraction_trials"], 1)
        self.assertEqual(rows[0]["fraction_low_driver"], "5p:3:GA")
        self.assertAlmostEqual(rows[0]["fraction_E"], 0.7)
        self.assertEqual(rows[0]["fraction_closest_abs_missed"], 1)

    def test_no_additions_returns_intact(self):
        audit = self.audit(
            "AB", [("5p", "AA", True, [10, 20]), ("3p", "CC", True, [50, 40])]
        )
        out = self.root / "ranges"
        ranges.from_audit(audit, out)
        (row,) = ranges._read(out / "ranges.tsv")
        self.assertEqual(row["fraction_trials"], "0")
        self.assertEqual(row["fraction_closest"], row["pooled"])
        self.assertEqual(row["top2_closest_driver"], "intact")
        self.assertEqual(row["fraction_E"], "0")

    def test_incomplete_per_library_input_rejected(self):
        audit = self.audit(
            "AB",
            [
                ("5p", "AA", True, [20, 20]),
                ("3p", "CC", True, [20, 20]),
                ("3p", "CCC", False, [10, 0]),
            ],
        )
        path = audit / "variant_libraries.tsv"
        path.write_text(
            "".join(path.read_text("utf8").splitlines(keepends=True)[:2]), "utf8"
        )
        with self.assertRaisesRegex(ValueError, "Missing library"):
            ranges.from_audit(audit, self.root / "out")

    def test_aggregate_only_has_no_invented_fraction_results(self):
        rows, detail = ranges.intervals(
            {"p": (-1.0, 0.1)}, [("p", "3p", "AA", 1, -0.1)]
        )
        self.assertIsNone(rows[0]["fraction_E"])
        self.assertIsNone(detail[0]["fraction"])
        self.assertEqual(rows[0]["closest_driver"], "intact")
        self.assertEqual(detail[0]["full_closest"], 1)


if __name__ == "__main__":
    unittest.main()
