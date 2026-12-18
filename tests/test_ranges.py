"""Offline directional range checks using artificial contrasts and sequence counts."""

import argparse
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
with mock.patch.object(sys, "path", [str(ROOT / "armcheck"), *sys.path]):
    import mirarmaudit as m
    import ranges


class DirectionalRanges(unittest.TestCase):
    def test_preserve_both_endpoints_with_rank_and_driver(self):
        base = {"p": (-0.45, 0.44)}
        rows, detail = ranges.intervals(
            base,
            [
                ("p", "3p", "AT", 1, 0.01),
                ("p", "3p", "AC", 2, 0.22),
                ("p", "3p", "AG", 3, 0.72),
                ("p", "3p", "AA", 4, 0.72),
            ],
        )
        r = rows[0]
        self.assertEqual(
            (r["low"], r["high"], r["top2_low"], r["top2_high"]),
            (0.01, 0.72, 0.01, 0.44),
        )
        self.assertEqual(r["peak_missed"], 0)
        self.assertEqual(
            (r["upper_missed"], r["lower_missed"], r["upward_01_missed"]), (1, 0, 1)
        )
        self.assertEqual(r["top2_high_driver"], "intact")
        self.assertEqual(set(r["high_driver"].split("|")), {"3p:3:AG", "3p:4:AA"})
        self.assertEqual(sum(z["full_high"] for z in detail), 2)

    def test_lost_support_does_not_promote_a_lower_rank(self):
        base = {"a": (1.0, 1.0), "b": (0.0, -1.0)}
        rows, detail = ranges.intervals(
            base,
            [
                ("a", "5p", "TC", 1, None),
                ("a", "5p", "AC", 2, 0.7),
                ("a", "5p", "AA", 3, -0.3),
            ],
        )
        self.assertEqual(
            [
                rows[0][k]
                for k in ("changed_trials", "top2_changed_trials", "excluded_trials")
            ],
            [1, 0, 1],
        )
        self.assertEqual(len(detail), 2)
        self.assertEqual((rows[1]["low"], rows[1]["high"]), (-1.0, -1.0))
        self.assertEqual(rows[1]["eligible_trials"], 0)

    def test_no_shortcuts_for_ties_or_missing_trials(self):
        base = {"a": (1.0, -0.2)}
        rows, _ = ranges.intervals(base, [("a", "5p", "CG", 1, 0.0)])
        self.assertEqual(rows[0]["changed_trials"], 1)
        for data in [
            [("a", "5p", "AT", 2, 1.0)],
            [("a", "5p", "CG", 1, float("nan"))],
            [("a", "5p", "GA", 1, 0.5), ("a", "5p", "GA", 2, 0.1)],
        ]:
            with self.assertRaises(ValueError):
                ranges.intervals(base, data)

    def test_changed_group_status_without_any_library_change(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            panel = root / "panel.tsv"
            m.emit(
                panel,
                "pair arm rule sequence",
                [
                    ("p", "5p", "exact", "AAC"),
                    ("p", "3p", "exact", "CCT"),
                    ("p", "5p", "pool", "AAC"),
                    ("p", "5p", "pool", "AACT"),
                    ("p", "3p", "pool", "CCT"),
                ],
            )
            samples = []
            for name in ("A1", "A2", "B1", "B2"):
                first = name.startswith("A")
                m.emit(
                    root / (name + ".tsv"),
                    "sequence count",
                    [
                        ("AAC", 40 if first else 30),
                        ("CCT", 20),
                        ("AACT", 0 if first else 30),
                    ],
                )
                samples.append((name, name[0], name + ".tsv"))
            manifest = root / "samples.tsv"
            m.emit(manifest, "sample group path", samples)
            audit = root / "audit"
            m.run(
                argparse.Namespace(
                    panel=panel,
                    manifest=manifest,
                    out=audit,
                    minimum=10,
                    shared="allow",
                    format="tsv",
                    contrast=["A", "B"],
                    variants=["exact", "pool"],
                )
            )
            (trial,) = ranges._read(audit / "variants.tsv")
            self.assertEqual((trial["resolved"], trial["new"]), ("0", "0"))
            info = ranges.from_audit(audit, root / "out")
            self.assertEqual(info["changed_trials"], 1)
            (r,) = ranges._read(root / "out" / "ranges.tsv")
            self.assertAlmostEqual(float(r["low"]), -0.58496250072)
            self.assertAlmostEqual(float(r["high"]), 0.41503749928)
            self.assertEqual(r["high_driver"], "5p:1:AACT")
            with self.assertRaises(ValueError):
                ranges.from_audit(audit, root / "out")
            (audit / "variants.tsv").write_text("pair\n", encoding="utf8")
            with self.assertRaises(ValueError):
                ranges.from_audit(audit, root / "incomplete")


if __name__ == "__main__":
    unittest.main()
