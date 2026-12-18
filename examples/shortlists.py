"""Offline example of endpoint recovery and the nearest observed contrast."""

import argparse
import csv
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CORE = ROOT / "armcheck"
FIVE = "ACGACGACGACGACGACG"
THREE = "CAGCAGCAGCAGCAGCAG"


def write(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def build(folder):
    """Four invented libraries. Depth varies within group."""
    folder.mkdir(parents=True, exist_ok=True)
    panel = [
        (rule, "toy", arm, seq)
        for rule in ("exact", "pool")
        for arm, seq in [("5p", FIVE), ("3p", THREE)]
    ]
    panel.extend(("pool", "toy", "5p", FIVE + "T" * i) for i in range(1, 4))
    write(folder / "panel.tsv", "rule pair arm sequence", panel)
    samples = []
    for name, scale in [("A1", 1), ("A2", 2), ("B1", 1), ("B2", 3)]:
        counts = (18, 40, 26, 16, 96) if name[0] == "A" else (25, 50, 25, 0, 97)
        rows = [(FIVE + "T" * i, c * scale) for i, c in enumerate(counts[:4])]
        rows.append((THREE, counts[4] * scale))
        write(folder / (name + ".tsv"), "sequence count", rows)
        samples.append((name, name[0], name + ".tsv"))
    write(folder / "manifest.tsv", "sample group path", samples)


def verify(path):
    with path.open(encoding="utf-8", newline="") as f:
        (row,) = csv.DictReader(f, delimiter="\t")
    y = math.log2(97 / 96)
    low = y + math.log2(84 / 100)
    near = y + math.log2(74 / 75)
    high = y + math.log2(60 / 50)
    expected = dict(
        pooled=y,
        low=low,
        high=high,
        closest=near,
        fraction_E=0,
        top2_E=near - low,
        fraction_closest=y,
        fraction_closest_abs_missed=1,
        top2_closest_abs_missed=0,
        changed_trials=2,
        fraction_changed_trials=1,
        top2_changed_trials=1,
    )
    for key, value in expected.items():
        if not math.isclose(float(row[key]), value, abs_tol=1e-12, rel_tol=0):
            raise ValueError(f"{key} expected {value}, found {row[key]}")
    print(f"Full range [{low:+.6f}, {high:+.6f}]. Closest {near:+.6f}.")
    print(f"Top 2 endpoint error {near - low:.6f}. Fraction error 0.")
    print(
        f"Fraction shortlist closest {y:+.6f} (intact). Each list found 1 of 2 events."
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--inputs-only", action="store_true")
    args = p.parse_args()
    out = args.out
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        p.error("Use a new or empty output folder")
    build(out)
    if args.inputs_only:
        return
    subprocess.run(
        [
            sys.executable,
            "-B",
            CORE / "mirarmaudit.py",
            "--panel",
            out / "panel.tsv",
            "--manifest",
            out / "manifest.tsv",
            "--variants",
            "exact",
            "pool",
            "--contrast",
            "A",
            "B",
            "--out",
            out / "audit",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    subprocess.run(
        [
            sys.executable,
            "-B",
            CORE / "ranges.py",
            "--audit",
            out / "audit",
            "--out",
            out / "ranges",
        ],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    verify(out / "ranges" / "ranges.tsv")


if __name__ == "__main__":
    main()
