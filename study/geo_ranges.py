"""Recover both endpoints from aggregate single-omission tables. No library data required."""

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "armcheck"))
import ranges


def unpack(data):
    fields = ("tag", "rank6", "exact", "pooled", "revised")
    if not data:
        raise ValueError("An S64 table must contain trial rows")
    baseline, trials = {}, []
    for r in data:
        t, k, x, y, z = (r[field] for field in fields)
        p = r["pair"]
        start = float(x), float(y)
        if baseline.setdefault(p, start) != start:
            raise ValueError("Nonunique estimates in " + p)
        trials.append((p, r["arm"], t, int(k), float(z)))
    return ranges.intervals(baseline, trials)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--table",
        type=Path,
        required=True,
        help="Aggregate ranked trial table with the S64 schema",
    )
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    print(
        ranges.save(
            a.out, *unpack(ranges._read(a.table)), {"sha256": ranges.m.sha(a.table)}
        )
    )


if __name__ == "__main__":
    main()
