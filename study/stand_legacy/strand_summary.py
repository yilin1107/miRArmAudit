"""Reconstruct strand sensitivity.

Write tables to tables/. Only standard library modules and public data are used.
"""

import argparse
import csv
import io
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
SERIES = ("GSE118125", "GSE199533", "GSE57780")
ARMS = ("5p", "3p")
MARGINS = (0, 0.25)
MINIMUM = 10
TOL = 1e-10


def read(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def output(path, records, verify):
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, list(records[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in records:
        writer.writerow({k: format(v, ".9g") if isinstance(v, float) else v
                         for k, v in row.items()})
    dest = ROOT / path
    data = buf.getvalue().encode("utf-8")
    if verify:
        check(data == dest.read_bytes(), f"Mismatch in {path}")
    else:
        dest.parent.mkdir(exist_ok=True)
        dest.write_bytes(data)
    print("Verified" if verify else "Wrote", path, len(records), "rows")


def strands():
    """Count each primary pair and preparation setting once under both directions."""
    source = [r for r in read("orientation/pairs.tsv") if r["scope"] == "primary"]
    keys = {(r["pair"], r["lab"], r["protocol"]) for r in source}
    check(len(keys) == len(source), "Repeated pair and preparation setting")
    rows = []
    for cut in (1, 10, 25):
        keep = [r for r in source if int(r["minimum_aligned"]) >= cut]
        support = Counter(r["pair"] for r in keep)
        for subset, obs in (
                ("all", keep),
                ("exclude3184", [r for r in keep if r["pair"] != "hsa-miR-3184"]),
                ("RC", [r for r in keep if r["flagged"] == "1"]),
                ("no_RC", [r for r in keep if r["flagged"] == "0"]),
                ("complete", [r for r in keep if support[r["pair"]] == 6])):
            errors = {}
            nonzero = [r for r in obs if abs(float(r["nominal"])) > TOL]
            wrong = {}
            for rule in ("both", "forward"):
                errors[rule] = [abs(float(r[rule]) - float(r["nominal"])) for r in obs]
                check(all(abs(float(r["AE_" + rule]) - e) < TOL for r, e in zip(obs, errors[rule])),
                      f"Incorrect absolute error in {rule}")
                wrong[rule] = sum(float(r[rule]) * float(r["nominal"]) < 0 for r in nonzero)
            delta = [f - b for f, b in zip(errors["forward"], errors["both"])]
            rows.append(dict(
                cut=cut, subset=subset, n=len(obs), pairs=len({r["pair"] for r in obs}),
                nonzero=len(nonzero), wrong_both=wrong["both"], wrong_forward=wrong["forward"],
                medAE_both=median(errors["both"]), medAE_forward=median(errors["forward"]),
                median_paired_delta=median(delta), sum_abs_error_reduction=-math.fsum(delta),
                improved=sum(d < -TOL for d in delta), tied=sum(abs(d) <= TOL for d in delta),
                worse=sum(d > TOL for d in delta)))
    return rows



if __name__=='__main__':output('tables/S33_strand_sensitivity.tsv',strands(),False)
