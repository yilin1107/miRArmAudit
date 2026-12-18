"""Optional default miRDeep2 alignment of public, positive, collapsed GEO inserts."""

import argparse
import csv
import hashlib
import os
import subprocess

import run_tools
from run_tools import ROOT, prepare_precursors, read, write

SERIES = ("GSE118125", "GSE199533", "GSE57780")


def run(series, source, tool, distro):
    case = source / series
    cache = ROOT / "work" / series
    cache.mkdir(parents=True, exist_ok=True)
    run_tools.CACHE = cache
    index = prepare_precursors(read(tool / "data/panel.tsv"))
    samples = {f"S{i:02d}": x for i, x in enumerate(read(case / "manifest.tsv"), 1)}
    audit = {x["sample"]: x for x in read(case / "audit.tsv")}
    with (cache / "reads.fa").open("w", encoding="ascii", newline="\n") as out:
        i = 0
        for code, r in samples.items():
            file = case / r["path"]
            with file.open("rb") as data:
                if (
                    hashlib.file_digest(data, "sha256").hexdigest()
                    != audit[r["sample"]]["sha256"]
                ):
                    raise ValueError("GEO sequence table changed: " + r["sample"])
            with file.open(encoding="ascii") as f:
                for row in csv.DictReader(f, delimiter="\t"):
                    n = int(row["count"])
                    if n > 0:
                        i += 1
                        out.write(f">{code}_{i}_x{n}\n{row['sequence']}\n")
    print(series, i, "collapsed records", flush=True)
    shell = (["wsl.exe", "-d", distro, "--"] if os.name == "nt" else []) + [
        "bash",
        "-c",
    ]
    cmd = (
        'set -eu\nexport PATH="$PWD/../../tools/mirdeep2/bin:$PATH"\n'
        "quantifier.pl -j -P -p precursors.fa -m mature.fa -r reads.fa -y geo"
    )
    matrix = cache / "miRNAs_expressed_all_samples_geo.csv"
    if matrix.exists():
        matrix.unlink()
    with (cache / "geo.log").open("wb") as out:
        subprocess.run(
            shell + [cmd], cwd=cache, stdout=out, stderr=subprocess.STDOUT, check=True
        )
    obs = {}
    for row in read(matrix):
        pair, arm = index[row["#miRNA"].lower(), row["precursor"].lower()]
        for code, s in samples.items():
            key = s["sample"], pair, arm
            x = float(row[code])
            if key in obs or x < 0 or not x.is_integer():
                raise ValueError("Unexpected miRDeep2 output")
            obs[key] = int(x)
    if len(obs) != len(samples) * len(index):
        raise RuntimeError("Missing miRDeep2 output")
    write(
        cache / "aligned.tsv",
        [
            {"sample": s, "pair": p, "arm": a, "count": n}
            for (s, p, a), n in sorted(obs.items())
        ],
    )
    print(series, len(obs), "aligned count cells", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=type(ROOT), default=ROOT.parent / "external_a")
    p.add_argument("--tool", type=type(ROOT), default=ROOT.parent / "armcheck")
    p.add_argument("--distro", default="Ubuntu-22.04")
    args = p.parse_args()
    run_tools.OUT.mkdir(exist_ok=True)
    for gse in SERIES:
        run(gse, args.source, args.tool, args.distro)
