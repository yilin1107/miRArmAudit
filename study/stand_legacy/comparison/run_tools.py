"""Run independent exact matching and precursor alignment on the six FASTQ fixtures."""

import argparse
import csv
import hashlib
import json
import os
import platform
import re
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TOOLS, CACHE, OUT = (ROOT / x for x in ["tools", "work", "results"])


def read(p):
    with p.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, rows):
    with p.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(
            f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def fasta(path, records):
    with path.open("w", newline="\n", encoding="ascii") as out:
        for name, seq in records:
            out.write(f">{name}\n{seq}\n")


def collapse(path):
    counts = Counter()
    with path.open(encoding="ascii") as f:
        for name in f:
            seq, plus, q = next(f).rstrip(), next(f).rstrip(), next(f).rstrip()
            if not (
                name.startswith("@") and plus.startswith("+") and len(q) == len(seq)
            ):
                raise ValueError("Bad FASTQ")
            counts[seq] += 1
    return counts


def seqkit(panel, samples):
    program = str(TOOLS / "seqkit.exe") if os.name == "nt" else "seqkit"
    version = subprocess.check_output([program, "version"], text=True).strip()
    if "v2.14.0" not in version:
        raise RuntimeError("Expected SeqKit v2.14.0")
    tags = defaultdict(set)
    for x in panel:
        if not re.fullmatch("[ACGT]+", x["sequence"]):
            raise ValueError("Expected DNA panel")
        tags[x["sequence"]].add((x["rule"], x["pair"], x["arm"]))
    motifs = {f"m{i}": s for i, s in enumerate(sorted(tags))}
    fasta(CACHE / "patterns.fa", ((k, f"^{v}$") for k, v in motifs.items()))
    counts, stats = Counter(), []
    for sample, path in samples.items():
        file = CACHE / (sample + ".tsv")
        start = time.monotonic()
        subprocess.run(
            [
                program,
                "locate",
                "-P",
                "-r",
                "-j",
                "1",
                "-t",
                "dna",
                "-f",
                str(CACHE / "patterns.fa"),
                "-o",
                str(file),
                str(path),
            ],
            check=True,
        )
        elapsed = time.monotonic() - start
        seen = set()
        for hit in read(file):
            seq = motifs[hit["patternName"]]
            if hit["seqID"] in seen or hit["matched"] != seq or int(hit["start"]) != 1:
                raise RuntimeError(f"Unexpected SeqKit hit {hit}")
            seen.add(hit["seqID"])
            for target in tags[seq]:
                counts[(sample,) + target] += 1
        stats.append(
            {
                "sample": sample,
                "reads": sum(collapse(path).values()),
                "hits_any_rule": len(seen),
                "seqkit_seconds": round(elapsed, 4),
            }
        )
    write(OUT / "seqkit_coverage.tsv", stats)
    write(
        OUT / "seqkit_counts.tsv",
        [
            {"sample": n, "rule": r, "pair": p, "arm": a, "seqkit": counts[n, r, p, a]}
            for n in samples
            for r, p, a in sorted(set().union(*tags.values()))
        ],
    )
    return {
        "version": version,
        "unique_patterns": len(motifs),
        "reads": sum(x["reads"] for x in stats),
        "matched": sum(x["hits_any_rule"] for x in stats),
    }


def prepare_precursors(panel):
    seqs = (TOOLS / "hairpin.fa").read_text(encoding="ascii").split(">")
    hairpins = {
        x.split()[0].lower(): "".join(x.splitlines()[1:]).replace("U", "T")
        for x in seqs
        if x.startswith("hsa-")
    }
    arms = defaultdict(dict)
    for x in panel:
        if x["rule"] == "miRBase":
            arms[x["pair"]][x["arm"]] = x["sequence"]
    prec, mat, index, info = {}, {}, {}, []
    for pair, seqs in sorted(arms.items()):
        eligible = [
            name
            for name, seq in hairpins.items()
            if re.fullmatch(re.escape(pair.lower()) + r"(-[0-9]+)?", name)
            and all(seq.count(s) == 1 for s in seqs.values())
        ]
        info.append(
            {
                "pair": pair,
                "eligible": len(eligible),
                "precursors": ",".join(eligible),
                "included": int(len(eligible) == 1),
            }
        )
        if len(eligible) != 1:
            continue
        name = eligible[0]
        prec[name] = hairpins[name]
        for arm, seq in seqs.items():
            label = pair + "-" + arm
            mat[label] = seq
            index[label.lower(), name] = pair, arm
    write(OUT / "precursor_selection.tsv", info)
    fasta(CACHE / "precursors.fa", prec.items())
    fasta(CACHE / "mature.fa", mat.items())
    return index


def mirdeep(panel, samples, distro):
    index = prepare_precursors(panel)
    codes = {f"S{i:02d}": k for i, k in enumerate(samples, 1)}
    seqs = [
        (c, seq, n)
        for c, k in codes.items()
        for seq, n in sorted(collapse(samples[k]).items())
    ]
    fasta(
        CACHE / "reads.fa",
        ((f"{c}_{i}_x{n}", seq) for i, (c, seq, n) in enumerate(seqs)),
    )
    shell = (["wsl.exe", "-d", distro, "--"] if os.name == "nt" else []) + [
        "bash",
        "-c",
    ]
    version = subprocess.check_output(
        shell + ["bowtie --version | head -n1"], text=True, cwd=CACHE
    )
    counts, times = {}, {}
    for label, args in [
        ("default", ""),
        ("g0", "-g 0"),
        ("g0_trim", "-g 0 -e 0 -f 0"),
        ("posthoc_e3", "-e 3"),
    ]:
        cmd = (
            'set -eu\nexport PATH="$PWD/../tools/mirdeep2/bin:$PATH"\n'
            "quantifier.pl -j -P -p precursors.fa -m mature.fa -r reads.fa "
            f"-y {label} {args}"
        )
        file = CACHE / f"miRNAs_expressed_all_samples_{label}.csv"
        if file.exists():
            file.unlink()
        start = time.monotonic()
        with (CACHE / f"{label}.log").open("wb") as out:
            subprocess.run(
                shell + [cmd],
                cwd=CACHE,
                stdout=out,
                stderr=subprocess.STDOUT,
                check=True,
            )
        times[label] = round(time.monotonic() - start, 4)
        observed = {}
        for row in read(file):
            pair, arm = index[row["#miRNA"].lower(), row["precursor"].lower()]
            for c, name in codes.items():
                value, key = float(row[c]), (name, pair, arm)
                if not value.is_integer() or value < 0 or key in observed:
                    raise ValueError(f"Bad miRDeep2 value {key}")
                observed[key] = int(value)
        if len(observed) != len(samples) * len(index):
            raise ValueError("Missing miRDeep2 count rows")
        counts[label] = observed
    write(
        OUT / "mirdeep_counts.tsv",
        [
            dict(sample=n, pair=p, arm=a, **{k: v[n, p, a] for k, v in counts.items()})
            for n, p, a in sorted(counts["default"])
        ],
    )
    return {
        "version": "miRDeep2 v0.1.3",
        "bowtie": version.strip(),
        "n_arms": len(index),
        "wall_seconds": times,
        "collapsed_read_entries": len(seqs),
    }


def inputs(tool):
    return [
        tool / "data/panel.tsv",
        tool / "example/truth.tsv",
        tool / "example/manifest.tsv",
    ] + [tool / "example" / x["path"] for x in read(tool / "example/manifest.tsv")]


def hashes(tool):
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs(tool)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", type=Path, default=ROOT.parent / "armcheck")
    parser.add_argument("--distro", default="Ubuntu-22.04")
    args = parser.parse_args()
    CACHE.mkdir(exist_ok=True)
    OUT.mkdir(exist_ok=True)
    files = inputs(args.tool)
    sample_paths = {p.stem: p for p in files[3:]}
    panel = read(files[0])
    report = {
        "python": platform.python_version(),
        "platform": platform.system(),
        "seqkit": seqkit(panel, sample_paths),
        "mirdeep": mirdeep(panel, sample_paths, args.distro),
        "input_sha256": hashes(args.tool),
    }
    (OUT / "report.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="ascii"
    )
    print(json.dumps(report, indent=2))
