"""Build paired references from mature FASTA files by 5p and 3p suffixes."""

import argparse
import gzip
import re
from collections import defaultdict
from pathlib import Path

from mirarmaudit import ARMS, emit, label


def parse(f):
    name = None
    seq = []
    for line in f:
        if not line.strip():
            continue
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq).upper().replace("U", "T")
            if not line[1:].strip():
                raise ValueError("Missing FASTA label")
            name = line[1:].strip().split(maxsplit=1)[0]
            seq = []
        else:
            if name is None:
                raise ValueError("Missing FASTA header")
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq).upper().replace("U", "T")


def build(inputs, prefix):
    names = set()
    rows = []
    for rule, file in inputs:
        if label(rule) in names:
            raise ValueError("Use unique labels per FASTA")
        names.add(rule)
        fpath = Path(file)
        pairs = defaultdict(set)
        with (gzip.open if fpath.suffix == ".gz" else open)(
            fpath, "rt", encoding="utf-8-sig"
        ) as f:
            for name, s in parse(f):
                if name.startswith(prefix) and name.endswith(("-5p", "-3p")):
                    if not re.fullmatch("[ACGT]+", s):
                        raise ValueError(f"Invalid or empty sequence: {name}")
                    pairs[label(name[:-3]), name[-2:]].add(s)
        n = len(rows)
        for p in sorted({x for x, a in pairs}):
            if all(len(pairs[p, a]) == 1 for a in ARMS):
                for a in ARMS:
                    rows.append((p, a, rule, next(iter(pairs[p, a]))))
        if n == len(rows):
            raise ValueError(f"No unambiguous paired names for {rule}")
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--fasta", nargs=2, action="append", required=True, metavar=("RULE", "FILE")
    )
    p.add_argument("--prefix", default="")
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    if a.out.exists():
        p.error("Use a new output path")
    try:
        emit(a.out, "pair arm rule sequence", build(a.fasta, a.prefix))
    except (ValueError, OSError) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
