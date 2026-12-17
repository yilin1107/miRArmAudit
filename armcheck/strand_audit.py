"""Screen an oligonucleotide background for distinct exact reverse complements."""

import argparse
from collections import defaultdict
from pathlib import Path

from mirarmaudit import emit, reference, tab


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def inspect(panel, background=None, name_col="name"):
    refs, _ = reference(panel)
    owners = defaultdict(set)
    if background is not None:
        for i, row in enumerate(tab(background, name_col + " sequence"), 2):
            s = row["sequence"].upper().replace("U", "T")
            if not s or set(s) - set("ACGT"):
                raise ValueError(f"Non-canonical reference at line {i}")
            owners[s].add(row[name_col])
        if not owners:
            raise ValueError("Empty reference")
    else:
        for (rule, pair, arm), strings in refs.items():
            for s in strings:
                owners[s].add(pair + "-" + arm)
    findings = []
    for (rule, pair, arm), strings in sorted(refs.items()):
        for s in sorted(strings):
            partner = rc(s)
            hit = partner != s and partner in owners
            findings.append(
                (
                    rule,
                    pair,
                    arm,
                    s,
                    int(s in owners),
                    int(hit),
                    int(s == partner),
                    partner if hit else None,
                    "|".join(sorted(owners[partner])) if hit else None,
                )
            )
    return findings


def screen(panel, background, name_col, path):
    result = inspect(panel, background, name_col)
    emit(
        path,
        "rule pair arm sequence listed distinct_RC self_RC partner_sequence partner_names",
        result,
    )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument(
        "--background",
        type=Path,
        help="TSV with name and sequence columns. Default is the union of panel targets.",
    )
    parser.add_argument("--name-column", default="name")
    parser.add_argument("--out", type=Path, required=True)
    x = parser.parse_args()
    if x.out.exists():
        parser.error("Choose a new file")
    result = screen(x.panel, x.background, x.name_column, x.out)
    print(
        len(result),
        "assignments,",
        sum(r[5] for r in result),
        "with distinct reverse complements. Sequence identity alone cannot establish the assignment policy.",
    )


if __name__ == "__main__":
    main()
