"""Build fixed-start sequence pools from mature and precursor FASTA files, then audit libraries."""
import argparse
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import mirarmaudit as m
from panel_from_fasta import parse

RULES = ("miRBase", "pool")


def fasta(path, prefix):
    with (gzip.open if path.suffix.lower() == ".gz" else open)(
        path, "rt", encoding="utf-8-sig"
    ) as f:
        for name, seq in parse(f):
            if name.startswith(prefix):
                yield m.label(name), seq


def placements(hairpins, five, three):
    """All precursors containing each arm once, in order, without overlap."""
    for name, seq in hairpins.items():
        i = seq.find(five)
        if i < 0 or seq.find(five, i + 1) >= 0:
            continue
        j = seq.find(three)
        if j >= i + len(five) and seq.find(three, j + 1) < 0:
            yield name, i, j


def build(mature, hairpin, output, prefix="", exclude_panel=None):
    """Record each accepted and rejected name. Exclusions precede sequence checks."""
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError("Choose a new or empty output folder")
    exclude = (
        {m.label(row["pair"]) for row in m.tab(exclude_panel, "pair")}
        if exclude_panel else set()
    )
    products = defaultdict(lambda: defaultdict(set))
    unsuffixed = []
    for name, seq in fasta(mature, prefix):
        if not name.endswith(("-5p", "-3p")):
            unsuffixed.append((name, "missing_arm_suffix"))
            continue
        products[m.label(name[:-3])][name[-2:]].add(seq)
    hairpins = {}
    for name, seq in fasta(hairpin, prefix):
        if name in hairpins:
            raise ValueError(f"Duplicate precursor ID: {name}")
        hairpins[name] = seq
    rows, decisions = [], []
    for pair in sorted(products):
        arms = [products[pair][arm] for arm in m.ARMS]
        f, t = [next(iter(values)) if len(values) == 1 else "" for values in arms]
        precursor, candidates = None, None
        n = [0, 0]
        if not all(arms):
            status = "unpaired"
        elif not all(re.fullmatch("[ACGT]+", x) for x in (f, t)):
            status = "ambiguous_mature"
        elif pair in exclude:
            status = "excluded"
        elif min(len(f), len(t)) < 18:
            status = "short"
        else:
            hits = list(placements(hairpins, f, t))
            candidates = len(hits)
            if not hits:
                status = "no_precursor"
            elif len(hits) > 1:
                status = "multiple_precursors"
            else:
                precursor, i, j = hits[0]
                seq = hairpins[precursor]
                if not re.fullmatch("[ACGT]+", seq):
                    status = "ambiguous_hairpin"
                else:
                    status = "accepted"
                    for k, (arm, s, pos) in enumerate(zip(m.ARMS, (f, t), (i, j))):
                        rows.append((pair, arm, RULES[0], s))
                        lo, hi = max(18, len(s) - 3), min(len(s) + 3, len(seq) - pos)
                        for length in range(lo, hi + 1):
                            rows.append((pair, arm, RULES[1], seq[pos:pos+length]))
                            n[k] += 1
        decisions.append((pair, status, precursor, candidates, len(f) or None, len(t) or None, *n))

    output.mkdir(parents=True, exist_ok=True)
    panel = output / "panel.tsv"
    m.emit(panel, "pair arm rule sequence", rows)
    owners = defaultdict(set)
    for pair, arm, rule, seq in rows:
        owners[rule, seq].add((pair, arm))
    shared = [(rule, seq, pair, arm) for (rule, seq), names in sorted(owners.items())
              if len(names) > 1 for pair, arm in sorted(names)]
    nshared = Counter(row[2] for row in shared)
    m.emit(output / "shared.tsv", "rule sequence pair arm", shared)
    m.emit(output / "unsuffixed.tsv", "name status", sorted(unsuffixed))
    m.emit(output / "decisions.tsv",
           "pair status precursor candidates length5 length3 targets5 targets3 shared_targets",
           ((*row, nshared[row[0]]) for row in decisions))
    states = Counter(row[1] for row in decisions)
    info = {
        "version": m.VERSION, "mature_sha256": m.sha(mature), "hairpin_sha256": m.sha(hairpin),
        "exclude_panel_sha256": m.sha(exclude_panel) if exclude_panel else None,
        "panel_sha256": m.sha(panel), "prefix": prefix, "min_length": 18, "window_3prime": [-3, 3],
        "names_without_arm_suffix": len(unsuffixed), "precursor_records": len(hairpins),
        "status": dict(sorted(states.items())), "assignments": len(rows),
        "shared_rule_sequences": len(set(row[:2] for row in shared))
    }
    (output / "build.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8", newline="\n")
    if not states["accepted"]:
        raise ValueError("No usable pairs. Inspect decisions.tsv and unsuffixed.tsv")
    return info


def audit(panel, manifest, output, minimum=10, shared="allow", fmt="auto"):
    """Run both rules with single-variant omissions and audit common coverage."""
    info = m.run(argparse.Namespace(
        panel=panel, manifest=manifest, out=output, minimum=minimum, shared=shared,
        format=fmt, contrast=None, variants=RULES,
    ))
    values = defaultdict(dict)
    for row in m.tab(output / "counts.tsv", "pair sample rule arm count"):
        x = row["count"]
        values[row["pair"], row["sample"]][row["rule"], row["arm"]] = (
            0 if x == "NA" else int(x)
        )
    pairs = sorted({p for p, _ in values})
    samples = sorted({s for _, s in values})
    if (len(values) != len(pairs)*len(samples) or any(len(row) != 4 for row in values.values())):
        raise ValueError("Expected complete 5p and 3p definitions for both rules")
    by_pair, by_lib, totals = [], [], []
    for cut in sorted({1, minimum, 25}):
        good = [(p, s) for (p, s), counts in values.items() if min(counts.values()) >= cut]
        n = len(samples)
        np = Counter(p for p, _ in good)
        ns = Counter(s for _, s in good)
        any_count = len(np)
        most = sum(5*x >= 4*n for x in np.values())
        all_count = sum(x == n for x in np.values())
        totals.append((len(pairs), n, cut, any_count, most, all_count, len(good), len(values)))
        by_pair.extend((p, cut, np[p], n) for p in pairs)
        by_lib.extend((s, cut, ns[s], len(pairs)) for s in samples)
        if cut == minimum and all_count != info["common_all"]:
            raise ArithmeticError("Audit and coverage disagree")
    m.emit(output / "coverage.tsv",
           "pairs libraries min_reads any_library_pairs at_least_80pct_pairs complete_pairs passing_cells all_cells", totals)
    m.emit(output / "pair_coverage.tsv", "pair min_reads passing_libraries libraries", by_pair)
    m.emit(output / "library_coverage.tsv", "sample min_reads passing_pairs pairs", by_lib)
    v = info["variants"]
    denom = v["observations"]
    opposite = v["baseline_opposite"] if denom else None
    rate = opposite / denom if denom else None
    m.emit(output / "eligibility.tsv", "minimum common_pairs observations opposite opposite_rate status",
           [(minimum, v["common_pairs"], denom, opposite, rate, "ok" if denom else "no_complete_pairs")])
    return {"common_pairs": v["common_pairs"], "observations": denom, "opposite": opposite,
            "opposite_rate": rate, "trials": v["trials"], "coverage_lost": v["coverage_lost"]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", action="version", version=m.VERSION)
    for key in ("mature", "hairpin", "out"):
        p.add_argument("--" + key, required=True, type=Path)
    p.add_argument("--prefix", default="", help="Case-sensitive prefix for both FASTA sources.")
    p.add_argument("--exclude-panel", type=Path, help="TSV with pair column. Exclude exactly these names.")
    p.add_argument("--manifest", type=Path, help="Optional sample, group, path TSV to audit.")
    p.add_argument("--minimum", type=int, default=10)
    p.add_argument("--shared", choices=["allow", "drop"], default="allow")
    p.add_argument("--format", choices=["tsv", "bgi", "fastq", "auto"], default="auto")
    a = p.parse_args()
    if a.minimum < 1:
        p.error("Minimum must be >=1")
    try:
        result = build(a.mature, a.hairpin, a.out, a.prefix, a.exclude_panel)
        if a.manifest:
            result["audit"] = audit(a.out / "panel.tsv", a.manifest, a.out / "audit",
                                    a.minimum, a.shared, a.format)
        print(json.dumps(result, indent=2))
    except (ValueError, OSError, csv.Error) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
