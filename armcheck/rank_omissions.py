"""Compare read-ranked subsets of a completed single-omission audit."""

import argparse
import json
from collections import defaultdict
from itertools import groupby
from pathlib import Path

import mirarmaudit as m

KEY = "first second pair arm removed"
DETAIL = KEY + " rank reads eligible_after resolved new affected_cells"
SUMMARY = ("strategy pairs observations trials nonzero_trials evaluable_trials "
           "lost_support_trials changed_trials affected_pairs affected_cells "
           "missed_changed_trials missed_cells tied_boundaries positive_tied_boundaries")


def require(test, message):
    if not test:
        raise ValueError(message)


def key(row):
    return tuple(row[k] for k in KEY.split())


def load(run):
    """Check the matching trial and library groups in their original output order."""
    trials = m.tab(run / "variants.tsv", KEY + " reads libraries eligible_after resolved new series_denominator")
    detail = m.tab(run / "variant_libraries.tsv",
                   KEY + " sample count dominance_before dominance_after eligible_after")
    blocks = groupby(detail, key)
    groups = defaultdict(list)
    seen, samples, denominator = set(), None, None
    for row in trials:
        k, block = next(blocks, (None, ()))
        require(key(row) == k and k not in seen, "Unmatched or repeated trial")
        seen.add(k)
        require(row["arm"] in ("5p", "3p") and row["eligible_after"] in ("0", "1"),
                "Invalid arm or eligibility")
        eligible = int(row["eligible_after"])
        ids, changes = set(), set()
        total = resolved = new = dropped = 0
        for r in block:
            sample = r["sample"]
            require(sample not in ids and row["eligible_after"] == r["eligible_after"],
                    "Duplicate library or inconsistent eligibility")
            ids.add(sample)
            require(int(r["count"]) >= 0, "Negative count")
            total += int(r["count"])
            a, b = r["dominance_before"], r["dominance_after"]
            calls = ("opposite", "same", "tie")
            require(a in calls and b in (*calls, "excluded"), "Invalid dominance")
            dropped += int(b == "excluded")
            if eligible and (a == "opposite") != (b == "opposite"):
                changes.add((row["pair"], sample))
                resolved += int(a == "opposite")
                new += int(b == "opposite")
        require(total == int(row["reads"]) and len(ids) == int(row["libraries"]),
                "Inconsistent read or library count")
        require((not dropped) == bool(eligible), "Inconsistent support")
        expected = (str(resolved), str(new)) if eligible else ("NA", "NA")
        require((row["resolved"], row["new"]) == expected, "Inconsistent trial transitions")
        den = int(row["series_denominator"])
        if samples is None:
            samples, denominator = ids, den
        require(ids == samples and den == denominator and den > 0 and den % len(ids) == 0,
                "Inconsistent baseline support")
        groups[k[2:4]].append((total, row["removed"], row, changes))
    require(next(blocks, None) is None, "Unexpected per-library trial")
    require(len({k[:2] for k in seen}) <= 1, "Multiple rule comparisons in one run")
    pairs = denominator // len(samples) if samples else None
    meta = None
    if (run / "run.json").exists():
        meta = json.loads((run / "run.json").read_text(encoding="utf-8")).get("variants")
        require(meta and len(seen) == meta["trials"], "Run metadata disagrees with trial count")
    elif (run / "eligibility.tsv").exists():
        meta, = m.tab(run / "eligibility.tsv", "common_pairs observations")
    if meta:
        support = int(meta["common_pairs"]), int(meta["observations"])
        require(not seen or support == (pairs, denominator), "Run metadata disagrees with support")
        pairs, denominator = support
    return groups, pairs, denominator


def rank(run, out):
    """A trial that loses coverage keeps its original rank and no transition score."""
    if out.exists():
        raise FileExistsError(f"Choose a new output directory: {out}")
    groups, pairs, denominator = load(run)
    rows = []
    for group in sorted(groups):
        trials = groups[group]
        trials.sort(key=lambda item: (-item[0], item[1]))
        for i, (reads, _, r, cells) in enumerate(trials, 1):
            ok = int(r["eligible_after"])
            data = (*key(r), i, reads, ok, r["resolved"], r["new"], len(cells) if ok else None)
            rows.append((i, reads, ok, cells, data))
    summary = []
    all_cells = {c for _, _, _, cells, _ in rows for c in cells}
    all_changed = sum(bool(cells) for _, _, _, cells, _ in rows)
    for strategy, n in (("top1", 1), ("top2", 2), ("all", None)):
        chosen = [x for x in rows if n is None or x[0] <= n]
        valid = sum(x[2] for x in chosen)
        affected = {c for _, _, _, cells, _ in chosen for c in cells}
        changed = sum(bool(x[3]) for x in chosen)
        measures = (changed, len({p for p, _ in affected}), len(affected),
                    all_changed - changed, len(all_cells - affected))
        ties = [g[n][0] for g in groups.values()
                if n and len(g) > n and g[n][0] == g[n - 1][0]]
        summary.append((strategy, pairs, denominator, len(chosen),
                        sum(x[1] > 0 for x in chosen), valid, len(chosen) - valid,
                        *(measures if valid else (None,) * 5),
                        len(ties) if chosen else None,
                        sum(v > 0 for v in ties) if chosen else None))
    out.mkdir(parents=True)
    m.emit(out / "summary.tsv", SUMMARY, summary)
    m.emit(out / "ranked_trials.tsv", DETAIL, (r[-1] for r in rows))
    m.emit(out / "extra_variants.tsv", DETAIL, (r[-1] for r in rows if r[0] > 2 and r[3]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run", type=Path, required=True, help="Directory containing both --variants tables")
    p.add_argument("--out", type=Path, required=True, help="New output directory")
    args = p.parse_args()
    try:
        rank(args.run, args.out)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
