"""Reconstruct post hoc variant ranking and donor stability.

Recompute Tables S9, S11, S31, S34 in
tables/ and benchmark/. Only standard library modules and public data are used.
"""

import csv
import io
import math
from collections import Counter, defaultdict
from pathlib import Path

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
        writer.writerow(
            {k: format(v, ".9g") if isinstance(v, float) else v for k, v in row.items()}
        )
    dest = ROOT / path
    data = buf.getvalue().encode("utf-8")
    if verify:
        check(data == dest.read_bytes(), f"Mismatch in {path}")
    else:
        dest.parent.mkdir(exist_ok=True)
        dest.write_bytes(data)
    print("Verified" if verify else "Wrote", path, len(records), "rows")


def opposite(a, b, margin):
    return a * b < 0 and min(abs(a), abs(b)) >= max(margin, 1e-12)


def raw_counts(series):
    """Load target-projected counts by library and the public donor mapping."""
    path = Path("projection") / series
    counts = {}
    for row in read(path / "manifest.tsv"):
        values = read(path / row["path"])
        q = {v["sequence"]: int(v["count"]) for v in values}
        check(len(q) == len(values) and min(q.values()) >= 0, "Invalid projection")
        check(row["sample"] not in counts, "Repeated library")
        counts[row["sample"]] = q
    donors = {
        r["sample"]: r["donor"] for r in read(f"external_a/{series}/metadata.tsv")
    }
    check(counts.keys() == donors.keys() and all(donors.values()), "Invalid donor map")
    return counts, donors


def reconstruct(series, panel, checks):
    """Re-enumerate candidates independently of the study software and S29."""
    counts, donors = raw_counts(series)
    trials, transitions, tie_changes = [], [], []
    before = Counter()
    for pair in sorted(panel):
        refs = panel[pair]
        # Per library: archive 5p/3p counts followed by pooled 5p/3p counts.
        cells = {
            sample: [
                sum(q.get(s, 0) for s in refs[rule, arm])
                for rule in ("archive", "pool")
                for arm in ARMS
            ]
            for sample, q in counts.items()
        }
        if any(min(row) < MINIMUM for row in cells.values()):
            continue
        for sample, (a, b, x, y) in cells.items():
            before[sample] += int((a - b) * (x - y) < 0)
        for arm in ARMS:
            extras = refs["pool", arm] - refs["archive", arm]
            reads = {s: sum(q.get(s, 0) for q in counts.values()) for s in extras}
            order = sorted(extras, key=lambda s: (-reads[s], s))
            # The dataset has no ties crossing the first or second rank boundary.
            check(len(order) >= 2, f"Fewer than two variants in {series} {pair} {arm}")
            for j in (1, 2):
                if j < len(order):
                    check(
                        reads[order[j - 1]] > reads[order[j]],
                        "Ambiguous shortcut boundary",
                    )
            for rank, s in enumerate(order, 1):
                gain = {m: {} for m in MARGINS}
                low = math.inf
                to_tie = from_tie = ties_after = ties_before = 0
                for sample, (a, b, x, y) in cells.items():
                    k = counts[sample].get(s, 0)
                    u, v = (x - k, y) if arm == "5p" else (x, y - k)
                    low = min(low, u, v)
                    check(low >= MINIMUM, f"Coverage lost in {series} {pair} {arm} {s}")
                    archive, pool, omitted = map(math.log2, (a / b, x / y, u / v))
                    ties_before += int(a == b or x == y)
                    ties_after += int(a == b or u == v)
                    if (x == y) != (u == v):
                        tie_changes.append(
                            dict(
                                series=series,
                                pair=pair,
                                arm=arm,
                                removed=s,
                                sample=sample,
                                archive_5p=a,
                                archive_3p=b,
                                pool_5p=x,
                                pool_3p=y,
                                omitted_5p=u,
                                omitted_3p=v,
                                opposite_before=int(opposite(archive, pool, 0)),
                                opposite_after=int(opposite(archive, omitted, 0)),
                            )
                        )
                    for margin in MARGINS:
                        old = opposite(archive, pool, margin)
                        new = opposite(archive, omitted, margin)
                        gain[margin][sample] = int(old) - int(new)
                        if old != new:
                            transitions.append(
                                dict(
                                    series=series,
                                    pair=pair,
                                    arm=arm,
                                    removed=s,
                                    rank=rank,
                                    sample=sample,
                                    min_abs_log2=margin,
                                    transition="resolved" if old else "new",
                                    omitted_reads=k,
                                    archive_5p=a,
                                    archive_3p=b,
                                    pool_5p=x,
                                    pool_3p=y,
                                    omitted_5p=u,
                                    omitted_3p=v,
                                )
                            )
                    to_tie += int(gain[0][sample] == 1 and u == v)
                    from_tie += int(gain[0][sample] == -1 and x == y)
                plain, restricted = (
                    Counter(gain[0].values()),
                    Counter(gain[0.25].values()),
                )
                row = dict(
                    series=series,
                    pair=pair,
                    arm=arm,
                    removed=s,
                    length=len(s),
                    rank=rank,
                    reads=reads[s],
                    eligible_after=1,
                    min_after=low,
                    resolved=plain[1],
                    new=plain[-1],
                    resolved_to_tie=to_tie,
                    new_from_tie=from_tie,
                    reduction=plain[1] - plain[-1],
                    resolved_025=restricted[1],
                    new_025=restricted[-1],
                )
                key = series, pair, arm, s
                reference = checks.pop(key)
                for field, value in dict(
                    row, ties_before=ties_before, ties_after=ties_after
                ).items():
                    if field in reference:
                        check(
                            str(value) == reference[field],
                            f"S29 mismatch {key} {field}",
                        )
                trials.append((row, gain))
    return (
        trials,
        transitions,
        donor_stability(series, trials, donors, before),
        tie_changes,
    )


def donor_stability(series, trials, donors, before):
    """Re-rank by net reduction on remaining people. Retain all tied winners."""
    rows = []
    winner = max(trials, key=lambda t: t[0]["reduction"])
    check(
        sum(t[0]["reduction"] == winner[0]["reduction"] for t in trials) == 1,
        "Nonunique full-series winner",
    )
    for donor in dict.fromkeys(donors.values()):
        held = {s for s, d in donors.items() if d == donor}

        def test(trial):
            return sum(trial[1][0][s] for s in held)

        scores = [t[0]["reduction"] - test(t) for t in trials]
        best = [t for t, score in zip(trials, scores) if score == max(scores)]
        # Keep the full-series winner first for readability when the fold ties.
        best.sort(
            key=lambda t: (
                -t[0]["reduction"],
                t[0]["pair"],
                t[0]["arm"],
                t[0]["removed"],
            )
        )
        base = sum(before[s] for s in held)
        names = ["{pair}-{arm} {length}nt".format(**t[0]) for t in best]
        rows.append(
            dict(
                series=series,
                donor=donor,
                heldout_libraries=len(held),
                heldout_disagreements_before=base,
                heldout_after_full_winner=base - test(winner),
                full_winner_best_on_remaining=int(winner in best),
                tied_best=len(best),
                train_best_reduction=max(scores),
                best_test_reduction_min=min(map(test, best)),
                best_test_reduction_max=max(map(test, best)),
                top_insert_in_training="|".join(names),
            )
        )
    return rows


def summarize(trials):
    summaries = []
    for series in (*SERIES, "ALL"):
        subset = [t for t in trials if series == "ALL" or t[0]["series"] == series]
        for margin in MARGINS:
            for strategy, top_k in (("top1", 1), ("top2", 2), ("all", math.inf)):
                selected = [(r, g[margin]) for r, g in subset if r["rank"] <= top_k]
                cells, pairs, arms = set(), set(), set()
                net = []
                changed = 0
                for row, gains in selected:
                    key = (row["series"], row["pair"])
                    pairs.add(key)
                    changed += int(any(gains.values()))
                    net.append(sum(gains.values()))
                    for sample, gain in gains.items():
                        if gain:
                            cells.add((*key, sample))
                            arms.add((*key, row["arm"]))
                denom = {(r["series"], r["pair"], s) for r, g in selected for s in g}
                summaries.append(
                    dict(
                        series=series,
                        min_abs_log2=margin,
                        strategy=strategy,
                        pairs=len(pairs),
                        observations=len(denom),
                        trials=len(selected),
                        nonzero_trials=sum(r["reads"] > 0 for r, _ in selected),
                        changed_trials=changed,
                        affected_pairs=len({x[:2] for x in cells}),
                        affected_arms=len(arms),
                        affected_cells=len(cells),
                        net_fewer=sum(x > 0 for x in net),
                        net_more=sum(x < 0 for x in net),
                        net_same=net.count(0),
                    )
                )
    return summaries


def build(root):
    global ROOT
    ROOT = root
    verify = False
    panel = defaultdict(lambda: defaultdict(set))
    for r in read("armcheck/data/panel.tsv"):
        panel[r["pair"]][r["rule"], r["arm"]].add(r["sequence"])
    s29 = read("tables/S29_public_deletions.tsv")
    checks = {(r["series"], r["pair"], r["arm"], r["removed"]): r for r in s29}
    check(len(checks) == len(s29), "Duplicate S29 keys")
    trials, events, held, ties = [], [], [], []
    for series in SERIES:
        tt, ee, hh, tied = reconstruct(series, panel, checks)
        trials.extend(tt)
        events.extend(ee)
        held.extend(hh)
        ties.extend(tied)
    check(not checks, "S29 contains trials absent from compact public counts")
    ranks = [r for r, _ in trials]
    extra = [r for r in ranks if r["rank"] > 2 and r["resolved"] + r["new"] > 0]
    output("tables/S9_omission_benchmark.tsv", summarize(trials), verify)
    output("tables/S11_extra_variants.tsv", extra, verify)
    output("tables/S31_donor_omissions.tsv", held, verify)
    output("tables/S34_ranked_trials.tsv", ranks, verify)
    output("benchmark/transitions.tsv", events, verify)
    output("benchmark/tie_changes.tsv", ties, verify)
