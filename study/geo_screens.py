"""Recompute Tables S49–S55 offline from the public count projections."""

import csv
import io
from collections import Counter, defaultdict
from pathlib import Path

from local_screen import Screen

ROOT = Path(__file__).resolve().parent
TABLES = ROOT / "tables"
SERIES = ("GSE118125", "GSE199533", "GSE57780")
PANELS = ("original", "additional")
OUTPUTS = (
    "S49_public_screens",
    "S50_public_margins",
    "S51_public_events",
    "S52_public_folds",
    "S53_coverage_summary",
    "S54_coverage_cells",
    "S55_coverage_heldout_miss",
)


def table(n):
    (p,) = TABLES.glob(f"S{n}_*.tsv")
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def encode(rows):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(
        out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    for row in rows:
        writer.writerow(
            {k: round(v, 8) if isinstance(v, float) else v for k, v in row.items()}
        )
    return out.getvalue().encode()


def require(test, what):
    if not test:
        raise ValueError(what)


def study(name, s, policy="keep", screen="all"):
    original = name == "original"
    panel = ROOT / (
        "armcheck/data/panel.tsv" if original else "custom/targets/panel.tsv"
    )
    manifest = (
        ROOT
        / (f"projection/{s}" if original else f"custom/{s}/projection")
        / "manifest.tsv"
    )
    audit = Screen(
        panel,
        manifest,
        ("archive" if original else "miRBase", "pool"),
        shared="allow" if policy == "keep" else "drop",
        donors=ROOT / "external_a" / s / "metadata.tsv",
        screen=screen,
    )
    return audit, [o for o in audit.observations() if o.status == "ok"]


def state_change_at_025(r):
    # This redefines disagreement. S50 additionally filters the original
    # strict transitions on the three distances to zero without redefining it.
    a = r["exact_log2"]

    def is_opposite(b):
        return int(a * b < 0 and min(abs(a), abs(b)) >= 0.25)

    return is_opposite(r["before_log2"]) - is_opposite(r["after_log2"])


def by_trial(z):
    return z["series"], z["pair"], z["arm"], z["tag"]


def by_cell(z):
    return z["series"], z["pair"], z["library"]


def count(rows, key):
    return len({key(x) for x in rows})


def complete_tables(name):
    source = 34 if name == "original" else 36
    checks = {
        (r["series"], r["pair"], r["arm"], r["removed"]): r for r in table(source)
    }
    trials = set()
    cells = 0
    folds = []
    events = []
    endpoint25 = {}
    for s in SERIES:
        study_run, available = study(name, s)
        eligible = [o for o in available if o.complete]
        cells += len(eligible)
        donors = study_run.donors
        pairs = {o.pair for o in eligible}
        require(
            pairs == {k[1] for k in checks if k[0] == s},
            f"S{source} eligibility mismatch in {s}",
        )
        changes = defaultdict(Counter)
        group = []
        for o in eligible:
            for r in o.omissions:
                k = s, o.pair, r["arm"], r["tag"]
                trials.add(k)
                expected = checks[k]
                require(
                    r["rank"] == int(expected["rank"])
                    and r["all_reads"] == int(expected["reads"]),
                    f"Rank mismatch for {k}",
                )
                changes[k][r["change"]] += 1
                t = state_change_at_025(r)
                changes[k][("025", t)] += 1
                if t:
                    endpoint25[k] = r["rank"]
                if r["change"]:
                    z = {
                        "panel": name,
                        "series": s,
                        "pair": o.pair,
                        "arm": r["arm"],
                        "tag": r["tag"],
                        "library": o.library,
                        "rank": r["rank"],
                        "local_rank": r["local_rank"],
                        "other_donors_rank": r["other_donors_rank"],
                        "change": "resolved" if r["change"] == 1 else "introduced",
                    }
                    for field in (
                        "count",
                        "exact_log2",
                        "before_log2",
                        "after_log2",
                        "min_abs_log2",
                        "abs_movement",
                        "min_pooled_gap",
                    ):
                        z[field] = r[field]
                    group.append(z)
        for k, b in changes.items():
            require(
                [b[1], b[-1]] == [int(checks[k][j]) for j in ("resolved", "new")],
                f"Event mismatch for {k}",
            )
            if source == 34:
                require(
                    [b["025", 1], b["025", -1]]
                    == [int(checks[k][j]) for j in ("resolved_025", "new_025")],
                    f"Threshold mismatch for {k}",
                )
        # Independent restricted run. Ranking uses the largest extra count within
        # each library, still requiring complete coverage here.
        _, quick = study(name, s, screen="local-top1")
        require(
            {(o.pair, o.library) for o in quick if o.complete and o.events}
            == {(x["pair"], x["library"]) for x in group},
            f"Local screen mismatch for {s}",
        )
        if pairs:
            for d in sorted(set(donors.values())):
                part = [x for x in group if donors[x["library"]] == d]
                top1 = [x for x in part if x["other_donors_rank"] == 1]
                top2 = [x for x in part if x["other_donors_rank"] <= 2]
                folds.append(
                    {
                        "panel": name,
                        "series": s,
                        "heldout_donor": d,
                        "eligible_pairs": len(pairs),
                        "heldout_libraries": list(donors.values()).count(d),
                        "affected_cells": count(part, by_cell),
                        "top1_cells": count(top1, by_cell),
                        "top2_cells": count(top2, by_cell),
                        "events": len(part),
                        "top2_events": len(top2),
                    }
                )
        order = {i: j for j, i in enumerate(donors)}
        group.sort(
            key=lambda x: (x["pair"], x["arm"] != "5p", x["rank"], order[x["library"]])
        )
        events.extend(group)
    require(trials == set(checks), f"S{source} candidate sets differ")
    screens = []
    for method, key, limit in [
        ("all", "rank", None),
        ("study_top1", "rank", 1),
        ("study_top2", "rank", 2),
        ("per_library_top1", "local_rank", 1),
        ("other_donors_top1", "other_donors_rank", 1),
        ("other_donors_top2", "other_donors_rank", 2),
    ]:
        subset = [x for x in events if limit is None or x[key] <= limit]
        screens.append(
            {
                "panel": name,
                "screen": method,
                "eligible_cells": cells,
                "candidate_trials": len(trials),
                "positive_trials": sum(int(r["reads"]) > 0 for r in checks.values()),
                "affected_cells": count(subset, by_cell),
                "trials_with_detected_event": count(subset, by_trial),
                "trial_library_events": len(subset),
            }
        )
    margins = []
    for label, include in (
        ("all", lambda n: True),
        ("top2", lambda n: n <= 2),
        ("extra", lambda n: n > 2),
    ):
        separate = {k for k, n in endpoint25.items() if include(n)}
        for threshold in (0, 0.05, 0.1, 0.25):
            part = [
                x
                for x in events
                if include(x["rank"]) and x["min_abs_log2"] >= threshold
            ]
            keys = {by_trial(x) for x in part}
            margins.append(
                {
                    "panel": name,
                    "group": label,
                    "margin_all_three": threshold,
                    "trials": len(keys),
                    "cells": count(part, by_cell),
                    "events": len(part),
                    "resolved": sum(x["change"] == "resolved" for x in part),
                    "introduced": sum(x["change"] == "introduced" for x in part),
                    "tie_events": sum(x["min_abs_log2"] == 0 for x in part),
                    "max_movement": max(
                        (x["abs_movement"] for x in part), default="NA"
                    ),
                    "n_trials_separate_endpoint025": len(separate),
                    "n_trials_shared_with_endpoint025": len(keys & separate),
                }
            )
    return screens, margins, events, folds


def coverage_tables(s, policy):
    scan, available = study("additional", s, policy)
    _, quick = study("additional", s, policy, "local-top1")
    require(
        {(o.pair, o.library) for o in quick if o.events}
        == {(o.pair, o.library) for o in available if o.events},
        f"Library screen failed for {s}",
    )
    if policy == "keep":
        (expected,) = [
            x for x in table(6) if x["series"] == s and x["min_reads"] == "10"
        ]
        require(
            [
                len(available),
                len({o.pair for o in available}),
                len({o.pair for o in available if o.complete}),
            ]
            == [
                int(expected[k])
                for k in ("passing_cells", "any_library_pairs", "complete_pairs")
            ],
            f"S6 coverage mismatch for {s}",
        )
    records = []
    misses = []
    for o in available:
        e = o.events
        study_ranks = [r["rank"] for r in e]
        held = [r["other_donors_rank"] for r in e]
        local = [r["local_rank"] for r in e]
        robust = [r["rank"] for r in e if r["min_abs_log2"] >= 0.1]
        records.append(
            {
                "shared": policy,
                "series": s,
                "pair": o.pair,
                "library": o.library,
                "in_complete_set": int(o.complete),
                "baseline_opposite": o.opposite,
                "affected": int(bool(e)),
                "events": len(e),
                "best_study_rank": min(study_ranks, default="NA"),
                "best_heldout_rank": min(held, default="NA"),
                "best_local_rank": min(local, default="NA"),
                "top2_hit": int(any(n <= 2 for n in study_ranks)),
                "heldout_top2_hit": int(any(n <= 2 for n in held)),
                "margin01_any": int(bool(robust)),
                "margin01_top2": int(any(n <= 2 for n in robust)),
                "max_abs_movement": max((r["abs_movement"] for r in e), default=0),
            }
        )
        if e and min(held) > 2:
            u, v, x, y = o.counts
            for r in sorted(o.omissions, key=lambda j: (j["arm"] != "5p", j["tag"])):
                misses.append(
                    {
                        "shared": policy,
                        "series": s,
                        "pair": o.pair,
                        "library": o.library,
                        "passing_libraries": o.passing_libraries,
                        "exact5": u,
                        "exact3": v,
                        "pool5": x,
                        "pool3": y,
                        "arm": r["arm"],
                        "sequence": r["tag"],
                        "length": len(r["tag"]),
                        "in_library": r["count"],
                        "in_other_donors": r["in_other_donors"],
                        "all_reads": r["all_reads"],
                        "after5": r["after5"],
                        "after3": r["after3"],
                    }
                )
    summaries = []
    for support, complete in (
        ("complete", True),
        ("additional", False),
        ("all_eligible", None),
    ):
        chosen = [
            (o, row)
            for o, row in zip(available, records, strict=True)
            if complete is None or o.complete == complete
        ]
        trials = {
            (o.pair, r["arm"], r["tag"], r["rank"]) for o, _ in chosen for r in o.events
        }

        def calc(field, selected=chosen):
            return sum(row[field] for _, row in selected) if selected else "NA"

        libraries = {o.library for o, _ in chosen}
        summaries.append(
            {
                "shared": policy,
                "series": s,
                "support": support,
                "pairs": len({o.pair for o, _ in chosen}),
                "observations": len(chosen),
                "donors_contributing": len({scan.donors[i] for i in libraries}),
                "distinct_libraries": len(libraries),
                "opposite": calc("baseline_opposite"),
                "affected": calc("affected"),
                "top2_hit": calc("top2_hit"),
                "heldout_top2_hit": calc("heldout_top2_hit"),
                "local_top1_hit": sum(row["best_local_rank"] == 1 for _, row in chosen)
                if chosen
                else "NA",
                "margin01_any": calc("margin01_any"),
                "margin01_top2": calc("margin01_top2"),
                "trials_changing_status": len(trials) if chosen else "NA",
                "top2_changing_status": sum(k[3] <= 2 for k in trials)
                if chosen
                else "NA",
                "events": calc("events"),
            }
        )
    return summaries, records, misses


def build(root):
    global ROOT, TABLES
    ROOT, TABLES = root, root / "tables"
    data = [[] for _ in OUTPUTS]
    for name in PANELS:
        for dest, values in zip(data[:4], complete_tables(name), strict=True):
            dest.extend(values)
    for policy in ("keep", "drop"):
        for s in SERIES:
            for dest, values in zip(data[4:], coverage_tables(s, policy), strict=True):
                dest.extend(values)
    require(
        {(x["series"], x["pair"], x["library"]) for x in data[-1]}
        == {("GSE199533", "hsa-miR-493", "GSM5974775")},
        "Unexpected held-out misses",
    )
    for name, rows in zip(OUTPUTS, data, strict=True):
        path = TABLES / (name + ".tsv")
        blob = encode(rows)
        path.write_bytes(blob)
