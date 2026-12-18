"""Table S66. Recompute coverage of other-donor rankings in public projections.

The test set is always the set of affected observations in the full scan.
Only the libraries supplying the rankings change. No protected inputs are used.
"""

from collections import defaultdict

from geo_screens import SERIES, require, study, table

SOURCES = ("all_other", "eligible_other")


def top_two(rows, counts, source, verify=False):
    """Coverage for a single arm. Tie bounds apply to positive counts only."""
    score = {r["tag"]: sum(counts[i][r["tag"]] for i in source) for r in rows}
    changes = {r["tag"] for r in rows if r["change"]}
    ordered = sorted(score, key=lambda k: (-score[k], k))
    if verify:
        ranks = {k: j for j, k in enumerate(ordered, 1)}
        require(
            all(
                r["in_other_donors"] == score[r["tag"]]
                and r["other_donors_rank"] == ranks[r["tag"]]
                for r in rows
            ),
            "Counts or rankings differ from local_screen",
        )

    # Never treat the absence of a source as an all-zero sequence ranking.
    positive = [k for k in ordered if score[k] > 0]
    best = max((score[k] for k in changes), default=0)
    # A change is unavoidable if at most one neutral tag can tie or beat
    # the best changing tag. It is possible when at most one tag beats it.
    return {
        "has_candidate": bool(positive),
        "fewer_than_two": len(positive) < 2,
        "hits_all_tags": bool(source and changes.intersection(ordered[:2])),
        "hits_positive": bool(changes.intersection(positive[:2])),
        "hits_min2reads": any(
            score[k] >= 2 for k in changes.intersection(positive[:2])
        ),
        "positive_boundary_tie": len(positive) > 2
        and score[positive[1]] == score[positive[2]],
        "hits_ties_min": best > 0
        and sum(score[k] >= best for k in score.keys() - changes) < 2,
        "hits_ties_max": best > 0 and sum(x > best for x in score.values()) < 2,
    }


def series_cells(panel, shared, series):
    audit, cells = study(panel, series, shared)
    donors = audit.donors
    passing = defaultdict(set)
    for cell in cells:
        passing[cell.pair].add(cell.library)
    if panel == "additional":
        expected = {
            (r["pair"], r["library"]): int(r["heldout_top2_hit"])
            for r in table(54)
            if r["series"] == series and r["shared"] == shared and int(r["affected"])
        }
    else:
        expected = {}
        for row in table(51):
            if row["series"] == series and row["panel"] == panel:
                key = (row["pair"], row["library"])
                expected[key] = max(
                    expected.get(key, 0), int(row["other_donors_rank"]) <= 2
                )

    data = []
    for cell in cells:
        if not cell.events or (panel == "original" and not cell.complete):
            continue
        who = {i for i in donors if donors[i] != donors[cell.library]}
        eligible = who & passing[cell.pair]
        key = (cell.pair, cell.library)
        require(who and key in expected, f"Unexpected donor or observation {key}")
        for mode, source in zip(SOURCES, (who, eligible), strict=True):
            by_arm = [
                top_two(
                    [r for r in cell.omissions if r["arm"] == arm],
                    audit.counts,
                    source,
                    mode == "all_other",
                )
                for arm in ("5p", "3p")
            ]
            tests = {k: any(z[k] for z in by_arm) for k in by_arm[0]}
            if mode == "all_other":
                require(
                    tests["hits_all_tags"] == expected.pop(key),
                    f"Mismatch with S51/S54 for {key}",
                )
            require(
                tests["hits_ties_min"]
                <= tests["hits_positive"]
                <= tests["hits_ties_max"],
                "Invalid tie range",
            )
            data.append(
                dict(
                    series=series,
                    pair=cell.pair,
                    library=cell.library,
                    source=mode,
                    no_source=not source,
                    **tests,
                )
            )
    require(not expected, f"Missing affected cells in {series}")
    return data


def summarize(panel, shared, data, series, source):
    subset = [
        r
        for r in data
        if r["source"] == source and (series == "ALL" or r["series"] == series)
    ]
    available = [r for r in subset if not r["no_source"]]
    rankable = [r for r in available if r["has_candidate"]]
    missed = [r for r in rankable if not r["hits_positive"]]
    if series == "ALL":
        truth = (
            {
                (r["series"], r["pair"], r["library"])
                for r in table(55)
                if r["shared"] == shared
            }
            if panel == "additional"
            else set()
        )
        require(
            {(r["series"], r["pair"], r["library"]) for r in missed} == truth,
            "Unexpected missed observations compared with S55",
        )
    return {
        "panel": panel,
        "shared": shared,
        "series": series,
        "test_support": "complete" if panel == "original" else "per_library",
        "source": source,
        "affected": len(subset),
        "no_source": len(subset) - len(available),
        "source_but_no_positive_tag": len(available) - len(rankable),
        "rankable": len(rankable),
        "fewer_than_two_on_either_arm": sum(x["fewer_than_two"] for x in rankable),
        "hits_all_tags": sum(x["hits_all_tags"] for x in available),
        "hits_positive": sum(x["hits_positive"] for x in rankable),
        "missed_positive": len(missed),
        "hits_min2reads": sum(x["hits_min2reads"] for x in rankable),
        "positive_boundary_ties": sum(x["positive_boundary_tie"] for x in rankable),
        "hits_ties_min": sum(x["hits_ties_min"] for x in rankable),
        "hits_ties_max": sum(x["hits_ties_max"] for x in rankable),
    }


def compute():
    rows = []
    for panel, shared in (
        ("original", "keep"),
        ("additional", "keep"),
        ("additional", "drop"),
    ):
        data = [r for s in SERIES for r in series_cells(panel, shared, s)]
        for series in (*SERIES, "ALL"):
            rows.extend(summarize(panel, shared, data, series, m) for m in SOURCES)
        expected = (
            [(99, 0, 99, 99)] * 2
            if panel == "original"
            else [(65, 0, 65, 64), (65, 6, 59, 58)]
        )
        result = [
            (r["affected"], r["no_source"], r["rankable"], r["hits_positive"])
            for r in rows[-2:]
        ]
        require(result == expected, f"Unexpected coverage for {panel}, {shared}")
    return rows
