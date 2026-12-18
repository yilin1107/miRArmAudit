"""Rebuild public supplementary Tables S60–S65 from the frozen count projections.

GSE118125 compares five protocols within each donor and draw. GSE57780
compares primary tumor and normal thyroid within each patient. Both analyses
are descriptive and post hoc. The same public cohorts also informed Figures 4–6.
No download is required.
"""

import csv
import io
from collections import Counter, defaultdict
from itertools import combinations
from math import log2
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parent
TABLES = ROOT / "tables"
OUTPUTS = (
    "S60_plasma_counts",
    "S61_plasma_blocks",
    "S62_plasma_summary",
    "S63_plasma_shift_by_kit",
    "S64_thyroid_events",
    "S65_thyroid_summary",
)
ARMS = ("5p", "3p")
RULES = ("archive", "pool")
SCOPES = {
    "all_5": ("mCT", "mNF", "mQ", "M_NF", "M_Q"),
    "miRNeasy_NF_Q": ("mNF", "mQ"),
    "MagnaZol_NF_Q": ("M_NF", "M_Q"),
}


def opposite_signs(a, b):
    return min(abs(a), abs(b)) >= 1e-12 and a * b < 0


def require(test, message):
    if not test:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def table(number):
    (path,) = TABLES.glob(f"S{number}_*.tsv")
    return rows(path)


def encode(records, precision):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(
        out, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    for row in records:
        writer.writerow(
            {
                k: format(v, precision) if isinstance(v, float) else v
                for k, v in row.items()
            }
        )
    return out.getvalue().encode("utf-8")


class PublicStudy:
    """Count both definitions on the original 72 pairs. Keep common support."""

    def __init__(self, series):
        self.series = series
        self.meta = rows(ROOT / "external_a" / series / "metadata.tsv")
        directory = ROOT / "projection" / series
        groups = {r["sample"]: r["group"] for r in self.meta}
        require(len(groups) == len(self.meta), "Duplicate sample in metadata")
        self.counts = {}
        for item in rows(directory / "manifest.tsv"):
            sample = item["sample"]
            require(
                sample not in self.counts and groups[sample] == item["group"],
                "Manifest error",
            )
            counts = Counter()
            for row in rows(directory / item["path"]):
                tag = row["sequence"]
                require(
                    tag not in counts and int(row["count"]) >= 0,
                    "Invalid projected count",
                )
                counts[tag] = int(row["count"])
            self.counts[sample] = counts
        require(set(groups) == set(self.counts), "Incomplete series")
        targets = defaultdict(set)
        for r in rows(ROOT / "armcheck/data/panel.tsv"):
            targets[r["pair"], r["arm"], r["rule"]].add(r["sequence"])
        self.tags = dict(targets)
        names = sorted({k[0] for k in targets})
        require(len(names) == 72, "Expected original panel")
        for p in names:
            for a in ARMS:
                require(
                    len(targets[p, a, "archive"]) == 1
                    and targets[p, a, "archive"] <= targets[p, a, "pool"],
                    "Reference must be included in pool",
                )
        self.total = {
            (s, p, a, r): sum(counts[tag] for tag in targets[p, a, r])
            for s, counts in self.counts.items()
            for p in names
            for a in ARMS
            for r in RULES
        }
        self.pairs = [
            p
            for p in names
            if all(
                self.total[s, p, a, r] >= 10
                for s in self.counts
                for a in ARMS
                for r in RULES
            )
        ]

    def ratio(self, sample, pair, rule, arm=None, tag=None):
        a, b = [
            self.total[sample, pair, h, rule]
            - (self.counts[sample][tag] if h == arm else 0)
            for h in ARMS
        ]
        require(min(a, b) >= 10, "An omission lost coverage")
        return log2(a / b)


def summarize_draws(pair, rule, values, blocks):
    """Count mixed signs among protocols separately from agreement with archive."""
    detail, summary = [], []
    for scope, protocols in SCOPES.items():
        scores = []
        for (donor, visit), samples in sorted(blocks.items()):
            v = [values[samples[h]][rule] for h in protocols]
            exact = [values[samples[h]]["archive"] for h in protocols]
            lo, hi = min(v), max(v)
            scores.append(
                {
                    "pair": pair,
                    "rule": rule,
                    "scope": scope,
                    "donor": donor,
                    "visit": visit,
                    "protocols": len(v),
                    "opposite_to_archive": sum(
                        opposite_signs(a, b) for a, b in zip(v, exact, strict=True)
                    ),
                    "any_opposite": int(lo < 0 < hi),
                    "mixed_including_ties": int(
                        len({(x > 0) - (x < 0) for x in v}) > 1
                    ),
                    "tied": sum(x == 0 for x in v),
                    "min_log2": lo,
                    "max_log2": hi,
                    "spread": hi - lo,
                    "opposing_comparisons": sum(
                        opposite_signs(a, b) for a, b in combinations(v, 2)
                    ),
                }
            )
        detail.extend(scores)

        def total(field, scores=scores):
            return sum(s[field] for s in scores)

        def margin(c, scores=scores):
            return sum(r["min_log2"] <= -c and r["max_log2"] >= c for r in scores)

        summary.append(
            {
                "pair": pair,
                "rule": rule,
                "scope": scope,
                "donor_visits": len(scores),
                "libraries": total("protocols"),
                "opposite_to_archive": total("opposite_to_archive"),
                "visits_opposite": total("any_opposite"),
                "visits_margin01": margin(0.10),
                "visits_margin025": margin(0.25),
                "visits_differ_with_ties": total("mixed_including_ties"),
                "tied": total("tied"),
                "opposing_comparisons": total("opposing_comparisons"),
                "comparisons": len(scores) * len(protocols) * (len(protocols) - 1) // 2,
                "median_spread": median(t["spread"] for t in scores),
            }
        )
    return detail, summary


def plasma():
    study = PublicStudy("GSE118125")
    blocks = defaultdict(dict)
    for r in study.meta:
        blocks[r["donor"], r["timepoint"]][r["group"]] = r["sample"]
    require(
        len(study.meta) == 30
        and len(study.pairs) == 3
        and len(blocks) == 6
        and all(set(m) == set(SCOPES["all_5"]) for m in blocks.values()),
        "Unexpected plasma design",
    )
    data4 = {(x["pair"], x["donor"], x["timepoint"], x["group"]): x for x in table(4)}
    require(len(data4) == 90, "Unexpected S4 row count")
    trials = [r for r in table(29) if r["series"] == study.series]
    selected = max(trials, key=lambda r: int(r["reduction"]))
    require(
        sum(r["reduction"] == selected["reduction"] for r in trials) == 1,
        "Nonunique omission",
    )
    tag = selected["removed"]
    focus = selected["pair"]
    require(
        (focus, selected["arm"], len(tag)) == ("hsa-let-7d", "5p", 20)
        and tag in study.tags[focus, "5p", "pool"] - study.tags[focus, "5p", "archive"],
        "Check S29 selection",
    )
    raw, detail, summary, shifts = [], [], [], []
    for p in study.pairs:
        values = {}
        for (donor, visit), samples in sorted(blocks.items()):
            for protocol, s in sorted(samples.items()):
                v = {rule: study.ratio(s, p, rule) for rule in RULES}
                ref = data4[p, donor, visit, protocol]
                require(
                    abs(v["archive"] - float(ref["log2_first"])) < 1e-7
                    and abs(v["pool"] - float(ref["log2_second"])) < 1e-7,
                    "S4 mismatch",
                )
                if p == focus:
                    v["pool_without_20nt"] = study.ratio(s, p, "pool", "5p", tag)
                values[s] = v
                raw.append(
                    {
                        "pair": p,
                        "donor": donor,
                        "visit": visit,
                        "protocol": protocol,
                        "library": s,
                        "archive_5": study.total[s, p, "5p", "archive"],
                        "archive_3": study.total[s, p, "3p", "archive"],
                        "pool_5": study.total[s, p, "5p", "pool"],
                        "pool_3": study.total[s, p, "3p", "pool"],
                        "omitted_5": study.counts[s][tag] if p == focus else 0,
                        "archive_log2": v["archive"],
                        "pool_log2": v["pool"],
                        "omitted_log2": v.get("pool_without_20nt", "NA"),
                    }
                )
        if p == focus:
            before = {s for s, v in values.items() if opposite_signs(v["archive"], v["pool"])}
            after = {
                s
                for s, v in values.items()
                if opposite_signs(v["archive"], v["pool_without_20nt"])
            }
            require(
                [len(before), len(after), len(before - after), len(after - before)]
                == [int(selected[k]) for k in ("before", "after", "resolved", "new")],
                "S29 disagreement mismatch",
            )
        for rule in (*RULES, "pool_without_20nt") if p == focus else RULES:
            draws, stats = summarize_draws(p, rule, values, blocks)
            detail.extend(draws)
            summary.extend(stats)
        # Restrict to matched extraction and 5 microlitre input. Cleanup can differ.
        shift = {k: v["pool"] - v["archive"] for k, v in values.items()}
        for nf, q in (SCOPES["miRNeasy_NF_Q"], SCOPES["MagnaZol_NF_Q"]):
            d = [shift[m[q]] - shift[m[nf]] for m in blocks.values()]
            shifts.append(
                {
                    "pair": p,
                    "comparison": q + " minus " + nf,
                    "n_blocks": len(d),
                    "higher_in_Q": sum(w > 0 for w in d),
                    "min_delta": min(d),
                    "median_delta": median(d),
                    "max_delta": max(d),
                }
            )
    return raw, detail, summary, shifts


def thyroid():
    """Pair each primary tumor with its own normal sample. Nodal samples only
    enter the all-nine coverage criterion and the alternative all-nine ranking.
    """
    study = PublicStudy("GSE57780")
    meta = {(r["group"], r["donor"]): r["sample"] for r in study.meta}
    donors = sorted({d for a, d in meta})
    six = [meta[a, d] for a in ("TUMOR", "NORMAL") for d in donors]
    require(
        len(meta) == 9
        and len(donors) == 3
        and all(("META", d) in meta for d in donors)
        and len(study.pairs) == 30,
        "Unexpected thyroid design",
    )
    frozen = {
        (r["pair"], r["arm"], r["removed"]): r
        for r in table(34)
        if r["series"] == study.series
    }

    def effect(p, rule, arm=None, tag=None):
        def ratio(group, d):
            return study.ratio(meta[group, d], p, rule, arm, tag)

        return mean(ratio("TUMOR", d) - ratio("NORMAL", d) for d in donors)

    def counts(tags, samples):
        return {tag: sum(study.counts[s][tag] for s in samples) for tag in tags}

    def ranks(totals):
        return sorted(totals, key=lambda tag: (-totals[tag], tag))

    records = []
    for p in study.pairs:
        x, y = effect(p, "archive"), effect(p, "pool")
        for arm in ARMS:
            tags = study.tags[p, arm, "pool"] - study.tags[p, arm, "archive"]

            n6, n9 = counts(tags, six), counts(tags, study.counts)
            all9 = ranks(n9)
            for i, t in enumerate(ranks(n6), 1):
                ref = frozen[p, arm, t]
                r9 = all9.index(t) + 1
                require(
                    int(ref["rank"]) == r9 and int(ref["reads"]) == n9[t],
                    "S34 mismatch",
                )
                z = effect(p, "pool", arm, t)
                records.append(
                    {
                        "pair": p,
                        "arm": arm,
                        "tag": t,
                        "rank6": i,
                        "rank9": r9,
                        "reads6": n6[t],
                        "exact": x,
                        "pooled": y,
                        "revised": z,
                        "abs_shift": abs(z - y),
                        "reversal_before": int(opposite_signs(x, y)),
                        "reversal_after": int(opposite_signs(x, z)),
                        "changes_call": int((opposite_signs(x, y)) != (opposite_signs(x, z))),
                        "margin": min(abs(x), abs(y), abs(z)),
                    }
                )
    require(len(records) == len(frozen) == 360, "Missing thyroid trials")
    summary = []
    for rank in ("rank6", "rank9"):
        for k in (1, 2, None):
            sub = [r for r in records if k is None or r[rank] <= k]
            changes = [r for r in sub if r["changes_call"]]

            def biggest(data, p):
                return max(r["abs_shift"] for r in data if r["pair"] == p)

            gaps = {p: biggest(records, p) - biggest(sub, p) for p in study.pairs}
            summary.append(
                {
                    "rank_source": rank,
                    "top": k if k else "all",
                    "pairs": len(study.pairs),
                    "trials": len(sub),
                    "nonzero": sum(x["reads6"] > 0 for x in sub),
                    "initially_reversed": len(
                        {r["pair"] for r in sub if r["reversal_before"]}
                    ),
                    "affected_pairs": len({r["pair"] for r in changes}),
                    "events": len(changes),
                    "events_min01": sum(r["margin"] >= 0.1 for r in changes),
                    "max_captured": sum(g < 1e-10 for g in gaps.values()),
                    "max_missed_gap": max(gaps.values()),
                    "events_abs_shift_ge01": sum(r["abs_shift"] >= 0.1 for r in sub),
                }
            )
    return records, summary


def build(root):
    global ROOT, TABLES
    ROOT, TABLES = root, root / "tables"
    datasets = (*plasma(), *thyroid())
    for i, (name, data) in enumerate(zip(OUTPUTS, datasets, strict=True)):
        blob = encode(data, ".9g" if i < 4 else ".10g")
        (TABLES / (name + ".tsv")).write_bytes(blob)
