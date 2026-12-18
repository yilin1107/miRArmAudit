"""Sensitivity to sample sets, local support, study ranking and group movement."""

from statistics import mean

import geo_groups as g
from geo_screens import SERIES
from geo_ranges import unpack
from local_screen import Screen


from geo_groups import opposite_signs

def screen(root, series, panel, shared="allow", minimum=10, exclude=False):
    old = panel == "original"
    path = root / ("armcheck/data/panel.tsv" if old else "custom/targets/panel.tsv")
    manifest = (
        root
        / (f"projection/{series}" if old else f"custom/{series}/projection")
        / "manifest.tsv"
    )
    sc = Screen(
        path,
        manifest,
        ("archive" if old else "miRBase", "pool"),
        donors=root / "external_a" / series / "metadata.tsv",
        minimum=minimum,
        shared=shared,
    )
    if exclude:
        s = "GSM5974774"
        g.require(series == "GSE199533" and sc.donors[s] == "5", "Unexpected exclusion")
        # observations() calculates support, totals and ranks lazily from these maps.
        del sc.counts[s]
        del sc.donors[s]
    return sc, [o for o in sc.observations() if o.status == "ok"]


def eligibility(root):
    for panel in ("original", "additional"):
        for series in SERIES:
            for drop in [False, True] if series == "GSE199533" else [False]:
                sc, cells = screen(root, series, panel, exclude=drop)
                for scope in ("common", "local"):
                    a = [o for o in cells if o.complete or scope == "local"]

                    def trials(flag):
                        return len(
                            {
                                (o.pair, r["arm"], r["tag"])
                                for o in a
                                for r in o.events
                                if flag(r)
                            }
                        )

                    def detected(flag):
                        return sum(any(flag(r) for r in o.events) for o in a)

                    miss = sorted(
                        o.pair
                        for o in a
                        if o.events
                        and not any(r["other_donors_rank"] <= 2 for r in o.events)
                    )
                    pairs = sorted({o.pair for o in a})
                    yield dict(
                        panel=panel,
                        series=series,
                        design="exclude5" if drop else "deposited",
                        n=len(sc.counts),
                        scope=scope,
                        pairs=len(pairs),
                        eligible=len(a),
                        opposite=sum(o.opposite for o in a),
                        affected=sum(bool(o.events) for o in a),
                        events=sum(len(o.events) for o in a),
                        influential=trials(lambda r: True),
                        top2trials=trials(lambda r: r["rank"] <= 2),
                        top1local=trials(lambda r: r["local_rank"] == 1),
                        top2affected=detected(lambda r: r["rank"] <= 2),
                        local_affected=detected(lambda r: r["local_rank"] == 1),
                        missed_heldout=",".join(miss),
                        extra_at_01=trials(
                            lambda r: r["rank"] > 2 and r["min_abs_log2"] >= 0.1
                        ),
                        common_names=",".join(pairs) if scope == "common" else "",
                    )


def additional_hits(root):
    series = "GSE118125"
    for shared in ("allow", "drop"):
        for cutoff in (10, 25):
            _, cells = screen(root, series, "original", shared, cutoff)
            for o in cells:
                for r in o.events:
                    if r["rank"] <= 2 or r["min_abs_log2"] < 0.10:
                        continue
                    a, b, x, y = o.counts
                    yield dict(
                        series=series,
                        shared=shared,
                        cutoff=cutoff,
                        pair=o.pair,
                        library=o.library,
                        arm=r["arm"],
                        length=len(r["tag"]),
                        count=r["count"],
                        rank=r["rank"],
                        local_rank=r["local_rank"],
                        exact=r["exact_log2"],
                        pool=r["before_log2"],
                        after=r["after_log2"],
                        other_event_top2=any(z["rank"] <= 2 for z in o.events),
                        tag=r["tag"],
                        passing_libraries=o.passing_libraries,
                        count5=a,
                        count3=b,
                        pool5=x,
                        pool3=y,
                    )


def thyroid():
    study = g.PublicStudy("GSE57780")
    meta = {(r["group"], r["donor"]): r["sample"] for r in study.meta}
    blocks = [
        (meta["TUMOR", d], meta["NORMAL", d]) for d in sorted({d for a, d in meta})
    ]
    six = [s for b in blocks for s in b]
    summaries, expanded, ranges = [], [], []
    for n in (9, 6):
        required = study.counts if n == 9 else six
        pairs = [
            p
            for p in sorted({r[0] for r in study.tags})
            if all(
                study.total[s, p, a, k] >= 10
                for s in required
                for a in g.ARMS
                for k in g.RULES
            )
        ]
        data, shifts = [], []
        for p in pairs:

            def effects(rule, arm=None, tag=None):
                return [
                    study.ratio(t, p, rule, arm, tag)
                    - study.ratio(c, p, rule, arm, tag)
                    for t, c in blocks
                ]

            xx, yy = effects("archive"), effects("pool")
            x, y = mean(xx), mean(yy)
            shifts.append(abs(x - y))
            for arm in g.ARMS:
                tags = study.tags[p, arm, "pool"] - study.tags[p, arm, "archive"]

                def ranked(samples):
                    totals = {
                        tag: sum(study.counts[s][tag] for s in samples) for tag in tags
                    }
                    return sorted(tags, key=lambda tag: (-totals[tag], tag)), totals

                order, totals = ranked(six)
                all9, _ = ranked(study.counts)
                for rank, tag in enumerate(order, 1):
                    zz = effects("pool", arm, tag)
                    z = mean(zz)
                    stable = 0
                    for k in range(len(blocks)):
                        a, b, c = (mean(v[:k] + v[k + 1 :]) for v in (xx, yy, zz))
                        stable += int((opposite_signs(a, b)) != (opposite_signs(a, c)))
                    data.append(
                        dict(
                            pair=p,
                            arm=arm,
                            tag=tag,
                            rank6=rank,
                            rank9=all9.index(tag) + 1,
                            reads6=totals[tag],
                            exact=x,
                            pooled=y,
                            revised=z,
                            abs_shift=abs(z - y),
                            reversal_before=int(opposite_signs(x, y)),
                            reversal_after=int(opposite_signs(x, z)),
                            changes_call=int((opposite_signs(x, y)) != (opposite_signs(x, z))),
                            margin=min(abs(x), abs(y), abs(z)),
                            loo_changes=stable,
                        )
                    )
        if n == 9:
            frozen = g.table(64)
            g.require(len(frozen) == len(data), "S64 length")
            for r, q in zip(data, frozen):
                g.require(
                    all(
                        r[k] == v
                        if isinstance(r[k], str)
                        else abs(r[k] - float(v)) < 1e-8
                        for k, v in q.items()
                    ),
                    "S64 and paired calculation disagree",
                )
        else:
            expanded = data
        intervals, _ = unpack(data)
        # Aggregate input has no per-library shares. Do not emit empty fraction fields.
        ranges.extend(dict(required=n, **{k:v for k,v in r.items() if v is not None}) for r in intervals)
        changes = [r for r in data if r["changes_call"]]
        summaries.append(
            dict(
                required=n,
                pairs=len(pairs),
                mean_absolute=mean(shifts),
                initial=len({r["pair"] for r in data if r["reversal_before"]}),
                affected=len({r["pair"] for r in changes}),
                trials=len(changes),
                top2_pairs=len({r["pair"] for r in changes if r["rank6"] <= 2}),
                top2_trials=sum(r["rank6"] <= 2 for r in changes),
                top2_peaks=sum(not r["peak_missed"] for r in intervals),
                margin01=sum(r["margin"] >= 0.1 for r in changes),
                stable_all=sum(r["loo_changes"] == 3 for r in changes),
                added=",".join(sorted(set(pairs) - set(study.pairs))),
                all_trials=len(data),
                nonzero=sum(r["reads6"] > 0 for r in data),
                top2_candidates=sum(r["rank6"] <= 2 for r in data),
                missed_endpoint=sum(
                    bool(r["lower_missed"] or r["upper_missed"]) for r in intervals
                ),
                missed_direction01=sum(
                    bool(r["downward_01_missed"] or r["upward_01_missed"])
                    for r in intervals
                ),
            )
        )
    return summaries, expanded, ranges


def build(root):
    g.ROOT, g.TABLES = root, root / "tables"
    eligible = list(eligibility(root))
    for label, total in (
        ("deposited", [412, 86, 99, 50, 30]),
        ("exclude5", [480, 97, 107, 55, 33]),
    ):
        subset = [
            r
            for r in eligible
            if r["panel"] == "original"
            and r["scope"] == "common"
            and (r["series"] != "GSE199533" or r["design"] == label)
        ]
        g.require(
            [
                sum(r[k] for r in subset)
                for k in (
                    "eligible",
                    "opposite",
                    "affected",
                    "influential",
                    "top1local",
                )
            ]
            == total,
            "Unexpected joint eligibility",
        )
    extra = list(additional_hits(root))
    g.require(
        len(extra) == 4
        and all(
            r["pair"] == "hsa-miR-144" and r["library"] == "GSM3318927" for r in extra
        ),
        "Unexpected additional plasma observations",
    )
    qc, events, directions = thyroid()
    g.require(
        [(r["pairs"], r["trials"]) for r in qc] == [(30, 10), (34, 11)],
        "Unexpected thyroid events",
    )
    for name, data in (
        ("S77_geo_eligibility", eligible),
        ("S78_miR144", extra),
        ("S79_thyroid_eligibility", qc),
        ("S80_thyroid_omissions", events),
        ("S82_thyroid_ranges", directions),
    ):
        (g.TABLES / (name + ".tsv")).write_bytes(g.encode(data, ".12g"))
