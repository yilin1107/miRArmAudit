"""Rebuild matched GSE57780 contrasts and sensitivities. Only GEO data are used."""

from statistics import mean
from math import isclose
from geo_groups import PublicStudy, table, encode, require


from geo_groups import opposite_signs

def calculate():
    study = PublicStudy("GSE57780")
    acc = {(r["group"], r["donor"]): r["sample"] for r in study.meta}
    donors = sorted({d for _, d in acc})
    require(len(acc) == 9 and len(donors) == 3, "Matched set")
    require(
        all(r["title"] == r["group"] + "-" + r["donor"] for r in study.meta),
        "Title mismatch",
    )
    rows = []
    for r in table(64):
        p, arm, tag = r["pair"], r["arm"], r["tag"]

        def contrast(d, rule):
            def ratio(g):
                s = acc[g, d]
                if rule == "revised":
                    return study.ratio(s, p, "pool", arm, tag)
                return study.ratio(s, p, rule)

            return ratio("TUMOR") - ratio("NORMAL")

        effects = {
            k: [contrast(d, h) for d in donors]
            for k, h in [
                ("exact", "archive"),
                ("pooled", "pool"),
                ("revised", "revised"),
            ]
        }
        for k, v in effects.items():
            require(isclose(mean(v), float(r[k]), abs_tol=1e-8), "S64 mismatch")
        for i, d in enumerate(donors):
            take = {k: v[i] for k, v in effects.items()}
            omit = {k: mean(v[:i] + v[i + 1 :]) for k, v in effects.items()}
            before = int(opposite_signs(omit["exact"], omit["pooled"]))
            after = int(opposite_signs(omit["exact"], omit["revised"]))
            rows.append(
                dict(
                    series=study.series,
                    pair=p,
                    arm=arm,
                    tag=tag,
                    rank6=r["rank6"],
                    block=d,
                    tumor=acc["TUMOR", d],
                    normal=acc["NORMAL", d],
                    **take,
                    **{"exclude_block_" + k: v for k, v in omit.items()},
                    exclude_block_reversal_before=before,
                    exclude_block_reversal_after=after,
                    exclude_block_changed=int(before != after),
                    full_changed=r["changes_call"],
                )
            )
    require(len(rows) == 1080, "S71 length")
    return encode(rows, ".10g")
