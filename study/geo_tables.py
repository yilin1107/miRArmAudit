"""Library, pair and denominator checks on the exact and pooled public audits."""

from collections import defaultdict
from statistics import mean, median
from geo_groups import rows, encode, require


def build(root):
    pairs, subsets, checks = [], [], []
    for series in ("GSE118125", "GSE199533", "GSE57780"):
        base = root / "results" / series
        info = {
            r["sample"]: r["donor"]
            for r in rows(root / "external_a" / series / "metadata.tsv")
        }
        groups, rules = defaultdict(list), defaultdict(list)
        for r in rows(base / "within.tsv"):
            key = r["first"], r["second"]
            groups[(*key, r["pair"], r["changed"])].append(r)
            rules[key].append(r)
        for (a, b, p, k), block in sorted(groups.items()):
            shifts = [float(r["shift"]) for r in block]
            pairs.append(
                dict(
                    series=series,
                    first=a,
                    second=b,
                    pair=p,
                    changed=k,
                    n=len(block),
                    opposite=sum(r["dominance"] == "opposite" for r in block),
                    median_shift=median(shifts),
                    median_abs_shift=median(map(abs, shifts)),
                    min_shift=min(shifts),
                    max_shift=max(shifts),
                )
            )
        for (a, b), block in rules.items():
            for subset, cells in [
                ("all", block),
                ("changed", [r for r in block if r["changed"] == "1"]),
            ]:
                libs, donors = defaultdict(list), defaultdict(list)
                for r in cells:
                    libs[r["sample"]].append(abs(float(r["shift"])))
                    donors[info[r["sample"]]].append(int(r["dominance"] == "opposite"))
                subsets.append(
                    dict(
                        series=series,
                        first=a,
                        second=b,
                        subset=subset,
                        observations=len(cells),
                        pairs=len({r["pair"] for r in cells}),
                        opposite=sum(r["dominance"] == "opposite" for r in cells),
                        ties=sum(r["dominance"] == "tie" for r in cells),
                        median_library_median_abs_shift=median(
                            map(median, libs.values())
                        )
                        if libs
                        else "NA",
                        donor_equal_fraction_opposite=mean(map(mean, donors.values()))
                        if donors
                        else "NA",
                    )
                )
        trials = rows(base / "variants.tsv")
        libs = rows(base / "variant_libraries.tsv")
        counts = rows(base / "counts.tsv")
        calls = rules["archive", "pool"]
        opposite = [r for r in calls if r["dominance"] == "opposite"]
        require(
            len(libs) == len(info) * len(trials)
            and all(r["eligible_after"] == "1" for r in trials),
            "Unexpected loss of common support",
        )
        checks.append(
            dict(
                series=series,
                arm_counts=len(counts),
                trials=len(trials),
                trial_library_rows=len(libs),
                opposite=len(opposite),
                both_abs_ge_025=sum(
                    min(abs(float(r["log2_first"])), abs(float(r["log2_second"])))
                    >= 0.25
                    for r in opposite
                ),
                any_change=sum(int(r["resolved"]) + int(r["new"]) > 0 for r in trials),
                nonzero_reads=sum(int(r["reads"]) > 0 for r in trials),
            )
        )
    for file, data in [
        ("S2_pair_sensitivity", pairs),
        ("S3_rule_comparisons", subsets),
        ("S30_deletion_summary", checks),
    ]:
        (root / "tables" / (file + ".tsv")).write_bytes(encode(data, ".10g"))
