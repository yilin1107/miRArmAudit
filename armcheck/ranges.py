"""Compare abundance and fraction shortlists to all single omissions.
Report contrast endpoints, errors and observed values closest to zero."""

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import groupby
from pathlib import Path
from statistics import mean

import mirarmaudit as m

TOL = 1e-10
FIELDS = (
    "pair arm removed rank first pooled revised delta changed_opposite "
    "full_low full_high top2_low top2_high fraction_difference fraction top2 "
    "margin fraction_low fraction_high full_closest top2_closest fraction_closest"
).split()
RESULT = (
    "pair first pooled eligible_trials excluded_trials changed_trials "
    "top2_changed_trials low high low_delta high_delta low_driver high_driver "
    "top2_low top2_high top2_low_driver top2_high_driver lower_missed "
    "upper_missed peak_missed downward_01_missed upward_01_missed "
    "closest closest_abs closest_driver top2_trials top2_lower_error top2_upper_error "
    "top2_E top2_closest top2_closest_abs top2_closest_driver top2_closest_abs_missed "
    "fraction_trials fraction_changed_trials fraction_low fraction_high "
    "fraction_low_driver fraction_high_driver fraction_lower_error fraction_upper_error "
    "fraction_E fraction_closest fraction_closest_abs fraction_closest_driver "
    "fraction_closest_abs_missed fraction_downward_01_missed fraction_upward_01_missed"
).split()


def _read(source):
    with Path(source).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _write(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for r in rows:
            writer.writerow({key: m.val(value) for key, value in r.items()})


def fraction_scores(audit, info, rows):
    """Mean within-arm read fraction in group A minus group B.

    Use integer counts rather than rounded fraction columns. Validate each
    trial against the sample list and its total before selecting any list.
    """
    ga, gb = info["contrast"]
    samples = {}
    for r in m.tab(audit / "qc.tsv", "sample group"):
        if r["sample"] in samples or r["group"] not in (ga, gb):
            raise ValueError("Inconsistent sample or group in qc.tsv")
        samples[r["sample"]] = r["group"]
    if len(samples) != info["samples"] or set(samples.values()) != {ga, gb}:
        raise ValueError("Incomplete group membership")
    expected = {(r["pair"], r["arm"], r["removed"]): int(r["reads"]) for r in rows}
    if len(expected) != len(rows):
        raise ValueError("Repeated trial")
    v = info["variants"]
    columns = "first second pair arm removed sample group count arm_count"
    source = m.tab(audit / "variant_libraries.tsv", columns)
    scores = {}
    # Audit writes the per-library rows of each trial together.
    for key, records in groupby(source, lambda r: (r["pair"], r["arm"], r["removed"])):
        if key not in expected or key in scores:
            raise ValueError(
                "Unexpected or noncontiguous trial in variant_libraries.tsv"
            )
        values, reads = {}, 0
        for r in records:
            sample = r["sample"]
            c, n = int(r["count"]), int(r["arm_count"])
            if (
                (r["first"], r["second"]) != (v["first"], v["second"])
                or sample in values
                or samples.get(sample) != r["group"]
                or n < info["minimum"]
                or not 0 <= c <= n
            ):
                raise ValueError("Invalid library contribution")
            values[sample] = Fraction(c, n)
            reads += c
        if len(values) != len(samples) or reads != expected[key]:
            raise ValueError("Missing library or incorrect trial count")
        scores[key] = mean(f for i, f in values.items() if samples[i] == ga) - mean(
            f for i, f in values.items() if samples[i] == gb
        )
    if scores.keys() != expected.keys():
        raise ValueError("Incomplete library contributions")
    return scores


def _fraction_list(pair, trials, scores):
    """Select signed extremes per arm before checking omission eligibility."""
    selected = set()
    for arm in m.ARMS:
        tags = [t for a, t, k, z in sorted(trials, key=lambda r: r[2]) if a == arm]
        if not tags:
            continue

        def score(t, arm=arm):
            return scores[pair, arm, t]

        # min/max take the earliest abundance rank on ties. For a constant
        # score retain the first two available ranks; never repeat a tag.
        low, high = min(tags, key=score), max(tags, key=score)
        if low == high and len(tags) > 1:
            high = tags[1]
        selected.update(((arm, low), (arm, high)))
    return selected


def _limits(y, trials):
    """Use actual observed contrasts. For equal distances prefer the intact
    estimate, then the first trial in deterministic arm and sequence order.
    """
    values = [y] + [z for a, t, k, z in trials]

    def driver(value):
        if value == y:
            return "intact"
        return "|".join(f"{a}:{k}:{t}" for a, t, k, z in trials if z == value)

    low, high, closest = min(values), max(values), min(values, key=abs)
    return dict(
        low=low,
        high=high,
        low_driver=driver(low),
        high_driver=driver(high),
        closest=closest,
        closest_abs=abs(closest),
        closest_driver=driver(closest),
    )


def _errors(y, full, short):
    lo, hi = full["low"], full["high"]
    left, right = short["low"], short["high"]
    return dict(
        lower_error=left - lo,
        upper_error=hi - right,
        E=max(left - lo, hi - right),
        closest_abs_missed=int(short["closest_abs"] - full["closest_abs"] > TOL),
        downward_01_missed=int(y - lo >= 0.10 > y - left),
        upward_01_missed=int(hi - y >= 0.10 > right - y),
    )


def intervals(baseline, trials, scores=None):
    """baseline maps pair -> (first, pooled). Trials are
    (pair, arm, tag, rank in that arm, revised value or None if coverage lost).
    Scores map (pair, arm, tag) to exact differences in mean read fractions.
    With aggregate inputs lacking library counts, fraction fields are NA.
    """
    groups, ranks, seen = defaultdict(list), defaultdict(set), set()
    for p, arm, tag, k, z in trials:
        if p not in baseline or arm not in m.ARMS or not tag:
            raise ValueError("Invalid omission assignment")
        if k < 1 or k in ranks[p, arm] or (p, arm, tag) in seen:
            raise ValueError("Repeated trial or invalid rank")
        if z is not None and not math.isfinite(z):
            raise ValueError("Nonfinite group estimate")
        seen.add((p, arm, tag))
        ranks[p, arm].add(k)
        groups[p].append((arm, tag, k, z))
    if any(max(rr) != len(rr) for rr in ranks.values()):
        raise ValueError("Expected complete within-arm rankings")
    if scores is not None and (
        scores.keys() != seen or not all(map(math.isfinite, scores.values()))
    ):
        raise ValueError("Invalid fraction scores")
    result, detail = [], []
    for p, (x, y) in sorted(baseline.items()):
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError("Nonfinite starting values")
        chosen = _fraction_list(p, groups[p], scores) if scores is not None else None
        eligible = [r for r in sorted(groups[p]) if r[3] is not None]
        top = [r for r in eligible if r[2] <= 2]
        full = _limits(y, eligible)
        short = _limits(y, top)
        errors = _errors(y, full, short)
        row = dict.fromkeys(RESULT)
        row.update(
            pair=p,
            first=x,
            pooled=y,
            eligible_trials=len(eligible),
            excluded_trials=len(groups[p]) - len(eligible),
            changed_trials=0,
            top2_changed_trials=0,
            top2_trials=len(top),
            **full,
        )
        row.update(
            low_delta=full["low"] - y,
            high_delta=full["high"] - y,
            lower_missed=int(errors["lower_error"] > TOL),
            upper_missed=int(errors["upper_error"] > TOL),
            peak_missed=int(
                max(full["high"] - y, y - full["low"])
                - max(short["high"] - y, y - short["low"])
                > TOL
            ),
        )
        for k, value in {**short, **errors}.items():
            row[k if k.endswith("_01_missed") else "top2_" + k] = value
        if chosen is not None:
            selected = [r for r in eligible if r[:2] in chosen]
            frac = _limits(y, selected)
            row.update(fraction_trials=len(selected), fraction_changed_trials=0)
            for k, value in {**frac, **_errors(y, full, frac)}.items():
                row["fraction_" + k] = value
        before = m.comparison(x, y) == "opposite"
        for a, t, k, z in eligible:
            flip = int(before != (m.comparison(x, z) == "opposite"))
            row["changed_trials"] += flip
            row["top2_changed_trials"] += flip * (k <= 2)
            trial = dict.fromkeys(FIELDS)
            trial.update(
                pair=p,
                arm=a,
                removed=t,
                rank=k,
                first=x,
                pooled=y,
                revised=z,
                delta=z - y,
                changed_opposite=flip,
                top2=int(k <= 2),
                margin=min(abs(x), abs(y), abs(z)),
            )
            scopes = [("full", full, True), ("top2", short, k <= 2)]
            if chosen is not None:
                included = (a, t) in chosen
                row["fraction_changed_trials"] += flip * included
                trial.update(
                    fraction=int(included), fraction_difference=float(scores[p, a, t])
                )
                scopes.append(("fraction", frac, included))
            for prefix, limits, include in scopes:
                trial[prefix + "_low"] = int(include and z == limits["low"])
                trial[prefix + "_high"] = int(include and z == limits["high"])
                trial[prefix + "_closest"] = int(
                    include and abs(z) == limits["closest_abs"]
                )
            detail.append(trial)
        result.append(row)
    return result, detail


def save(out, result, detail, context=None):
    out = Path(out)
    if out.exists() and any(out.iterdir()):
        raise ValueError("Use a fresh range directory")
    out.mkdir(exist_ok=True, parents=True)
    _write(out / "ranges.tsv", RESULT, result)
    _write(out / "trials.tsv", FIELDS, detail)
    summary = {
        "version": m.VERSION,
        "source": context or {},
        "pairs": len(result),
        "pairs_with_changed_status": sum(r["changed_trials"] > 0 for r in result),
        "pairs_with_missed_endpoint": sum(
            bool(r["lower_missed"] or r["upper_missed"]) for r in result
        ),
        "pairs_with_missed_direction_at_01": sum(
            bool(r["downward_01_missed"] or r["upward_01_missed"]) for r in result
        ),
        **{
            k: sum(r[k] for r in result)
            for k in (
                "eligible_trials",
                "excluded_trials",
                "changed_trials",
                "peak_missed",
            )
        },
    }
    summary.update(sign_tolerance=m.SIGN_TOL, endpoint_tolerance=TOL)
    for name in ("top2", "fraction"):
        if name == "fraction" and any(r["fraction_trials"] is None for r in result):
            continue
        summary[name + "_pairs_with_changed_status"] = sum(
            r[name + "_changed_trials"] > 0 for r in result
        )
        summary[name + "_pairs_with_missed_endpoint"] = sum(
            r[name + "_E"] > TOL for r in result
        )
        summary[name + "_max_E"] = max((r[name + "_E"] for r in result), default=None)
        for suffix in ("trials", "changed_trials", "closest_abs_missed"):
            field = name + "_" + suffix
            summary[field] = sum(r[field] for r in result)
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def from_audit(audit, out):
    """Read a completed mirarmaudit --variants X Y --contrast A B directory."""
    audit = Path(audit)
    info = json.loads((audit / "run.json").read_text(encoding="utf8"))
    if not info.get("contrast") or not info.get("variants"):
        raise ValueError("Audit needs both --variants and --contrast")
    v = info["variants"]
    labels = v["first"], v["second"]
    effects = defaultdict(dict)
    for r in _read(audit / "effects.tsv"):
        if r["rule"] not in labels or r["eligible"] != "1":
            continue
        if [r["group_a"], r["group_b"]] != info["contrast"] or r["rule"] in effects[
            r["pair"]
        ]:
            raise ValueError("Inconsistent effects")
        effects[r["pair"]][r["rule"]] = float(r["difference"])
    baseline = {
        p: tuple(d[key] for key in labels) for p, d in effects.items() if len(d) == 2
    }
    rows = _read(audit / "variants.tsv")
    if len(rows) != v["trials"] or len(baseline) != v["common_pairs"]:
        raise ValueError("Audit incomplete")
    ranked = Counter()
    trials = []
    for r in sorted(rows, key=lambda r: (-int(r["reads"]), r["removed"])):
        p, a = r["pair"], r["arm"]
        if (
            (r["first"], r["second"]) != labels
            or [r["group_a"], r["group_b"]] != info["contrast"]
            or (float(r["effect_first"]), float(r["effect_before"])) != baseline.get(p)
            or r["eligible_after"] not in ("0", "1")
        ):
            raise ValueError("Mismatched trial")
        ranked[p, a] += 1
        z = float(r["effect_after"]) if r["eligible_after"] == "1" else None
        trials.append((p, a, r["removed"], ranked[p, a], z))
    if sum(z[-1] is None for z in trials) != v["coverage_lost"]:
        raise ValueError("Coverage accounting mismatch")
    context = {
        "rules": labels,
        "contrast": info["contrast"],
        "sha256": {
            n: m.sha(audit / n)
            for n in (
                "effects.tsv",
                "variants.tsv",
                "run.json",
                "qc.tsv",
                "variant_libraries.tsv",
            )
        },
    }
    scores = fraction_scores(audit, info, rows)
    return save(out, *intervals(baseline, trials, scores), context)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=m.VERSION)
    parser.add_argument(
        "--audit",
        required=True,
        type=Path,
        help="Complete mirarmaudit output with --variants and --contrast",
    )
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        print(json.dumps(from_audit(args.audit, args.out), indent=2))
    except (ValueError, OSError, KeyError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
