"""Directional sensitivity for complete single-insert omission audits."""

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import mirarmaudit as m

TOL = 1e-10
FIELDS = (
    "pair arm removed rank first pooled revised delta changed_opposite "
    "full_low full_high top2_low top2_high"
).split()
RESULT = (
    "pair first pooled eligible_trials excluded_trials changed_trials "
    "top2_changed_trials low high low_delta high_delta low_driver high_driver "
    "top2_low top2_high top2_low_driver top2_high_driver lower_missed "
    "upper_missed peak_missed downward_01_missed upward_01_missed"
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


def intervals(baseline, trials):
    """baseline maps pair -> (first, pooled). Trials are
    (pair, arm, tag, rank in that arm, revised value or None if coverage lost).
    Rank every candidate *before* applying the eligibility check.
    """
    groups, ranks, seen = defaultdict(list), defaultdict(set), set()
    for p, arm, tag, k, z in trials:
        if p not in baseline or arm not in ("5p", "3p") or not tag:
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
    result, detail = [], []
    for p, (x, y) in sorted(baseline.items()):
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError("Nonfinite starting values")
        eligible = [(a, t, k, z) for a, t, k, z in sorted(groups[p]) if z is not None]
        all_values = [y] + [z for a, t, k, z in eligible]
        top = [y] + [z for a, t, k, z in eligible if k <= 2]
        lo, hi, left, right = min(all_values), max(all_values), min(top), max(top)

        def driver(value, short=False):
            if value == y:
                return "intact"
            return "|".join(
                f"{a}:{k}:{t}"
                for a, t, k, z in eligible
                if z == value and (not short or k <= 2)
            )

        changed = quick = 0
        before = m.comparison(x, y) == "opposite"
        for a, t, k, z in eligible:
            flip = int(before != (m.comparison(x, z) == "opposite"))
            changed += flip
            quick += flip * (k <= 2)
            flags = (z == lo, z == hi, k <= 2 and z == left, k <= 2 and z == right)
            detail.append(
                dict(
                    zip(
                        FIELDS,
                        (p, a, t, k, x, y, z, z - y, flip, *map(int, flags)),
                        strict=True,
                    )
                )
            )
        row = (
            p,
            x,
            y,
            len(eligible),
            len(groups[p]) - len(eligible),
            changed,
            quick,
            lo,
            hi,
            lo - y,
            hi - y,
            driver(lo),
            driver(hi),
            left,
            right,
            driver(left, True),
            driver(right, True),
            int(left - lo > TOL),
            int(hi - right > TOL),
            int(max(hi - y, y - lo) - max(right - y, y - left) > TOL),
            int(y - lo >= 0.10 and y - left < 0.10),
            int(hi - y >= 0.10 and right - y < 0.10),
        )
        result.append(dict(zip(RESULT, row, strict=True)))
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
        "top2_pairs_with_changed_status": sum(
            r["top2_changed_trials"] > 0 for r in result
        ),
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
                "top2_changed_trials",
                "peak_missed",
            )
        },
    }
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
            n: m.sha(audit / n) for n in ("effects.tsv", "variants.tsv", "run.json")
        },
    }
    return save(out, *intervals(baseline, trials), context)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(from_audit(args.audit, args.out), indent=2))


if __name__ == "__main__":
    main()
