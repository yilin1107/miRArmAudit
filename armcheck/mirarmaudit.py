"""miRArmAudit: measure how paired mature definitions change arm ratios."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import html
import json
import math
import platform
import sys
import re
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean, median

VERSION = "0.6.0"
SIGN_TOL = 1e-12
ARMS = ("5p", "3p")
LABEL = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.:+-]*$")


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def tab(path, keys):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if (
            not reader.fieldnames
            or not set(keys.split()) <= set(reader.fieldnames)
            or len(set(reader.fieldnames)) != len(reader.fieldnames)
        ):
            raise ValueError(f"{path.name}: expected unique headers including {keys}")
        for i, r in enumerate(reader, 2):
            if None in r or None in r.values() or any(not r[k] for k in keys.split()):
                raise ValueError(f"{path.name}:{i} incomplete or extra fields")
            yield r


def label(x):
    if not LABEL.fullmatch(x):
        raise ValueError(f"Invalid identifier {x!r}")
    return x


def reference(path):
    refs = defaultdict(set)
    for r in tab(path, "rule pair arm sequence"):
        k = label(r["rule"]), label(r["pair"]), r["arm"]
        s = r["sequence"].upper().replace("U", "T")
        if k[2] not in ARMS or not re.fullmatch("[ACGT]+", s) or s in refs[k]:
            raise ValueError(f"Invalid arm, sequence or duplicate assignment: {k}")
        refs[k].add(s)
    if not refs:
        raise ValueError("Empty reference")
    owners = defaultdict(set)
    for k, seqs in refs.items():
        for s in seqs:
            owners[k[0], s].add(k[1:])
    shared = {k for k, v in owners.items() if len(v) > 1}
    return dict(refs), shared


def records(path, fmt):
    """Yield one (insert, multiplicity) at a time. No local alignment or trimming."""
    with (gzip.open if path.suffix.lower() == ".gz" else open)(
        path, "rt", encoding="utf-8-sig", newline=""
    ) as f:
        if fmt == "auto":
            name = path.name.lower().removesuffix(".gz")
            fmt = "fastq" if name.endswith((".fastq", ".fq")) else "tsv"
        if fmt == "fastq":
            for i, header in enumerate(f, 1):
                s = f.readline().rstrip("\r\n")
                plus = f.readline()
                q = f.readline().rstrip("\r\n")
                if (
                    not header.startswith("@")
                    or not plus.startswith("+")
                    or len(s) != len(q)
                    or not s
                ):
                    raise ValueError(f"{path.name} invalid FASTQ record {i}")
                yield s, 1
        elif fmt == "tsv":
            t = csv.DictReader(f, delimiter="\t")
            if (
                not t.fieldnames
                or set(t.fieldnames) != {"sequence", "count"}
                or len(t.fieldnames) != 2
            ):
                raise ValueError("TSV requires sequence and count headers")
            for i, r in enumerate(t, 2):
                if (
                    None in r
                    or None in r.values()
                    or not r["count"].isascii()
                    or not r["count"].isdigit()
                ):
                    raise ValueError(f"{path.name}:{i} invalid count row")
                yield r["sequence"], int(r["count"])
        elif fmt == "bgi":
            for i, line in enumerate(f, 1):
                n, count, s = line.split()
                if len(s) != int(n) or not count.isdigit():
                    raise ValueError(f"{path.name}:{i} invalid tag")
                yield s, int(count)
        else:
            raise ValueError("Unknown format")


def quantify(path, targets, fmt):
    c = Counter()
    total = ambig = 0
    for raw, n in records(path, fmt):
        seq = raw.upper().replace("U", "T")
        if not seq or not set(seq) <= set("ACGTN"):
            raise ValueError(f"{path.name}: invalid nucleotide")
        total += n
        if "N" in seq:
            ambig += n
        if seq in targets:
            c[seq] += n
    if total == 0:
        raise ValueError(f"No positive read counts: {path.name}")
    return c, total, ambig


def val(x):
    if x is None:
        return "NA"
    if isinstance(x, float):
        # Preserve binary64 contrasts across TSV round trips, including ties.
        return format(x, ".17g")
    return x


def emit(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        for row in rows:
            w.writerow([val(z) for z in row])


def sign(x):
    return 0 if abs(x) < SIGN_TOL else (1 if x > 0 else -1)


def dom(x):
    return {0: "tie", 1: "5p", -1: "3p"}[sign(x)]


def comparison(x, y):
    if x is None or y is None:
        return "excluded"
    if 0 in (sign(x), sign(y)):
        return "tie"
    return "opposite" if sign(x) != sign(y) else "same"


def run(args):
    base = args.out
    if base.exists() and (not base.is_dir() or any(base.iterdir())):
        raise ValueError("Choose a new or empty output folder")
    if args.minimum < 1:
        raise ValueError("Minimum must be >=1")
    orig, shared = reference(args.panel)
    rules = list(dict.fromkeys(k[0] for k in orig))
    variant_rules = getattr(args, "variants", None)
    if variant_rules is not None and (
        len(variant_rules) != 2
        or len(set(variant_rules)) != 2
        or not set(variant_rules).issubset(rules)
    ):
        raise ValueError("--variants needs two distinct rules in the panel")
    trace = variant_rules is not None or getattr(args, "inserts", False)
    by_insert = {}
    pairs = sorted({k[1] for k in orig})
    refs = {
        k: {s for s in v if args.shared == "allow" or (k[0], s) not in shared}
        for k, v in orig.items()
    }
    targets = set().union(*refs.values())
    if not targets:
        raise ValueError("No targets after filtering")
    meta = list(tab(args.manifest, "sample group path"))
    samples = {}
    seen = set()
    qc = []
    counts = {}
    insert = []
    if not meta:
        raise ValueError("Empty manifest")
    for r in meta:
        i, g = label(r["sample"]), label(r["group"])
        path = (args.manifest.parent / r["path"]).resolve(strict=True)
        if i in samples or path in seen:
            raise ValueError("Duplicate sample or repeated input path")
        samples[i] = g
        seen.add(path)
        c, n, nN = quantify(path, targets, args.format)
        if trace:
            by_insert[i] = c
        qc.append((i, g, n, nN, sum(c.values()), len(c), sha(path)))
        for k, seqs in refs.items():
            counts[i, k] = sum(c[s] for s in seqs) if seqs else None
        for rule in rules:
            keys = {s for k in refs if k[0] == rule for s in refs[k]}
            insert.append(
                (
                    i,
                    g,
                    rule,
                    len(keys),
                    sum(c[s] for s in keys),
                    sum(c[s] for s in keys if (rule, s) in shared),
                    sum(counts[i, k] or 0 for k in refs if k[0] == rule),
                )
            )
    groups = set(samples.values())
    if args.contrast and (len(set(args.contrast)) != 2 or set(args.contrast) != groups):
        raise ValueError(
            "Contrast needs precisely the two manifest groups in numerator, denominator order"
        )
    ratios = []
    effects = []
    z = {}
    valid = {}
    eff = {}
    minima = {}
    for rule in rules:
        for p in pairs:
            k = rule, p
            for i, g in samples.items():
                x, y = [counts.get((i, (*k, a))) for a in ARMS]
                status = (
                    "undefined"
                    if None in (x, y)
                    else "below"
                    if min(x, y) < args.minimum
                    else "ok"
                )
                u = math.log2(x / y) if status == "ok" else None
                z[i, k] = u
                ratios.append(
                    (i, g, rule, p, x, y, status, u, dom(u) if u is not None else None)
                )
            valid[k] = all(z[i, k] is not None for i in samples)
            minima[k] = min(
                counts.get((i, (*k, a))) or 0 for i in samples for a in ARMS
            )
            if args.contrast:
                ga, gb = args.contrast

                def effect(omit=None, k=k, ga=ga, gb=gb):
                    return mean(
                        z[i, k] for i in samples if i != omit and samples[i] == ga
                    ) - mean(z[i, k] for i in samples if i != omit and samples[i] == gb)

                u = effect() if valid[k] else None
                loo = (
                    [effect(i) for i in samples]
                    if valid[k] and min(Counter(samples.values()).values()) > 1
                    else []
                )
                eff[k] = u
                effects.append(
                    (
                        rule,
                        p,
                        ga,
                        gb,
                        int(valid[k]),
                        minima[k],
                        u,
                        min(loo, default=None),
                        max(loo, default=None),
                    )
                )
    between = []
    within = []
    summary = []
    for r, t in combinations(rules, 2):
        common = [p for p in pairs if valid[r, p] and valid[t, p]]

        def changed(p, r=r, t=t):
            return int(any(refs.get((r, p, a)) != refs.get((t, p, a)) for a in ARMS))

        if args.contrast:
            for p in common:
                x, y = eff[r, p], eff[t, p]
                between.append((r, t, p, changed(p), x, y, y - x, comparison(x, y)))
        for i, g in samples.items():
            deltas = []
            status = Counter()
            for p in common:
                x, y = z[i, (r, p)], z[i, (t, p)]
                d = comparison(x, y)
                deltas.append(abs(y - x))
                status[d] += 1
                within.append((i, g, r, t, p, changed(p), x, y, y - x, d))
            summary.append(
                (
                    i,
                    g,
                    r,
                    t,
                    len(common),
                    sum(map(changed, common)),
                    median(deltas) if common else None,
                    status["opposite"],
                    status["tie"],
                )
            )
    base.mkdir(parents=True, exist_ok=True)
    emit(
        base / "qc.tsv",
        "sample group reads reads_with_N distinct_target_reads detected_sequences sha256",
        qc,
    )
    emit(
        base / "assignments.tsv",
        "sample group rule sequences matched_reads shared_reads target_sum",
        insert,
    )
    emit(
        base / "counts.tsv",
        "sample group rule pair arm count",
        ((i, samples[i], *k, counts[i, k]) for i in samples for k in sorted(refs)),
    )
    emit(
        base / "ratios.tsv",
        "sample group rule pair n5 n3 status log2ratio dominant",
        ratios,
    )
    emit(
        base / "within.tsv",
        "sample group first second pair changed log2_first log2_second shift dominance",
        within,
    )
    emit(
        base / "summary.tsv",
        "sample group first second common changed median_abs_shift opposite ties",
        summary,
    )
    emit(
        base / "shared.tsv",
        "rule sequence pair arm",
        (
            (k[0], s, *k[1:])
            for k in sorted(orig)
            for s in sorted(orig[k])
            if (k[0], s) in shared
        ),
    )
    if args.contrast:
        emit(
            base / "effects.tsv",
            "rule pair group_a group_b eligible min_count difference loo_min loo_max",
            effects,
        )
        emit(
            base / "contrasts.tsv",
            "first second pair changed diff_first diff_second shift direction",
            between,
        )
    cover = {r: sum(valid[r, p] for p in pairs) for r in rules}
    info = {
        "version": VERSION,
        "python": platform.python_version(),
        "panel_sha256": sha(args.panel),
        "manifest_sha256": sha(args.manifest),
        "format": args.format,
        "minimum": args.minimum,
        "shared": args.shared,
        "contrast": args.contrast,
        "pairs": len(pairs),
        "samples": len(samples),
        "reads": sum(i[2] for i in qc),
        "eligible": cover,
        "common_all": sum(all(valid[r, p] for r in rules) for p in pairs),
        "shared_within_rule": len(shared),
    }
    if trace:
        emit(
            base / "inserts.tsv",
            "sample group rule pair arm sequence shared count arm_count fraction",
            (
                (
                    i,
                    g,
                    *k,
                    s,
                    int((k[0], s) in shared),
                    by_insert[i][s],
                    counts[i, k],
                    by_insert[i][s] / counts[i, k] if counts[i, k] else None,
                )
                for i, g in samples.items()
                for k in sorted(refs)
                for s in sorted(refs[k])
            ),
        )
        info["inserts"] = True
    preview = []
    if variant_rules:
        info["variants"], preview = audit_variants(
            base,
            variant_rules,
            args.minimum,
            args.contrast,
            refs,
            shared,
            pairs,
            samples,
            by_insert,
            counts,
            valid,
            z,
            eff,
        )
    (base / "run.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    report(base, info, summary, between, preview)
    return info


def audit_variants(
    base,
    rules,
    minimum,
    contrast,
    refs,
    shared,
    pairs,
    samples,
    by_insert,
    counts,
    valid,
    z,
    eff,
):
    """One deletion per assigned extra sequence. Keep all original sharing decisions fixed."""
    first, second = rules
    ga, gb = contrast or (None, None)
    eligible = [p for p in pairs if valid[first, p] and valid[second, p]]
    baseline = {
        (i, p): comparison(z[i, (first, p)], z[i, (second, p)])
        for p in eligible
        for i in samples
    }
    total = sum(v == "opposite" for v in baseline.values())
    n = len(samples)
    denominator = n * len(eligible)
    top = []
    num = lost = 0
    header = (
        "first second pair arm removed length offset reads libraries before after "
        "reduction resolved new ties_before ties_after eligible_after min_after "
        "series_opposite_before series_opposite_after series_denominator "
        "series_denominator_after group_a group_b effect_first effect_before "
        "effect_after effect_change direction_before direction_after shared "
        "libraries_below_after removed_from_arm_libraries"
    )
    detail = (
        "first second pair arm removed sample group count arm_count fraction "
        "n5_after n3_after log2_first log2_before log2_after dominance_before "
        "dominance_after eligible_after"
    )
    with (
        (base / "variant_libraries.tsv").open("w", encoding="utf-8", newline="") as fh,
        (base / "variants.tsv").open("w", encoding="utf-8", newline="") as fs,
    ):
        trials = csv.writer(fs, delimiter="\t", lineterminator="\n")
        libs = csv.writer(fh, delimiter="\t", lineterminator="\n")
        trials.writerow(header.split())
        libs.writerow(detail.split())
        for p in eligible:
            before = sum(baseline[i, p] == "opposite" for i in samples)
            ties = sum(baseline[i, p] == "tie" for i in samples)
            a, b = eff.get((first, p)), eff.get((second, p))
            pre = comparison(a, b) if contrast else None
            for j, arm in enumerate(ARMS):
                original = refs[first, p, arm]
                extras = refs[second, p, arm] - original
                for s in sorted(extras):
                    num += 1
                    offset = (
                        len(s) - len(next(iter(original)))
                        if len(original) == 1
                        else None
                    )
                    key = (first, second, p, arm, s)
                    post = {}
                    detail_rows = []
                    reads = present = after = resolved = new = ties_after = below = 0
                    min_after = None
                    for i, g in samples.items():
                        removed = by_insert[i][s]
                        reads += removed
                        present += int(removed > 0)
                        cnt = [counts[i, (second, p, x)] for x in ARMS]
                        previous = cnt[j]
                        cnt[j] -= removed
                        low = min(cnt)
                        min_after = low if min_after is None else min(min_after, low)
                        post[i] = math.log2(cnt[0] / cnt[1]) if low >= minimum else None
                        prior = baseline[i, p]
                        revised = comparison(z[i, (first, p)], post[i])
                        if revised == "excluded":
                            below += 1
                        else:
                            after += int(revised == "opposite")
                            ties_after += int(revised == "tie")
                            resolved += int(
                                prior == "opposite" and revised != "opposite"
                            )
                            new += int(prior != "opposite" and revised == "opposite")
                        detail_rows.append(
                            (
                                *key,
                                i,
                                g,
                                removed,
                                previous,
                                removed / previous,
                                *cnt,
                                z[i, (first, p)],
                                z[i, (second, p)],
                                post[i],
                                prior,
                                revised,
                            )
                        )
                    ok = not below
                    lost += int(not ok)
                    for row in detail_rows:
                        libs.writerow([val(x) for x in (*row, int(ok))])
                    if ok:
                        reduction = before - after
                        remaining = total - reduction
                        if resolved - new != reduction:
                            raise ArithmeticError("Deletion accounting mismatch")
                    else:
                        # Removing support is never a resolution of a discordant call.
                        reduction = after = resolved = new = ties_after = None
                        remaining = total - before
                    effect = change = direction = None
                    if contrast:
                        if ok:
                            effect = mean(
                                post[i] for i in samples if samples[i] == ga
                            ) - mean(post[i] for i in samples if samples[i] == gb)
                            change = effect - b
                        direction = comparison(a, effect)
                    results = (
                        *key,
                        len(s),
                        offset,
                        reads,
                        n,
                        before,
                        after,
                        reduction,
                        resolved,
                        new,
                        ties,
                        ties_after,
                        int(ok),
                        min_after,
                        total,
                        remaining,
                        denominator,
                        denominator if ok else denominator - n,
                        ga,
                        gb,
                        a,
                        b,
                        effect,
                        change,
                        pre,
                        direction,
                        int((second, s) in shared),
                        below,
                        present,
                    )
                    trials.writerow([val(x) for x in results])
                    if ok and (resolved + new > 0 or (contrast and pre != direction)):
                        top.append(
                            (
                                resolved + new,
                                p,
                                arm,
                                s,
                                before,
                                after,
                                resolved,
                                new,
                                pre,
                                direction,
                            )
                        )
                        top.sort(key=lambda t: (-t[0], t[1], t[2], t[3]))
                        del top[10:]
    return {
        "first": first,
        "second": second,
        "common_pairs": len(eligible),
        "baseline_opposite": total,
        "observations": denominator,
        "trials": num,
        "coverage_lost": lost,
    }, top


def report(base, info, data, between, preview=()):
    text = """<!doctype html><html lang="en"><meta charset="utf-8"><title>miRArmAudit results</title>
    <style>body{font:17px/1.6 system-ui;color:#183346;max-width:960px;margin:4em auto;padding:1em}h1{color:#076c69}td,th{padding:.5em 1em;text-align:left;border-bottom:1px solid #bdd6d4}table{border-collapse:collapse}th{background:#e5f3f3}code{color:#08645c}</style>
    <h1>miRArmAudit · sequence sensitivity</h1>"""
    text += f"<p>{info['samples']} libraries · {info['reads']:,} inserts · {info['pairs']} pairs · ≥{info['minimum']} per arm in every library</p>"
    text += (
        "<h2>Coverage by definition</h2><p>"
        + " &nbsp; ".join(
            f"{html.escape(r)} <b>{v}</b>" for r, v in info["eligible"].items()
        )
        + f" &nbsp; All definitions <b>{info['common_all']}</b></p>"
    )
    text += "<h2>Shared pairs</h2><table><tr><th>Definitions</th><th>Pairs</th><th>Changed sequences</th><th>Median |shift|</th><th>Opposite dominant arm</th></tr>"
    for r, t in dict.fromkeys(x[2:4] for x in data):
        part = [x for x in data if x[2:4] == (r, t)]
        n, c = part[0][4:6]
        d = f"{median(x[6] for x in part):.3f}" if n else "NA"
        observed = f"{sum(x[7] for x in part)} / {n * len(part)}" if n else "NA (no eligible pairs)"
        text += f"<tr><td>{r} / {t}</td><td>{n}</td><td>{c}</td><td>{d}</td><td>{observed}</td></tr>"
    text += "</table><p>Median of library medians on the log₂ scale. Opposite dominance counts pair–library observations with strictly opposite signs. Ties remain in the denominator. Shared tags can contribute to multiple targets under the default policy.</p>"
    if info["contrast"]:
        a, b = info["contrast"]
        text += f"<h2>Group differences · {a} minus {b}</h2><p>Descriptive, unpaired means of log₂(5p/3p). A change in sign is not a test of significance. See contrasts.tsv for all eligible results.</p>"
        rows = [x for x in between if x[-1] == "opposite"]
        text += (
            "<p>Opposite effect signs across rule comparisons: "
            + str(len(rows))
            + "</p>"
        )
        if rows:
            text += "<table><tr><th>Pair</th><th>First</th><th>Effect</th><th>Second</th><th>Effect</th></tr>"
            for r, t, p, _, x, y, *_ in rows:
                text += f"<tr><td>{p}</td><td>{r}</td><td>{x:+.3f}</td><td>{t}</td><td>{y:+.3f}</td></tr>"
            text += "</table>"
    if info.get("inserts"):
        text += '<h2>Sequence contributions</h2><p><a href="inserts.tsv">Insert counts and fractions</a> include zero counts for defined targets and flag shared assignments.</p>'
    if "variants" in info:
        v = info["variants"]
        text += (
            f"<h2>Single sequence omissions · {v['first']} and {v['second']}</h2>"
            f"<p>{v['common_pairs']} shared pairs · {v['baseline_opposite']} opposite calls "
            f"in {v['observations']} pair–library observations. Each of {v['trials']} trials "
            f"removes one extra sequence from one arm of {v['second']}. "
            f"Coverage lost in {v['coverage_lost']} trials.</p>"
            '<p><a href="variants.tsv">All trials</a> · <a href="variant_libraries.tsv">Per-library changes</a></p>'
        )
        if not v["observations"]:
            text += "<p>Opposite-arm frequency is NA because no pair passed the minimum in every library. Inspect ratios.tsv for low or undefined counts.</p>"
        if preview:
            text += "<p>Up to ten eligible trials ranked by resolved plus new opposite calls, with ties ordered by pair, arm and sequence. Resolved includes changes to a tie. Effects compare group differences under the two rules.</p>"
            text += "<table><tr><th>Pair</th><th>Arm</th><th>Omitted sequence</th><th>Opposite before → after</th><th>Resolved</th><th>New</th>"
            text += (
                "<th>Effects before → after</th>" if info["contrast"] else ""
            ) + "</tr>"
            for _, p, arm, s, x, y, r, n, a, b in preview:
                text += f"<tr><td>{p}</td><td>{arm}</td><td><code>{s}</code></td><td>{x} → {y}</td><td>{r}</td><td>{n}</td>"
                text += (f"<td>{a} → {b}</td>" if info["contrast"] else "") + "</tr>"
            text += "</table>"
        text += "<p>These sensitivity checks measure dependence on counting choices. A change does not identify the correct biological sequence.</p>"
    (base / "report.html").write_text(
        text + "<p>miRArmAudit " + VERSION + " · see run.json for settings</p></html>",
        encoding="utf-8",
    )


def main():
    if sys.argv[1:2] == ["run"]:
        import raw_run
        return raw_run.main(sys.argv[2:])
    p = argparse.ArgumentParser(description=__doc__, epilog="For raw FASTQ use mirarmaudit run --help.")
    p.add_argument("--version", action="version", version=VERSION)
    for opt in ("panel", "manifest", "out"):
        p.add_argument("--" + opt, type=Path, required=True)
    p.add_argument("--minimum", type=int, default=10)
    p.add_argument("--shared", choices=["allow", "drop"], default="allow")
    p.add_argument("--format", choices=["tsv", "bgi", "fastq", "auto"], default="auto")
    p.add_argument("--contrast", nargs=2, metavar=("GROUP_A", "GROUP_B"))
    p.add_argument(
        "--inserts",
        action="store_true",
        help="Report exact insert counts and fractions for each library and arm.",
    )
    p.add_argument(
        "--variants",
        nargs=2,
        metavar=("FIRST", "SECOND"),
        help="Omit one extra sequence at a time from SECOND relative to FIRST. Includes --inserts.",
    )
    try:
        print(json.dumps(run(p.parse_args()), indent=2))
    except (ValueError, OSError, csv.Error) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
