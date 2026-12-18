"""Recheck the two complete, nominally 43-cycle single-end ENCODE miRNA files.

Use a new working directory and an installed mirarmaudit 0.6.0 CLI.
To download and run:
  python verify_encode.py --work check --fetch --refs /path/to/miRBase_cache
To repeat checks on existing raw/, samples.tsv, and run/:
  python verify_encode.py --work check --verify-only

See https://www.encodeproject.org/experiments/ENCSR638BGL/ and
https://www.encodeproject.org/experiments/ENCSR201MAS/. Both also have other
technical files. Each cell line contributes one file, no biological replication.
The six-base 5' prefix and exact first eight 3' adapter bases are specified
explicitly. Raw reads span 35 to 43 bases. The longest recoverable insert here is 43 - 6 - 8 = 29 bases.
The test checks software behavior under explicit trimming settings.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import urllib.request

# Experiment, file, cell line, ENCODE MD5, observed SHA256, reads, retained.
FILES = (
    (
        "ENCSR638BGL",
        "ENCFF691LGG",
        "K562",
        "22d0a42758fff9708519cac9075180f6",
        "069beb1ff7b1e20c76aa3392b05f0182b4786d381fa72a70a81c8f00f444b280",
        8489290,
        5391970,
    ),
    (
        "ENCSR201MAS",
        "ENCFF705UFG",
        "HepG2",
        "0179e4da54e83bad85fd49c3d5ebe4af",
        "073dec3970cbdc56c6176699a8959675b52eec2180549007fd1b4e844ef8622a",
        8234595,
        5863316,
    ),
)
LIBS = [entry[1] for entry in FILES]
PANEL = "90ed5d76369d508f8e653822d537aaf9a61fbefa2c0b8efdb3aad35a9dd887d7"


def opposite_signs(a, b):
    return min(abs(a), abs(b)) >= 1e-12 and a * b < 0


def check(condition, context):
    if not condition:
        raise ValueError(f"Verification failed for {context}")


def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def prepare(work, args):
    raw = work / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    manifest = ["sample\tgroup\tpath"]
    for series, lib, cell, md5, sha, n, keep in FILES:
        filename = f"{lib}.fastq.gz"
        path = raw / filename
        manifest.append(f"{lib}\t{cell}\t{filename}")
        if not path.exists() and args.fetch:
            url = f"https://www.encodeproject.org/files/{lib}/@@download/{filename}"
            partial = path.with_suffix(".gz.part")
            with (
                urllib.request.urlopen(url, timeout=120) as src,
                partial.open("wb") as dst,
            ):
                shutil.copyfileobj(src, dst)
            check(digest(partial) == sha, lib)
            partial.replace(path)
        check(digest(path) == sha and digest(path, "md5") == md5, (series, lib))
    if not args.verify_only:
        samples = work / "samples.tsv"
        text = "\n".join(manifest) + "\n"
        if samples.exists():
            check(samples.read_text(encoding="utf-8") == text, samples)
        else:
            samples.write_bytes(text.encode())
        cmd = [
            args.cli,
            "run",
            "--input",
            str(raw),
            "--samples",
            str(samples),
            "--adapter",
            "ACGGGCTA",
            "--trim5",
            "6",
            "--contrast",
            "K562",
            "HepG2",
            "--out",
            str(work / "run"),
        ]
        if args.refs:
            cmd += ["--refs", str(args.refs)]
        subprocess.run(cmd, check=True)


def recount(work):
    """Use bytes.partition and compare every distinct counted insert."""
    run = work / "run"
    qr = list(rows(run / "qc.tsv"))
    check(len(qr) == len(FILES), "QC rows")
    for series, lib, cell, md5, sha, n, keep in FILES:
        (qc,) = [r for r in qr if r["sample"] == lib]
        check(qc["raw_sha256"] == sha and qc["group"] == cell, lib)
        hist, lengths = Counter(), Counter()
        total = absent = outside = ambiguous = 0
        with gzip.open(work / "raw" / f"{lib}.fastq.gz", "rb") as f:
            while f.readline():
                sequence = f.readline().rstrip()
                f.readline()
                quality = f.readline().rstrip()
                lengths[len(sequence)] += 1
                if len(sequence) != len(quality):
                    raise ValueError(f"Unexpected read length in {lib}")
                total += 1
                prefix, found, _ = sequence.partition(b"ACGGGCTA")
                if not found:
                    absent += 1
                elif len(prefix) < 23 or len(prefix) > 36:
                    outside += 1
                elif b"N" in prefix[6:]:
                    ambiguous += 1
                else:
                    hist[prefix[6:]] += 1
        metrics = dict(
            reads=total,
            no_adapter=absent,
            outside_length=outside,
            ambiguous=ambiguous,
            low_quality=0,
            retained=sum(hist.values()),
            unique=len(hist),
        )
        check(total == n and metrics["retained"] == keep, lib)
        for k, v in metrics.items():
            check(int(qc[k]) == v, (lib, k, qc[k], v))
        counts = run / "counts" / f"{lib}.tsv"
        check(digest(counts) == qc["counts_sha256"], lib)
        for r in rows(counts):
            check(hist.pop(r["sequence"].encode(), None) == int(r["count"]), lib)
        check(not hist, (lib, "unreported inserts"))
        qc["empirical_lengths"] = dict(lengths)
        print(lib, metrics, lengths, flush=True)
    return qr


def index(path, columns):
    table = {}
    for row in rows(path):
        key = tuple(row[c] for c in columns.split())
        check(key not in table, (path, key))
        table[key] = row
    return table


def compare(row, **expected):
    for key, value in expected.items():
        actual = row[key]
        if isinstance(value, float):
            ok = math.isclose(value, float(actual), abs_tol=1e-8, rel_tol=0)
        elif isinstance(value, int):
            ok = value == int(actual)
        else:
            ok = value == actual
        check(ok, (row["pair"], key, value, actual))


def verify_audit(run):
    info = json.loads((run / "run.json").read_text(encoding="utf-8"))
    check(info["version"] == "0.6.0", "version")
    check(info["contrast"] == ["K562", "HepG2"], "contrast")
    check(digest(run / "panel.tsv") == PANEL, "panel")
    arms = ["5p", "3p"]
    panel = defaultdict(set)
    sequences, pairs = set(), set()
    for r in rows(run / "panel.tsv"):
        panel[r["pair"], r["arm"], r["rule"]].add(r["sequence"])
        sequences.add(r["sequence"])
        pairs.add(r["pair"])
    counts = {
        lib: Counter(
            {
                r["sequence"]: int(r["count"])
                for r in rows(run / "counts" / f"{lib}.tsv")
                if r["sequence"] in sequences
            }
        )
        for lib in LIBS
    }
    modes = ("full", "fast")
    eligibility = {m: index(run / m / "eligibility.tsv", "pair library") for m in modes}
    local = {m: index(run / m / "omissions.tsv", "pair library arm tag") for m in modes}
    endpoints = index(run / "ranges" / "ranges.tsv", "pair")
    trials = index(run / "ranges" / "trials.tsv", "pair arm removed")
    summaries = {m: Counter() for m in modes}
    result = Counter()
    for p in sorted(pairs):
        rules = [panel[p, arm, rule] for rule in ("miRBase", "pool") for arm in arms]
        counts4 = {
            lib: [sum(c[s] for s in seqs) for seqs in rules]
            for lib, c in counts.items()
        }
        good = {lib for lib, z in counts4.items() if min(z) >= 10}
        for lib, (e5, e3, p5, p3) in counts4.items():
            c = counts[lib]
            for m in modes:
                row = eligibility[m].pop((p, lib))
                compare(
                    row,
                    exact5=e5,
                    exact3=e3,
                    pool5=p5,
                    pool3=p3,
                    passing_libraries=len(good),
                    in_complete_set=len(good) == 2,
                    status="ok" if lib in good else "below",
                )
                if lib not in good:
                    continue
                before = (e5 - e3) * (p5 - p3) < 0
                n = events = best = 0
                for j, arm in enumerate(arms):
                    tags = sorted(rules[j + 2] - rules[j], key=lambda s: (-c[s], s))
                    for rank, s in enumerate(tags if m == "full" else tags[:1], 1):
                        revised = [p5, p3]
                        revised[j] -= c[s]
                        after = (e5 - e3) * (revised[0] - revised[1]) < 0
                        compare(
                            local[m].pop((p, lib, arm, s)),
                            count=c[s],
                            local_rank=rank,
                            after5=revised[0],
                            after3=revised[1],
                            change=before - after,
                        )
                        n += 1
                        events += before != after
                        best += rank == 1 and before != after
                compare(
                    row,
                    baseline_opposite=before,
                    tested=n,
                    events=events,
                    affected=events > 0,
                    local_top1_hit=best > 0,
                )
                summaries[m].update(
                    observations=1,
                    opposite=before,
                    tested=n,
                    events=events,
                    affected=events > 0,
                    local_top1_hit=best > 0,
                )
        if len(good) != 2:
            continue

        def contrast(a, b):
            return math.log2((a[0] * b[1]) / (a[1] * b[0]))

        first = contrast(*(counts4[lib][:2] for lib in LIBS))
        pooled = contrast(*(counts4[lib][2:] for lib in LIBS))
        all_effects, top2 = [pooled], [pooled]
        changes = short_changes = 0
        for j, arm in enumerate(arms):
            tags = sorted(
                rules[j + 2] - rules[j],
                key=lambda s: (-sum(c[s] for c in counts.values()), s),
            )
            for rank, s in enumerate(tags, 1):
                reduced = [counts4[lib][2:] for lib in LIBS]
                for values, lib in zip(reduced, LIBS):
                    values[j] -= counts[lib][s]
                revised = contrast(*reduced)
                change = opposite_signs(first, pooled) != opposite_signs(first, revised)
                compare(
                    trials.pop((p, arm, s)),
                    first=first,
                    pooled=pooled,
                    rank=rank,
                    revised=revised,
                    delta=revised - pooled,
                    changed_opposite=change,
                )
                changes += change
                all_effects.append(revised)
                if rank <= 2:
                    top2.append(revised)
                    short_changes += change
        lo, hi, left, right = min(all_effects), max(all_effects), min(top2), max(top2)
        down = pooled - lo >= 0.1 > pooled - left
        up = hi - pooled >= 0.1 > right - pooled
        compare(
            endpoints.pop((p,)),
            first=first,
            pooled=pooled,
            eligible_trials=len(all_effects) - 1,
            excluded_trials=0,
            changed_trials=changes,
            top2_changed_trials=short_changes,
            low=lo,
            high=hi,
            top2_low=left,
            top2_high=right,
            low_delta=lo - pooled,
            high_delta=hi - pooled,
            lower_missed=left - lo > 1e-10,
            upper_missed=hi - right > 1e-10,
            downward_01_missed=down,
            upward_01_missed=up,
        )
        result.update(
            pairs=1,
            pairs_with_changed_status=changes > 0,
            top2_pairs_with_changed_status=short_changes > 0,
            eligible_trials=len(all_effects) - 1,
            changed_trials=changes,
            top2_changed_trials=short_changes,
            pairs_with_missed_direction_at_01=down or up,
            pairs_with_missed_endpoint=max(left - lo, hi - right) > 1e-10,
        )
    check(
        not any([trials, endpoints, *eligibility.values(), *local.values()]),
        "unexpected rows",
    )
    for m in modes:
        check(dict(summaries[m]) == info[m], m)
    reported = json.loads((run / "ranges" / "summary.json").read_text(encoding="utf-8"))
    check(all(reported[k] == v for k, v in result.items()), "range totals")
    return dict(
        version=info["version"],
        panel_sha256=PANEL,
        panel_pairs=len(pairs),
        pair_libraries=len(pairs) * 2,
        ranges=dict(result),
        **summaries,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--cli", default="mirarmaudit")
    parser.add_argument("--refs", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    prepare(args.work, args)
    checked = verify_audit(args.work / "run")
    print(json.dumps(checked, indent=2), flush=True)
    checked["qc"] = recount(args.work)
    checked["verified"] = True
    (args.work / "verification.json").write_text(
        json.dumps(checked, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
