"""Independently verify the PRJNA509424 prefix test from public FASTQ.
See docs/validation.md for scope and downloads. Do not use python -O.
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean
from urllib.request import Request, urlopen

U = "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA509424&result=read_run&fields=study_accession,run_accession,experiment_accession,sample_title,experiment_title,library_layout,read_count,fastq_ftp,fastq_bytes,fastq_md5&format=tsv"
PANEL = "90ed5d76369d508f8e653822d537aaf9a61fbefa2c0b8efdb3aad35a9dd887d7"
RECORDS = {
    "SRR8311267": {
        "group": "HEK293T",
        "fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/fastq/SRR831/007/SRR8311267/SRR8311267.fastq.gz",
        "fastq_bytes": 454609369,
        "fastq_md5": "98876189ce546447d007643887dd7761",
        "read_count": 17245548,
        "slice_sha256": "e8a47ade5f04b3ff9beef921734d71fb735242b3542bff27c1474c2dc81cd8a0",
        "fastq_sha256": "d462b610bbea149e9d06d7bcd3624ffadb638d375a22b73df4c8601144d9687e",
    },
    "SRR8311270": {
        "group": "HeLa",
        "fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/fastq/SRR831/000/SRR8311270/SRR8311270.fastq.gz",
        "fastq_bytes": 419191859,
        "fastq_md5": "b637165680da103020f518b5bcdf846e",
        "read_count": 16149618,
        "slice_sha256": "c17c67b023ceeac44ed08e33c2f293753615a27d7eef060b29e0dc2135f9bc2f",
        "fastq_sha256": "9dba214beb9f41f79b79d81f722c2803c9ade19deb56dd4b5eea3cf146b0f7d7",
    },
    "SRR8311271": {
        "group": "HeLa",
        "fastq_ftp": "ftp.sra.ebi.ac.uk/vol1/fastq/SRR831/001/SRR8311271/SRR8311271.fastq.gz",
        "fastq_bytes": 386824445,
        "fastq_md5": "29572442768c2341dcfe6546b08c73f2",
        "read_count": 15609273,
        "slice_sha256": "c398efd43980954376d1817ab775d6149d14255c9bef910732bb642fc4de23db",
        "fastq_sha256": "15cf537fee67b7b2fafe701d0e6e4bcf6179a46933fdae2165cd8b8add4538b5",
    },
}


def opposite_signs(a, b):
    return min(abs(a), abs(b)) >= 1e-12 and a * b < 0


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(p):
    with p.open("r", encoding="utf-8-sig") as f:
        yield from csv.DictReader(f, delimiter="\t")


def same(a, b):
    assert math.isclose(float(a), float(b), rel_tol=1e-9, abs_tol=1e-9), (a, b)


def verify(out, prefix, source, metadata):
    summary = json.loads((out / "run.json").read_text())
    assert sha(out / "panel.tsv") == summary["panel_sha256"] == PANEL
    samples = {}
    groups = defaultdict(list)
    doc = []
    for qc in table(out / "qc.tsv"):
        n = qc["sample"]
        meta = metadata[n]
        groups[qc["group"]].append(n)
        raw = source / f"{n}.fastq"
        slc = source.parent / "slices" / f"{n}.gz"
        assert slc.stat().st_size == 4194304
        assert sha(raw) == qc["raw_sha256"]
        assert qc["adapter"] == "TGGAATTCTCGG"
        assert int(qc["probed"]) == 10000 and int(qc["reads"]) == 125000
        c = samples[n] = Counter()
        v = Counter()
        with raw.open("rb") as a, gzip.open(slc, "rb") as b:
            for i in range(125000):
                lines = [a.readline() for j in range(4)]
                assert b"".join(lines) == b"".join(b.readline() for j in range(4))
                h, s, p, q = lines
                assert (
                    h.startswith(("@" + n + ".").encode())
                    and p.startswith(b"+")
                    and len(s) == len(q)
                )
                s = s.decode().strip().upper()
                if i < 10000:
                    for motif in ("TGGAATTCTCGG", "AGATCGGAAGAG"):
                        v[motif + "_hits"] += int(motif in s)
                v["reads"] += 1
                tag, hit, rest = s.partition("TGGAATTCTCGG")
                if not hit:
                    v["no_adapter"] += 1
                elif len(tag) < 17 or len(tag) > 30:
                    v["outside_length"] += 1
                elif set(tag) - set("ACGT"):
                    v["ambiguous"] += 1
                else:
                    v["retained"] += 1
                    c[tag] += 1
            assert not a.read()
        v["unique"] = len(c)
        v["low_quality"] = 0
        for k, val in v.items():
            assert int(qc[k]) == val, (n, k, qc[k], val)
        t = out / "counts" / f"{n}.tsv"
        assert sha(t) == qc["counts_sha256"]
        assert {e["sequence"]: int(e["count"]) for e in table(t)} == dict(c)
        doc.append(
            dict(
                run=n,
                group=qc["group"],
                url="https://" + meta["fastq_ftp"],
                ena_bytes=int(meta["fastq_bytes"]),
                ena_full_md5_metadata=meta["fastq_md5"],
                ena_reads=int(meta["read_count"]),
                slice_sha256=sha(slc),
                fastq_sha256=sha(raw),
                adapter=qc["adapter"],
                qc=dict(v),
            )
        )
    assert len(samples) == 3 and len(doc) == 3
    assert summary["reads"] == sum(d["qc"]["reads"] for d in doc)
    assert summary["retained"] == sum(d["qc"]["retained"] for d in doc)
    panel = defaultdict(set)
    pairs = set()
    arms = ("5p", "3p")
    for row in table(out / "panel.tsv"):
        pair = row["pair"]
        pairs.add(pair)
        panel[pair, row["arm"], row["rule"]].add(row["sequence"])
    assert len(pairs) == 969
    values = {}
    additions = {}
    global_rank = {}
    complete = set()
    eligible = set()
    for pair in pairs:
        for arm in arms:
            exact = panel[pair, arm, "miRBase"]
            pool = panel[pair, arm, "pool"]
            assert exact <= pool
            additions[pair, arm] = pool - exact
            for rank, tag in enumerate(
                sorted(
                    pool - exact,
                    key=lambda t: (-sum(c[t] for c in samples.values()), t),
                ),
                1,
            ):
                global_rank[pair, arm, tag] = rank
        for n, c in samples.items():
            totals = tuple(
                sum(c[t] for t in panel[pair, arm, rule])
                for rule in ("miRBase", "pool")
                for arm in arms
            )
            values[pair, n] = totals
            if min(totals) >= 10:
                eligible.add((pair, n))
        if all((pair, n) in eligible for n in samples):
            complete.add(pair)
    assert len(complete) == summary["common_pairs"]
    for mode in ["full", "fast"]:
        idx = {}
        for entry in table(out / mode / "omissions.tsv"):
            key = tuple(entry[k] for k in ("pair", "library", "arm", "tag"))
            assert key not in idx
            idx[key] = entry
        rows = 0
        obs = 0
        tests = 0
        events = 0
        affected = 0
        opposite = 0
        top1 = 0
        for r in table(out / mode / "eligibility.tsv"):
            rows += 1
            pair, n = r["pair"], r["library"]
            c = samples[n]
            u, v, x, y = values[pair, n]
            assert tuple(int(r[k]) for k in ("exact5", "exact3", "pool5", "pool3")) == (
                u,
                v,
                x,
                y,
            )
            assert int(r["in_complete_set"]) == int(pair in complete)
            assert (r["status"] == "ok") == ((pair, n) in eligible)
            if (pair, n) not in eligible:
                continue
            obs += 1
            before = int((u - v) * (x - y) < 0)
            opposite += before
            assert int(r["baseline_opposite"]) == before
            hits = trials = localhit = 0
            for arm in arms:
                tags = sorted(additions[pair, arm], key=lambda t: (-c[t], t))
                if mode == "fast":
                    tags = tags[:1]
                for rank, tag in enumerate(tags, 1):
                    row = idx.pop((pair, n, arm, tag))
                    trials += 1
                    a = x - (c[tag] if arm == "5p" else 0)
                    b = y - (c[tag] if arm == "3p" else 0)
                    delta = before - int((u - v) * (a - b) < 0)
                    assert [
                        int(row[k])
                        for k in ("count", "after5", "after3", "change", "local_rank")
                    ] == [c[tag], a, b, delta, rank]
                    if delta:
                        hits += 1
                        localhit += int(rank == 1)
            assert [
                int(r[k]) for k in ("tested", "events", "affected", "local_top1_hit")
            ] == [trials, hits, int(hits > 0), int(localhit > 0)]
            tests += trials
            events += hits
            affected += int(hits > 0)
            top1 += int(localhit > 0)
        assert rows == len(values) and not idx
        result = dict(
            observations=obs,
            opposite=opposite,
            tested=tests,
            events=events,
            affected=affected,
            local_top1_hit=top1,
        )
        assert result == summary[mode], (mode, result, summary[mode])

    def contrast(a):
        effects = [
            mean(math.log2(a[n][0] / a[n][1]) for n in groups[g])
            for g in ("HEK293T", "HeLa")
        ]
        return effects[0] - effects[1]

    contrasts = {r["pair"]: r for r in table(out / "ranges" / "ranges.tsv")}
    assert set(contrasts) == complete
    trials = {
        (r["pair"], r["arm"], r["removed"]): r
        for r in table(out / "ranges" / "trials.tsv")
    }
    expected_trials = len(trials)
    endpoints = {}
    for p in sorted(complete):
        row = contrasts[p]
        a = contrast({n: values[p, n][:2] for n in samples})
        b = contrast({n: values[p, n][2:] for n in samples})
        same(row["first"], a)
        same(row["pooled"], b)
        allvals = [b]
        top = [b]
        for arm in arms:
            for t in additions[p, arm]:
                trial = trials.pop((p, arm, t))
                rank = global_rank[p, arm, t]
                assert int(trial["rank"]) == rank
                result = contrast(
                    {
                        n: tuple(
                            values[p, n][2 + j] - int(arm == side) * c[t]
                            for j, side in enumerate(arms)
                        )
                        for n, c in samples.items()
                    }
                )
                same(trial["revised"], result)
                same(trial["delta"], result - b)
                assert int(trial["changed_opposite"]) == int(
                    opposite_signs(a, b) != opposite_signs(a, result)
                )
                allvals.append(result)
                if rank <= 2:
                    top.append(result)
        endpoints[p] = dict(
            first=a,
            pooled=b,
            low=min(allvals),
            high=max(allvals),
            top2_low=min(top),
            top2_high=max(top),
        )
        for k, x in endpoints[p].items():
            same(row[k], x)
    assert not trials
    assert (summary["reads"], summary["retained"], len(complete), expected_trials) == (
        375000,
        319538,
        2,
        24,
    )
    assert (summary["full"]["tested"], summary["fast"]["tested"]) == (84, 14)
    results = dict(
        ena_query=U,
        geo="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123627",
        study="PRJNA509424",
        scope="All three TruSeq runs. Deterministic prefixes only. Whole-file MD5s are metadata. Cell-line labels describe a software exercise without genotype or biological inference.",
        range_bytes_inclusive=[0, 4194303],
        first_records=125000,
        samples=doc,
        candidate=summary,
        validated_pair_library_counts=len(values),
        validated_contrast_trials=expected_trials,
        contrasts=endpoints,
    )
    Path(prefix).write_text(json.dumps(results, indent=2) + "\n", encoding="utf8")
    print(
        "PASS",
        len(values),
        "pair-library cells,",
        expected_trials,
        "contrast trials,",
        summary["full"],
        "and",
        summary["fast"],
    )


def main():
    if not __debug__:
        raise SystemExit("Run without -O or PYTHONOPTIMIZE to enable verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--cli", default="mirarmaudit")
    parser.add_argument("--refs", type=Path)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    work = args.work
    raw, slices = work / "reads", work / "slices"
    for path in (raw, slices):
        path.mkdir(exist_ok=True, parents=True)
    manifest = ["sample\tgroup\tpath"]
    for sample, row in RECORDS.items():
        block = slices / (sample + ".gz")
        if not block.exists() and args.fetch:
            request = Request(
                "https://" + row["fastq_ftp"], headers={"Range": "bytes=0-4194303"}
            )
            with urlopen(request, timeout=120) as response:
                assert response.status == 206
                assert (
                    response.headers.get("Content-Range")
                    == f"bytes 0-4194303/{row['fastq_bytes']}"
                )
                data = response.read(4194304)
            assert hashlib.sha256(data).hexdigest() == row["slice_sha256"]
            with block.open("xb") as out:
                out.write(data)
        assert sha(block) == row["slice_sha256"], sample
        fq = raw / (sample + ".fastq")
        if not fq.exists():
            with gzip.open(block, "rb") as src, fq.open("xb") as out:
                for _ in range(125000 * 4):
                    out.write(src.readline())
        assert sha(fq) == row["fastq_sha256"], sample
        manifest.append(f"{sample}\t{row['group']}\t{fq.name}")
    if not args.verify_only:
        sheet = work / "samples.tsv"
        content = "\n".join(manifest) + "\n"
        if sheet.exists():
            assert sheet.read_text(encoding="utf-8-sig") == content
        else:
            sheet.write_bytes(content.encode("utf8"))
        cmd = [
            args.cli,
            "run",
            "--samples",
            str(sheet),
            "--input",
            str(raw),
            "--species",
            "human",
            "--adapter",
            "auto",
            "--contrast",
            "HEK293T",
            "HeLa",
            "--out",
            str(work / "run"),
        ]
        if args.refs:
            cmd += ["--refs", str(args.refs)]
        subprocess.run(cmd, check=True)
    verify(work / "run", work / "verification.json", raw, RECORDS)


if __name__ == "__main__":
    main()
