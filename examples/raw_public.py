"""Replay the eight ENA FASTQ controls of GSE94585. Requires three public study tables."""
import argparse
import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import sys
import urllib.request
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "armcheck"))
import mirarmaudit as m


def check(ok, message):
    if not ok:
        raise ValueError(message)


def extract(job):
    row, blocks, cache, raw, fetch = job
    run = row["SRR"]
    check(re.fullmatch(r"SRR[0-9]{7}", run), "Unexpected accession")
    path = cache / (run + ".fastq.gz")
    if not path.exists() and fetch:
        url = f"https://ftp.sra.ebi.ac.uk/vol1/fastq/{run[:6]}/00{run[-1]}/{run}/{path.name}"
        with urllib.request.urlopen(url, timeout=180) as source, path.open("xb") as output:
            shutil.copyfileobj(source, output, 1 << 20)
    with path.open("rb") as source:
        check(hashlib.file_digest(source, "md5").hexdigest() == row["source_md5"], run + " MD5")
    target = raw / path.name
    check(len(blocks) == 4, run + " windows")
    last = total = 0
    with gzip.open(path, "rb") as source, target.open("xb") as f:
        with gzip.GzipFile(filename="", fileobj=f, mode="wb", compresslevel=1, mtime=0) as out:
            stream = zip(source, source, source, source)
            for block in blocks:
                start = int(block["start"])
                skip = start - 1 - last
                last = int(block["last"])
                length = last - start + 1
                check(skip >= 0 and length == int(block["examined"]), run + " window coordinates")
                count = 0
                for record in islice(stream, skip, skip + length):
                    out.write(b"".join(record))
                    count += 1
                check(count == length, run + " truncated block")
                total += count
    return run, total, m.sha(target)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("orientation", "cache", "work"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--fetch", action="store_true", help="Download missing ENA files to the cache")
    p.add_argument("--refs", type=Path, help="Offline miRBase 23.1 mature.fa and hairpin.fa folder")
    stage = p.add_mutually_exclusive_group()
    stage.add_argument("--extract-only", action="store_true")
    stage.add_argument("--reuse", action="store_true", help="Use previously extracted windows after SHA-256 checks")
    a = p.parse_args()
    w = a.work
    raw = w / "windows"
    run_rows = [r for r in m.tab(a.orientation / "runs.tsv", "SRR source protocol source_md5")
                if r["source"] == "ENA_FASTQ"]
    check(len(run_rows) == len({r["SRR"] for r in run_rows}) == 8, "Expected eight ENA runs")
    blocks = list(m.tab(a.orientation / "windows.tsv", "SRR start last examined"))
    ids = [r["SRR"] for r in run_rows]
    if not a.reuse:
        raw.mkdir(parents=True, exist_ok=False)
        a.cache.mkdir(parents=True, exist_ok=True)
        tasks = [(r, [b for b in blocks if b["SRR"] == r["SRR"]], a.cache, raw, a.fetch)
                 for r in run_rows]
        with ProcessPoolExecutor(a.jobs) as pool:
            checks = list(pool.map(extract, tasks))
        m.emit(w / "windows.tsv", "sample reads sha256", checks)
        # This is a technical check of read processing. No cross-protocol group inference.
        m.emit(w / "samples.tsv", "sample group path", ((s, "standards", s + ".fastq.gz") for s in ids))
    if a.extract_only:
        return
    traces = list(m.tab(w / "windows.tsv", "sample reads sha256"))
    check([r["sample"] for r in traces] == ids, "Run list changed")
    for row in traces:
        check(m.sha(raw / (row["sample"] + ".fastq.gz")) == row["sha256"], "Window file changed")
    out = w / "analysis"
    cmd = [sys.executable, "-B", str(ROOT / "armcheck" / "mirarmaudit.py"), "run",
           "--input", str(raw), "--samples", str(w / "samples.tsv"), "--out", str(out)]
    if a.refs:
        cmd += ["--refs", str(a.refs)]
    subprocess.run(cmd, check=True)
    target = {(r["SRR"], r["sequence"]): int(r["primary"]) for r in m.tab(
        a.orientation / "direct_counts.tsv", "SRR sequence primary") if r["SRR"] in ids}
    check(len(target) == 334 * 8, "Expected 334 sequences per run")
    qc = {r["sample"]: r for r in m.tab(out / "qc.tsv", "sample reads retained adapter")}
    results = []
    for row, trace in zip(run_rows, traces):
        s = row["SRR"]
        r = qc[s]
        check(r["reads"] == trace["reads"] and int(r["retained"]) == 500000, s + " depth")
        expected = {"NEBNext": "AGATCGGAAGAG", "TruSeq": "TGGAATTCTCGG"}[row["protocol"]]
        check(r["adapter"] == expected, s + " adapter")
        counts = {k: n for k, n in m.records(out / "counts" / (s + ".tsv"), "tsv")}
        cells = [(n, counts.get(seq, 0)) for (rid, seq), n in target.items() if rid == s]
        check(len(cells) == 334 and all(n == value for n, value in cells), s + " count mismatch")
        results.append((s, row["protocol"], r["reads"], r["adapter"], r["retained"],
                        len(cells), sum(n for n, _ in cells), row["source_md5"], trace["sha256"]))
    m.emit(w / "validated.tsv",
           "sample protocol raw_reads adapter retained matching_cells summed_target_reads source_md5 windows_sha256",
           results)
    stats = {"libraries": len(results), "raw": sum(int(r[2]) for r in results),
             "retained": sum(int(r[4]) for r in results), "matching_cells": sum(r[5] for r in results),
             "target_reads": sum(r[6] for r in results)}
    (w / "validation.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    print(stats)


if __name__ == "__main__":
    main()
