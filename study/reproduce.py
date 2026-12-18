"""Run the study from frozen measurements or rebuild the three GEO studies from source.

From the source checkout, install study/requirements.txt. Use an authorized study archive:
    python study/reproduce.py --data ../study_data --out ../results
    python study/reproduce.py --data ../study_data --out ../results_geo --upstream --cache ../geo_cache --reference

Default mode requires no network. It consumes only the 120 geo paths listed in
geo_expected.json under public_projection, plus stand_inputs/ and tables/.
The source checkout provides every script used by the replay.
External alignments, raw-read extraction and wall-clock benchmarking have separate
workflows. This entry point rechecks those measurement records and their accounting.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
SERIES = ("GSE118125", "GSE199533", "GSE57780")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def check(condition, message):
    if not condition:
        raise ValueError(str(message))


def samples(path, key):
    data = read(path)
    result = {x[key]: x for x in data}
    check(len(data) == len(result), f"Duplicate {key} in {path.name}")
    return result


def read_accounting(data):
    """Cross-check archived window and raw FASTQ reports, without opening raw files."""
    orientation = data / "stand_inputs/orientation"
    tables = data / "tables"
    records = samples(tables / "S85_raw_FASTQ.tsv", "sample")
    audit = samples(tables / "S86_raw_QC.tsv", "sample")
    runs = samples(orientation / "runs.tsv", "SRR")
    windows = read(orientation / "windows.tsv")
    counts = read(orientation / "direct_counts.tsv")
    ena = {s for s, r in runs.items() if r["source"] == "ENA_FASTQ"}
    check(records.keys() == audit.keys() == ena and len(ena) == 8, "Raw input identifiers")
    raw = retained = assigned = cells = 0
    adapters = {"TruSeq": "TGGAATTCTCGG", "NEBNext": "AGATCGGAAGAG"}
    for s, row in records.items():
        q, r = audit[s], runs[s]
        blocks = [w for w in windows if w["SRR"] == s]
        ref = [v for v in counts if v["SRR"] == s]
        check(len(blocks) == 4 and row["source_md5"] == r["source_md5"], s + " source")
        check(row["protocol"] == r["protocol"] and
              row["adapter"] == q["adapter"] == adapters[r["protocol"]], s + " adapter")
        check(q["raw_sha256"] == row["windows_sha256"] and
              all(re.fullmatch("[a-f0-9]{64}", q[k]) for k in ("raw_sha256","counts_sha256")),
              s + " digest fields")
        n = sum(int(b["examined"]) for b in blocks)
        keep = sum(int(b["main"]) for b in blocks)
        check(n == int(q["reads"]) == int(row["raw_reads"]), s + " reads examined")
        check(keep == int(q["retained"]) == int(row["retained"]) == 500000, s + " retained")
        check(n == sum(int(q[k]) for k in ("retained","no_adapter","outside_length","ambiguous","low_quality")),
              s + " filtering counts")
        check(0 < int(q["unique"]) <= keep and 0 < int(q["probed"]) <= n, s + " QC")
        check(len(ref) == len({x["sequence"] for x in ref}) == int(row["matching_cells"]) == 334,
              s + " formulated targets")
        total = sum(int(x["primary"]) for x in ref)
        check(total == int(row["summed_target_reads"]) <= keep, s + " target counts")
        raw += n
        retained += keep
        assigned += total
        cells += len(ref)
    return dict(libraries=len(ena), source_records=raw, retained=retained,
                recorded_matching_cells=cells, target_reads=assigned,
                scope="S85 and S86 versus run metadata, sampled intervals and per-run totals. Raw files are not opened.")


def compare_geo_exports(out):
    """Independently match the audit column in the comparator file to each projection."""
    positive = {}
    for t in read(out/"stand/comparators/iso_public.tsv"):
        positive.setdefault((t["series"], t["sample"]), {})[t["sequence"]] = int(t["audit_count"])
    check(len(positive) == 52, "Number of comparator libraries")
    for series in SERIES:
        base = out/"geo/projection"/series
        for row in read(base/"manifest.tsv"):
            j = row["sample"]
            z = {t["sequence"]: int(t["count"]) for t in read(base/(j+".tsv")) if int(t["count"]) > 0}
            check(z == positive.pop((series, j)), "GEO versus comparator: " + j)
    check(not positive, "Missing public projections")
    return 52


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--data", type=Path, required=True, help="Study archive root")
    p.add_argument("--out", type=Path, required=True, help="New or empty directory")
    p.add_argument("--upstream", action="store_true", help="Rebuild the GEO projections from eight public files")
    p.add_argument("--cache", type=Path, help="Input cache, missing files retrieved with --upstream")
    p.add_argument("--reference", action="store_true", help="Download and verify the two pinned synthetic reference files")
    a = p.parse_args()
    if not __debug__:
        p.error("Do not use Python optimization")
    if bool(a.cache) != a.upstream:
        p.error("Use --upstream and --cache together")
    data, out = a.data.resolve(), a.out.resolve()
    tables = data/"tables"
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        p.error("Choose a new or empty output directory")
    out.mkdir(parents=True, exist_ok=True)
    expected = load(HERE/"geo_expected.json")
    report = dict(python=platform.python_version(), upstream=a.upstream,
                  reference=a.reference, stages=[])
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0", MPLBACKEND="Agg")

    def run(script, *args):
        print("Running", script.name, flush=True)
        start = time.perf_counter()
        subprocess.run([sys.executable, "-B", "-X", "utf8", str(script), *map(str,args)], env=env, check=True)
        report["stages"].append(dict(script=script.name, sha256=sha(script),
                                     seconds=round(time.perf_counter()-start, 3)))

    report["raw_check"] = read_accounting(data)
    run(HERE/"figure1_example.py", "--data", data, "--out", out/"f1")
    geosrc = ["--inputs",tables,"--cache",a.cache.resolve()] if a.upstream else ["--from-projections",data/"geo"]
    run(HERE/"geo.py", *geosrc, "--out", out/"geo")
    report["geo"] = load(out/"geo/geo_replay.json")
    for rel, digest in expected["tables"].items():
        check(sha(data/rel) == digest, "Supplied plotting input changed: " + rel)
    standopts = ["--geo",out/"geo"] if a.upstream else []
    if a.reference:
        standopts.append("--reference")
    run(HERE/"stand.py", "--inputs", data/"stand_inputs", "--tables", tables,
        "--out", out/"stand", *standopts)
    report["standards"] = load(out/"stand/verification.json")
    report["matched_public_exports"] = compare_geo_exports(out)
    run(HERE/"plot.py", "--data", data, "--out", out/"figures", "--example", out/"f1")
    report["figure_files"] = {x.name:sha(x) for x in sorted((out/"figures").glob("Fig*"))
                              if x.suffix in {".png",".svg",".pdf"}}
    report["scope"] = ("Recomputed study tables and redrew figures from verified checkpoints. "
                       "Rechecked S83–86. No new alignments or performance measurements.")
    (out/"verification.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    print("Verified GEO tables:",report["geo"]["tables_checked"],
          "standards and comparator tables:",len(report["standards"]["computed_rows"]),
          "figure files:",len(report["figure_files"]))


if __name__ == "__main__":
    main()
