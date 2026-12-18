"""Recover exact synthetic insert counts from 4N_B full runs. No molecule deduplication."""

import argparse
import csv
import gzip
import hashlib
import json
import re
import subprocess
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor

from get_reads import CACHE, D, md5, read, subset

SRA = D / "sra"
RES = D / "counts"
QC = D / "run_checks"
ADAPTER = b"TGGAATTCTCGG"
BAD = re.compile(b"[^ACGT]")
OLIGOS = D.parent / "study" / "oligos.tsv"


def sha(p):
    with p.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def save(path, rows):
    tmp = path.with_suffix(".new")
    with tmp.open("w", encoding="ascii", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def process(r, tool):
    rid = r["run_accession"]
    out = RES / (rid + ".tsv")
    key = QC / (rid + ".json")
    oligos = {row["sequence"].encode("ascii") for row in read(OLIGOS)}
    if len(oligos) != 334:
        raise ValueError("expected 334 oligos")
    if key.exists() and out.exists():
        rec = json.loads(key.read_text())
        if (
            rec["output_sha256"] == sha(out)
            and rec.get("validated_headers") == 1
            and rec["oligos_sha256"] == sha(OLIGOS)
            and rec["records"] == int(r["read_count"])
        ):
            return rec
    g = CACHE / (rid + ".fastq.gz")
    arc = SRA / (rid + ".sra")
    if arc.is_file():
        src = "NCBI_SRA"
        meta = json.loads((SRA / (rid + ".json")).read_text())
        if (
            arc.stat().st_size != meta["size"]
            or md5(arc) != meta["md5"]
            or meta["accession"] != rid
        ):
            raise ValueError("bad archive " + rid)
        dg = meta["md5"]
        path = SRA / (rid + ".verified.fastq")
        scratch = SRA / ("work_" + rid)
        scratch.mkdir(exist_ok=True)
        subprocess.run(
            [
                tool,
                "--threads",
                "2",
                "-t",
                "./" + scratch.name,
                "-f",
                "-o",
                path.name,
                "./" + arc.name,
            ],
            cwd=SRA,
            check=True,
        )

        def stream():
            return path.open("rb")
    elif g.exists():
        src = "ENA_FASTQ"
        dg = r["fastq_md5"]
        if md5(g) != dg:
            raise ValueError("bad compressed FASTQ " + rid)

        def stream():
            return gzip.open(g, "rb")
    else:
        raise FileNotFoundError(rid)
    hits = Counter()
    no_adapter = outside = ambiguous = kept = records = 0
    prefix = ("@" + rid + ".").encode()
    with stream() as f:
        for h in f:
            line = next(f).rstrip(b"\r\n")
            spacer = next(f)
            q = next(f).rstrip(b"\r\n")
            if not h.startswith(prefix) or spacer[:1] != b"+" or len(line) != len(q):
                raise ValueError(f"bad read {rid} {records + 1}")
            records += 1
            j = line.find(ADAPTER)
            if j < 0:
                no_adapter += 1
            elif not 25 <= j <= 38:
                outside += 1
            else:
                insert = line[4 : j - 4]
                if BAD.search(insert):
                    ambiguous += 1
                else:
                    kept += 1
                    if insert in oligos:
                        hits[insert] += 1
    if (
        records != int(r["read_count"])
        or no_adapter + outside + ambiguous + kept != records
        or not hits
    ):
        raise ValueError(
            f"Unexpected QC {rid} {records} {no_adapter} {outside} {ambiguous} {kept} {sum(hits.values())}"
        )
    save(out, [{"sequence": s.decode(), "count": hits[s]} for s in sorted(hits)])
    rec = {
        "sample": rid,
        "lab": r["lab"],
        "method": r["method"],
        "pool": r["pool"],
        "records": records,
        "retained": kept,
        "no_adapter": no_adapter,
        "outside_length": outside,
        "ambiguous": ambiguous,
        "source": src,
        "source_md5": dg,
        "validated_headers": 1,
        "standard_matches": sum(hits.values()),
        "standards_observed": len(hits),
        "output_sha256": sha(out),
        "oligos_sha256": sha(OLIGOS),
    }
    key.write_text(json.dumps(rec, indent=2))
    print(
        rid,
        records,
        kept,
        rec["standard_matches"],
        rec["standards_observed"],
        flush=True,
    )
    return rec


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sra-tool", default="fasterq-dump")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument(
        "--wait", type=int, default=0, help="Seconds to wait for downloads"
    )
    args = parser.parse_args()
    RES.mkdir(exist_ok=True)
    QC.mkdir(exist_ok=True)
    rows = subset()
    t = time.monotonic()
    todo = {r["run_accession"]: r for r in rows}
    have = []
    with ProcessPoolExecutor(args.workers) as ex:
        jobs = []
        while todo or jobs:
            for rid in list(todo):
                if (CACHE / (rid + ".fastq.gz")).is_file() or (
                    SRA / (rid + ".sra")
                ).is_file():
                    jobs.append(ex.submit(process, todo.pop(rid), args.sra_tool))
            for f in jobs.copy():
                if f.done():
                    have.append(f.result())
                    jobs.remove(f)
            if todo and time.monotonic() - t > args.wait:
                raise RuntimeError(sorted(todo))
            if todo or jobs:
                time.sleep(2)
    save(D / "qc.tsv", sorted(have, key=lambda d: d["sample"]))
    print(
        "Completed 4N_B",
        len(have),
        sum(r["records"] for r in have),
        sum(r["retained"] for r in have),
    )


if __name__ == "__main__":
    main()
