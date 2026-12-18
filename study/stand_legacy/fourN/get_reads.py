"""Retrieve a compact, crossed, full-depth panel. Each complete file requires ENA MD5."""

import argparse
import concurrent.futures as cf
import csv
import hashlib
import re
import shutil
import time
from http.client import HTTPException
from pathlib import Path
from urllib.request import Request, urlopen

D = Path(__file__).resolve().parent
CACHE = D / "cache"


def read(p):
    with p.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def md5(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "md5").hexdigest()


def subset():
    r = read(D.parent / "study" / "runs.tsv")
    v = []
    for x in r:
        m = re.search(r": (4N_B)\.(Lab[25])\.(Synth[AB]) ", x["experiment_title"])
        if m:
            v.append(dict(x, method=m[1], lab=m[2], pool=m[3]))
    if len(v) != 16:
        raise ValueError("Expected 16 4N_B 2/5 files")
    v.sort(key=lambda z: (z["run_accession"][-1], z["lab"], z["method"]))
    return v


def get(x):
    rid = x["run_accession"]
    p = CACHE / (rid + ".fastq.gz")
    if p.exists() and md5(p) == x["fastq_md5"]:
        return
    base = "https://" + x["fastq_ftp"]
    n = int(x["fastq_bytes"])
    tmp = CACHE / (rid + ".part")
    for k in range(5):
        try:
            t = time.monotonic()
            start = tmp.stat().st_size if tmp.exists() else 0
            if start < n:
                req = Request(
                    base, headers={"Range": f"bytes={start}-"} if start else {}
                )
                with urlopen(req, timeout=65) as r:
                    if r.status == 206 and not r.headers.get(
                        "Content-Range", ""
                    ).startswith(f"bytes {start}-"):
                        raise ValueError("bad range")
                    with tmp.open("ab" if start and r.status == 206 else "wb") as out:
                        shutil.copyfileobj(r, out, 1024 * 256)
            if tmp.stat().st_size != n:
                raise ValueError("wrong length")
            if md5(tmp) != x["fastq_md5"]:
                tmp.replace(CACHE / (rid + ".mismatch"))
                raise ValueError("wrong MD5")
            tmp.replace(p)
            print(rid, "OK", n, round(time.monotonic() - t, 1), flush=True)
            return
        except (
            HTTPException,
            OSError,
            ValueError,
            RuntimeError,
            StopIteration,
            KeyError,
        ) as e:
            print(rid, k, str(e), flush=True)
            time.sleep(1 + 2**k)
    return rid


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    a = parser.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    with cf.ThreadPoolExecutor(a.workers) as e:
        missing = [s for s in e.map(get, subset()) if s]
    if missing:
        raise RuntimeError(missing)
