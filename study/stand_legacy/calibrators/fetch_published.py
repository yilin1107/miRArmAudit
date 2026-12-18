"""Retrieve only pinned metadata, sequence definitions and 223 published calibrator alignments."""

import csv
import hashlib
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "cache"
COMMIT = "e055602f59d3ff76ee051d59d7ebfd9b90028686"
REPO = "rspengle/CrossU01_exRNA_Manuscript2017"
META = "data/20170830_CrossU01_Metadata_Cleaned.txt"
ANNOT = "data/ratiometric.sequence.annotations.txt"


def sha(b):
    return hashlib.sha256(b).hexdigest()


def check(v, msg):
    if not v:
        raise ValueError(msg)


def rows(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(p, vals):
    with p.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=list(vals[0]), delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(vals)


def get_pins():
    t = ROOT / "source_pins.tsv"
    check(
        sha(t.read_bytes().replace(b"\r\n", b"\n"))
        == "755b74e8cc185e46136670d89fc70981b69a77b21184c0a567247964a114f6ac",
        "Changed source pin table",
    )
    pins = {r["path"]: r for r in rows(t)}
    check(len(pins) == 225, "Expected 225 pinned source files")
    return pins


def blob_ok(data, r):
    return (
        len(data) == int(r["bytes"])
        and hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest() == r["git_blob"]
    )


def get_one(r):
    d = CACHE / r["git_blob"]
    if d.exists():
        check(blob_ok(d.read_bytes(), r), "Cached file failed validation " + r["path"])
        return
    path = urllib.parse.quote(r["path"], safe="/")
    sources = [
        "https://raw.githubusercontent.com/" + REPO + "/" + COMMIT + "/" + path,
        "https://cdn.jsdelivr.net/gh/" + REPO + "@" + COMMIT + "/" + path,
    ]
    for attempt in range(4):
        try:
            with urllib.request.urlopen(sources[attempt % 2], timeout=20) as f:
                data = f.read()
            check(blob_ok(data, r), "Git object validation failed")
            d.write_bytes(data)
            return
        except Exception as e:
            if attempt == 3:
                raise RuntimeError(f"{r['path']}: {e}") from e
            time.sleep(2**attempt)


def fetch():
    pins = get_pins()
    CACHE.mkdir(exist_ok=True)
    failures = []
    with ThreadPoolExecutor(10) as e:
        jobs = [e.submit(get_one, r) for r in pins.values()]
        for i, j in enumerate(as_completed(jobs), 1):
            try:
                j.result()
            except (RuntimeError, ValueError, OSError) as err:
                failures.append(str(err))
                print(err, file=sys.stderr, flush=True)
            if i % 25 == 0:
                print(f"{i}/{len(jobs)} complete", flush=True)
    check(not failures, "Unverified source files. Re-run to resume missing downloads.")
    return pins


if __name__ == "__main__":
    fetch()
