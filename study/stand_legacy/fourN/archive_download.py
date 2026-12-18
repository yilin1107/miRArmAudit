"""NCBI SRA alternative for missing paired-run archives. Cache a verified archive per run."""

import concurrent.futures as cf
import json
import shutil
import sys
import time
from http.client import HTTPException
from urllib.request import Request, urlopen

from get_reads import CACHE, D, md5, subset

SRA = D / "sra"
SRA.mkdir(exist_ok=True)


def fetch(r):
    rid = r["run_accession"]
    p = SRA / (rid + ".sra")
    alt = CACHE / (rid + ".fastq.gz")
    rec = SRA / (rid + ".json")
    for a in range(5):
        if alt.is_file() and not p.exists():
            return
        try:
            if not rec.exists():
                obj = json.load(
                    urlopen(
                        "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=" + rid,
                        timeout=30,
                    )
                )
                meta = next(t for t in obj["result"][0]["files"] if t["type"] == "sra")
                if meta["accession"] != rid:
                    raise ValueError("Invalid accession")
                rec.write_text(json.dumps(meta))
            meta = json.loads(rec.read_text())
            n = meta["size"]
            if p.exists() and md5(p) == meta["md5"]:
                return
            temp = p.with_suffix(".part")
            base = "https://sra-pub-run-odp.s3.amazonaws.com/sra/" + rid + "/" + rid
            begin = time.time()
            while not temp.exists() or temp.stat().st_size < n:
                if alt.is_file():
                    return
                lo = temp.stat().st_size if temp.exists() else 0
                hi = min(n - 1, lo + 24 * 1024 * 1024 - 1)
                with urlopen(
                    Request(base, headers={"Range": f"bytes={lo}-{hi}"}), timeout=75
                ) as x:
                    if (
                        x.status != 206
                        or x.headers["Content-Range"] != f"bytes {lo}-{hi}/{n}"
                    ):
                        raise ValueError("Partial response inconsistent")
                    with temp.open("ab") as f:
                        shutil.copyfileobj(x, f, 512 * 1024)
            if temp.stat().st_size != n or md5(temp) != meta["md5"]:
                temp.replace(SRA / (rid + ".invalid"))
                raise RuntimeError("MD5 mismatch")
            temp.replace(p)
            print(rid, "OK", n, int(time.time() - begin), flush=True)
            return
        except (
            HTTPException,
            OSError,
            ValueError,
            RuntimeError,
            StopIteration,
            KeyError,
        ) as e:
            print(rid, a, repr(e), flush=True)
            time.sleep(2**a)
    return rid


if __name__ == "__main__":
    targets = sorted(subset(), key=lambda x: int(x["fastq_bytes"]))
    with cf.ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 5) as pool:
        missing = [i for i in pool.map(fetch, targets) if i]
    if missing:
        raise RuntimeError(missing)
