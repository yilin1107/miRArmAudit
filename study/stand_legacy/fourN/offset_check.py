"""Independent spot check of the fixed 4N_B overhang rule using a prefix of each public run."""

import gzip
from collections import Counter

from quantify import CACHE, OLIGOS, SRA, D, read, save


def main():
    oligos = {r["sequence"].encode() for r in read(OLIGOS)}
    rows = []
    for rec in read(D / "qc.tsv"):
        rid = rec["sample"]
        totals = Counter()
        with (
            (SRA / (rid + ".verified.fastq")).open("rb")
            if rec["source"] == "NCBI_SRA"
            else gzip.open(CACHE / (rid + ".fastq.gz"), "rb")
        ) as f:
            for _ in range(100000):
                next(f)
                s = next(f).strip()
                next(f)
                next(f)
                flank, marker, _ = s.partition(b"TGGAATTCTCGG")
                if not marker:
                    continue
                totals["adapter"] += 1
                for k in (2, 3, 4, 5, 6):
                    insert = flank[k:-k]
                    if 17 <= len(insert) <= 30 and insert in oligos:
                        totals["trim_" + str(k)] += 1
        rows.append(
            dict(
                sample=rid,
                records=100000,
                adapter=totals["adapter"],
                **{f"trim_{k}": totals[f"trim_{k}"] for k in (2, 3, 4, 5, 6)},
            )
        )
    save(D / "offset_check.tsv", rows)
    assert all(
        r["trim_4"] > max(r["trim_2"], r["trim_3"], r["trim_5"], r["trim_6"])
        for r in rows
    )
    print(
        "4N_B check, all runs have greatest target recovery with four-base overhangs."
    )


if __name__ == "__main__":
    main()
