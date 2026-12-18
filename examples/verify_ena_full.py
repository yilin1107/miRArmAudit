"""Validate the complete MDA-MB-231 cell-line file SRR12463631 from ENA."""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import urlopen

SAMPLE = "SRR12463631"
URL = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR124/031/SRR12463631/SRR12463631.fastq.gz"
SHA = "a231937991319e70ba64967e93cf3935a13c3f7bbb6c8c18e446a8ffd5c31ebc"
MD5 = "f2f441accc8f359d1f9a7d76afe59026"
COUNTS = "ca4131fca4148576184be2b1f735b10b2c24e689562d0824d63a98e8ffa1ffdf"


def read(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    if not __debug__:
        raise SystemExit("Enable assertions to run the verifier.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--refs", type=Path)
    parser.add_argument("--cli", default="mirarmaudit")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    work = args.work
    work.mkdir(parents=True, exist_ok=True)
    raw = work / (SAMPLE + ".fastq.gz")
    if args.fetch and not raw.exists():
        with urlopen(URL, timeout=120) as response:
            data = response.read(13052735)
        assert hashlib.sha256(data).hexdigest() == SHA
        with raw.open("xb") as out:
            out.write(data)
    data = raw.read_bytes()
    assert len(data) == 13052734
    assert (
        hashlib.md5(data).hexdigest() == MD5 and hashlib.sha256(data).hexdigest() == SHA
    )
    run = work / "run"
    if not args.verify_only:
        sheet = work / "samples.tsv"
        text = "sample\tgroup\nSRR12463631\tMDA-MB-231\n"
        if sheet.exists():
            assert sheet.read_text(encoding="utf-8-sig") == text
        else:
            sheet.write_bytes(text.encode("utf-8"))
        cmd = [
            args.cli,
            "run",
            "--input",
            str(work),
            "--samples",
            str(sheet),
            "--species",
            "human",
            "--adapter",
            "auto",
            "--out",
            str(run),
        ]
        if args.refs:
            cmd += ["--refs", str(args.refs)]
        subprocess.run(cmd, check=True)
    info = json.loads((run / "run.json").read_text(encoding="utf-8"))
    assert info["version"] == "0.5.0" and info["panel"]["status"]["accepted"] == 969
    (qc,) = read(run / "qc.tsv")
    assert qc["adapter"] == "TGGAATTCTCGG" and qc["raw_sha256"] == SHA
    counts = Counter()
    records = 0
    with gzip.open(raw, "rb") as src:
        while src.readline():
            sequence = src.readline().strip()
            assert src.readline().startswith(b"+")
            assert len(sequence) == len(src.readline().strip()) == 50
            records += 1
            insert, motif, _ = sequence.partition(b"TGGAATTCTCGG")
            if (
                motif
                and 17 <= len(insert) <= 30
                and not set(insert).difference(b"ACGT")
            ):
                counts[insert.decode("ascii")] += 1
    assert info["reads"] == records == 653470
    assert info["retained"] == sum(counts.values()) == 377387
    table = run / "counts" / (SAMPLE + ".tsv")
    assert hashlib.sha256(table.read_bytes()).hexdigest() == COUNTS
    assert {r["sequence"]: int(r["count"]) for r in read(table)} == counts
    for mode, tested, events in (("fast", 28, 1), ("full", 165, 2)):
        metrics = info[mode]
        assert metrics["observations"] == 14 and metrics["opposite"] == 3
        assert metrics["tested"] == tested and metrics["events"] == events
        assert metrics["affected"] == 1
        eligibility = read(run / mode / "eligibility.tsv")
        assert len(eligibility) == 969
        assert [r["pair"] for r in eligibility if r["affected"] == "1"] == [
            "hsa-miR-452"
        ]
    report = dict(
        source=URL,
        verified=True,
        md5=MD5,
        sha256=SHA,
        qc=qc,
        fast=info["fast"],
        full=info["full"],
    )
    (work / "verification.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print("PASS", SAMPLE, records, "reads,", sum(counts.values()), "retained")


if __name__ == "__main__":
    main()
