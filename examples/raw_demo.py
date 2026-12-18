"""Build synthetic raw single-end libraries and check the complete offline pipeline."""
import argparse
import csv
import gzip
import json
import math
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "armcheck"))
import mirarmaudit as m

A5, A3 = "ACGACGACGACGACGACG", "CAGCAGCAGCAGCAGCAG"
B5, B3 = "TAGTAGTAGTAGTAGTAG", "CCGCCGCCGCCGCCGCCG"
TRU, NEB, CUSTOM = "TGGAATTCTCGG", "AGATCGGAAGAG", "ACACCTTTGGAA"


def build(out):
    raw = out / "raw"
    raw.mkdir(parents=True, exist_ok=False)
    definitions = [("contrast", "5p", A5, []), ("contrast", "3p", A3, ["T"]),
                   ("tie", "5p", B5, ["C", "CA"]), ("tie", "3p", B3, [])]
    assignments = []
    for pair, arm, s, tails in definitions:
        assignments.extend([("exact", pair, arm, s), ("pool", pair, arm, s)])
        assignments.extend(("pool", pair, arm, s + tail) for tail in tails)
    m.emit(out / "panel.tsv", "rule pair arm sequence", assignments)
    sheet = []
    for i, motif in enumerate([TRU, TRU, NEB, CUSTOM]):
        group = "alpha" if i < 2 else "beta"
        sample = group + str(i % 2 + 1)
        seqs = ([A5]*80 + [A3]*20 + [A3+"T"]*20 + [B5]*10 + [B3]*16 + [B5+"C"]*6 + [B5+"CA"]*6
                if i < 2 else [A5]*60 + [A3]*20 + [B5]*20 + [B3]*20)
        flank = "ACTC" if i == 1 else ""
        tags = [flank + s + flank + motif + "AGA" for s in seqs + ["A", "N"*20, A5]]
        tags.append("T"*20)
        file = sample + (".fastq.gz" if i % 2 else ".fq")
        sheet.append((sample, group, file, "d" + str(i % 2 + 1),
                      len(flank), len(flank), motif if i == 3 else "auto"))
        text = "".join(f"@{sample}_{j}\n{s}\n+\n{quality * len(s)}\n" for j, s in enumerate(tags)
                       for quality in ["!" if j == len(tags)-2 else "I"])
        data = text.encode("ascii")
        if file.endswith(".gz"):
            data = gzip.compress(data, mtime=0)
        (raw / file).write_bytes(data)
    m.emit(out / "samples.tsv", "sample group path donor trim5 trim3 adapter", sheet)


def verify(out):
    a = out / "analysis"
    data = json.loads((a / "run.json").read_text(encoding="utf-8"))
    qc = list(m.tab(a / "qc.tsv", "sample reads retained"))
    by_pair = {r["pair"]: r for r in m.tab(a / "ranges/ranges.tsv", "pair low high changed_trials")}
    r = by_pair["contrast"]
    checks = [
        data["reads"] == 572, data["retained"] == 556, data["common_pairs"] == 2,
        [q["adapter"] for q in qc] == [TRU, TRU, NEB, CUSTOM],
        [int(q["retained"]) for q in qc] == [158, 158, 120, 120],
        all(q[k] == "1" for q in qc for k in "no_adapter outside_length ambiguous low_quality".split()),
        all(data[key]["affected"] == 2 for key in ["full", "fast"]),
        data["full"]["events"] == 4, data["fast"]["events"] == 2,
        math.isclose(float(r["low"]), math.log2(2 / 3)),
        math.isclose(float(r["high"]), math.log2(4 / 3)), r["changed_trials"] == "1",
        by_pair["tie"]["changed_trials"] == "2",
        r["fraction_changed_trials"] == "1",
        float(r["fraction_E"]) == float(r["top2_E"]) == 0,
        math.isclose(float(r["closest"]), math.log2(4 / 3)),
        r["closest_driver"] == r["fraction_closest_driver"] == "3p:1:" + A3 + "T",
        by_pair["tie"]["fraction_closest_abs"] == "0",
        len(by_pair["tie"]["closest_driver"].split("|")) == 2,
        "Fraction difference" in (a / "report.html").read_text(encoding="utf-8"),
    ]
    if not all(checks):
        raise ValueError(f"Synthetic regression failed. Checks: {checks}")
    print("PASS: 572 reads, 556 retained, 2 affected libraries, 4 full and 2 Top 1 events.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--prepare-only", action="store_true")
    root = p.parse_args()
    out = root.out
    if out.exists() and any(out.iterdir()):
        p.error("Choose an empty directory")
    build(out)
    if not root.prepare_only:
        subprocess.run([sys.executable, "-B", str(ROOT / "armcheck/mirarmaudit.py"), "run",
                        "--input", str(out / "raw"), "--samples", str(out / "samples.tsv"),
                        "--panel", str(out / "panel.tsv"), "--out", str(out / "analysis"),
                        "--min-phred", "20", "--paired"], check=True)
        verify(out)


if __name__ == "__main__":
    main()
