"""Make an entirely artificial example and optionally run the source-tree commands."""

import argparse
import csv
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
# Arbitrary repeated motifs plus a final base. Each reference has length 19.
ALPHA5 = "AAACCC" * 3 + "A"
ALPHA3 = "GGGTTT" * 3 + "G"
BETA5 = "AC" * 9 + "A"
BETA3 = "CT" * 9 + "C"
LINK = "GTCAGTA"
TAIL = "TGA"
LIBRARIES = (
    # ID, group, Alpha 5p, Alpha 3p, 5p+1, 5p+2, Beta 5p, Beta 3p, 3p-1
    ("red1", "red", 10, 16, 6, 6, 15, 10, 9),
    ("red2", "red", 10, 16, 7, 0, 15, 10, 0),
    ("blue1", "blue", 12, 16, 0, 0, 10, 10, 0),
    ("blue2", "blue", 12, 16, 0, 0, 2, 10, 0),
)


def tsv(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def make_inputs(directory):
    directory.mkdir(parents=True, exist_ok=False)
    tags = (ALPHA5, ALPHA3, ALPHA5 + LINK[:1], ALPHA5 + LINK[:2],
            BETA5, BETA3, BETA3[:-1])
    manifest, blocks = [], []
    for i, (name, group, *counts) in enumerate(LIBRARIES, 1):
        filename = name + ".tsv"
        manifest.append((name, group, filename))
        blocks.append((name, f"block{i}"))
        tsv(directory / filename, "sequence count", zip(tags, counts, strict=True))
    tsv(directory / "manifest.tsv", "sample group path", manifest)
    tsv(directory / "blocks.tsv", "sample donor", blocks)

    pairs = [("toy-Alpha", ALPHA5, ALPHA3), ("toy-Beta", BETA5, BETA3)]
    mature = "".join(f">{k}-5p\n{a}\n>{k}-3p\n{b}\n" for k, a, b in pairs)
    precursor = "".join(f">{k}\n{a}{LINK}{b}{TAIL}\n" for k, a, b in pairs)
    (directory / "mature.fa").write_text(mature, encoding="ascii", newline="\n")
    (directory / "precursor.fa").write_text(precursor, encoding="ascii", newline="\n")
    reverse = ALPHA5.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    tsv(directory / "background.tsv", "name sequence",
        [("direct", ALPHA5), ("reverse", reverse)])


def invoke(script, *args):
    subprocess.run([sys.executable, "-B", str(ROOT / script), *args], check=True)


def run_example(out):
    mature = out / "mature.fa"
    manifest = out / "manifest.tsv"
    panel = out / "built" / "panel.tsv"
    invoke("armcheck/panel_from_fasta.py", "--fasta", "exact", mature,
           "--out", out / "exact.tsv")
    invoke("armcheck/custom_panel.py", "--mature", mature,
           "--hairpin", out / "precursor.fa", "--manifest", manifest,
           "--out", out / "built")
    # miRBase is the built-in label for the FASTA reference. Both inputs are artificial.
    invoke("armcheck/mirarmaudit.py", "--panel", panel, "--manifest", manifest,
           "--variants", "miRBase", "pool", "--contrast", "red", "blue",
           "--out", out / "audit")
    invoke("armcheck/rank_omissions.py", "--run", out / "audit",
           "--out", out / "rank")
    invoke("armcheck/strand_audit.py", "--panel", out / "exact.tsv",
           "--background", out / "background.tsv", "--out", out / "flags.tsv")
    for screen in ("all", "local-top1"):
        invoke("local_screen.py", "--panel", panel, "--manifest", manifest,
               "--rules", "miRBase", "pool", "--donors", out / "blocks.tsv",
               "--screen", screen, "--out", out / screen)
    print(f"Report: {out / 'audit' / 'report.html'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="New directory for inputs and results")
    parser.add_argument("--inputs-only", action="store_true", help="Skip all analysis commands")
    args = parser.parse_args()
    try:
        make_inputs(args.directory)
    except FileExistsError:
        parser.error("Choose a new directory. Existing files will not be overwritten.")
    if not args.inputs_only:
        run_example(args.directory)


if __name__ == "__main__":
    main()
