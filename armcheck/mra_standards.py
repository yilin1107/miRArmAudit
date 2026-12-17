"""Reproduce coverage and median errors for the GSE94585 synthetic standards."""

import argparse
import csv
import hashlib
import io
import json
import math
import tempfile
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import median
from xml.etree import ElementTree as ET

import mirarmaudit
from mirarmaudit import VERSION

REPOSITORY = "rspengle/CrossU01_exRNA_Manuscript2017"
COMMIT = "e055602f59d3ff76ee051d59d7ebfd9b90028686"
METADATA = "data/20170830_CrossU01_Metadata_Cleaned.txt"
ANNOTATION = "data/ratiometric.sequence.annotations.txt"
META_SHA256 = "dc5a647abe2b18e6fc14947009c99ccc4fb0dfa12094099824b127614edfde93"
INPUT_SHA256 = "e98416cc6f34f0c076a27404c97d459932aa34842d017957b8e7193151cc3c4a"
RESULT_SHA256 = "517387934d3ed6cb490ebbfa4a47089a55853626fc364cacb61a457c6eb5899c"
MINIMUM = 10
CROSSED = [
    (lab, method) for lab in ("Lab2", "Lab4", "Lab5") for method in ("4N_B", "NEBNext", "TruSeq")
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(records):
    """Hash sorted records with compact JSON and ASCII escaping."""
    return hashlib.sha256(json.dumps(sorted(records), separators=(",", ":")).encode()).hexdigest()


def rows(data):
    return csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t")


def read_source(name, upstream):
    require(
        name.startswith("data/") and ".." not in name and not set(name) & set("\\:"),
        "Invalid upstream path",
    )
    if upstream is not None:
        return (upstream / name).read_bytes()
    path = urllib.parse.quote(name, safe="/")
    bases = (
        f"https://raw.githubusercontent.com/{REPOSITORY}/{COMMIT}/",
        f"https://cdn.jsdelivr.net/gh/{REPOSITORY}@{COMMIT}/",
    )
    for attempt in range(4):
        try:
            with urllib.request.urlopen(bases[attempt % 2] + path, timeout=25) as response:
                require(response.url.startswith("https://"), "HTTPS required")
                return response.read()
        except OSError:
            if attempt == 3:
                raise
            time.sleep(attempt + 1)


def inputs(upstream):
    """Validate metadata before using any of its paths. Then check all 225 byte strings."""
    data = {METADATA: read_source(METADATA, upstream)}
    require(
        hashlib.sha256(data[METADATA]).hexdigest() == META_SHA256,
        "Metadata checksum differs. Use an unmodified checkout with original line endings.",
    )
    selected = [
        r
        for r in rows(data[METADATA])
        if r["pool.ID"] in ("SynthA", "SynthB") and r["file.type"] == "CalibratorCounts"
    ]
    paths = [r["file.path"].removeprefix("./") for r in selected]
    require(
        len(set(paths)) == len(paths) == 223
        and all(p.startswith("data/calibrator_mapped/") for p in paths),
        "Unexpected count file list",
    )
    files = [ANNOTATION, *paths]
    with ThreadPoolExecutor(max_workers=8) as pool:
        payloads = pool.map(lambda f: read_source(f, upstream), files)
        data.update(zip(files, payloads, strict=True))
    fingerprint = digest((key, hashlib.sha256(raw).hexdigest()) for key, raw in data.items())
    require(fingerprint == INPUT_SHA256, "Input checksum differs from the pinned release")
    return data, selected


def libraries(data, selected):
    """The pool labels in cleaned metadata include the authors' corrections."""
    cells = defaultdict(lambda: defaultdict(Counter))
    for r in selected:
        key = r["Lab"], r["lib.method.detail"]
        counts = cells[key][r["pool.ID"], r["replicate"]]
        raw = data[r["file.path"].removeprefix("./")]
        for line in raw.decode("ascii").splitlines():
            n, identifier = line.split()
            require(n.isdigit(), "Invalid mapped count")
            counts[identifier] += int(n)
    return cells


def references(annotation):
    targets = {r["ratio.seqID"]: r for r in rows(annotation)}
    pairs = sorted(k[:-3] for k in targets if k.endswith("-5p") and k[:-3] + "-3p" in targets)

    def ratio(name):
        r = targets[name]
        return float(r["ratio.A"].removesuffix("x")) / float(r["ratio.B"].removesuffix("x"))

    truth = {p: math.log2(ratio(p + "-5p") / ratio(p + "-3p")) for p in pairs}
    return targets, truth


def estimate(cells, targets, truth):
    """Run the same contrast as the command-line tool separately in each setting."""
    errors = {}
    with tempfile.TemporaryDirectory(prefix="standards-") as tmp:
        panel = Path(tmp) / "panel.tsv"
        mirarmaudit.emit(
            panel,
            "pair arm rule sequence",
            [
                (p, a, "standard", targets[p + "-" + a]["sequence"])
                for p in truth
                for a in ("5p", "3p")
            ],
        )
        for i, (cell, libs) in enumerate(sorted(cells.items())):
            folder = Path(tmp) / str(i)
            folder.mkdir()
            manifest = []
            for j, ((group, _), counts) in enumerate(sorted(libs.items())):
                name = f"library{j}"
                dest = folder / (name + ".tsv")
                mirarmaudit.emit(
                    dest,
                    "sequence count",
                    [(r["sequence"], counts[r["new.seqID"]]) for r in targets.values()],
                )
                manifest.append([name, group, dest.name])
            mirarmaudit.emit(folder / "manifest.tsv", "sample group path", manifest)
            mirarmaudit.run(
                argparse.Namespace(
                    panel=panel,
                    manifest=folder / "manifest.tsv",
                    out=folder / "audit",
                    minimum=MINIMUM,
                    shared="allow",
                    contrast=["SynthA", "SynthB"],
                    format="tsv",
                )
            )
            effects = rows((folder / "audit/effects.tsv").read_bytes())
            errors[cell] = {
                r["pair"]: abs(float(r["difference"]) - truth[r["pair"]])
                for r in effects
                if r["eligible"] == "1"
            }
    return errors


def summarize(errors, subset):
    common = set.intersection(*(set(errors[cell]) for cell in subset))
    shared = set.intersection(*(set(d) for d in errors.values()))
    require(common, "No pairs shared across the selected settings")
    coverage = [(lab, protocol, len(values)) for (lab, protocol), values in sorted(errors.items())]
    medians = [
        (
            lab,
            protocol,
            len(common),
            format(median(errors[lab, protocol][p] for p in common), ".7f"),
        )
        for lab, protocol in subset
    ]
    signature = digest(
        [("available", *r, "") for r in coverage] + [("cross9", *r) for r in medians]
    )
    return coverage, medians, len(shared), signature


def chart(path, coverage, medians, pair_count, full_common):
    """Draw coverage and error panels without external plotting dependencies."""
    svg = ET.Element(
        "svg",
        xmlns="http://www.w3.org/2000/svg",
        viewBox="0 0 1120 586",
        width="1120",
        height="586",
        role="img",
    )
    ET.SubElement(svg, "title").text = "Synthetic standards across laboratories and protocols"
    ET.SubElement(svg, "desc").text = (
        "Left, pairs with support on both arms. Right, absolute errors on the matched panel. "
        "See coverage.tsv and errors.tsv for exact values."
    )
    ink, muted, wine = "#242628", "#545757", "#80304b"

    def draw(tag, **attrs):
        return ET.SubElement(svg, tag, {k.replace("_", "-"): str(v) for k, v in attrs.items()})

    def text(x, y, value, size=14, anchor="start", bold=False, color=ink):
        draw(
            "text",
            x=x,
            y=y,
            font_family="Arial, Helvetica, sans-serif",
            font_size=size,
            font_weight="bold" if bold else "normal",
            text_anchor=anchor,
            fill=color,
        ).text = str(value)

    draw("rect", width=1120, height=586, fill="white")
    text(30, 43, "GSE94585   /   Synthetic standards", 24, bold=True)
    text(
        30,
        72,
        "Published mapped counts   ·   SynthA minus SynthB   ·   Minimum 10 counts per arm in every library",
        15,
        color=muted,
    )
    draw("line", x1=30, x2=1090, y1=94, y2=94, stroke=ink)
    text(30, 133, f"A   Eligible pairs out of {pair_count}", 19, bold=True)
    text(627, 133, f"B   Median absolute error on {medians[0][2]} shared pairs", 19, bold=True)
    hits = {(lab, protocol): n for lab, protocol, n in coverage}
    labs = sorted({r[0] for r in coverage})
    protocols = sorted({r[1] for r in coverage})
    selected = {(r[0], r[1]) for r in medians}
    text(30, 174, "Protocol", bold=True)
    for i, lab in enumerate(labs):
        text(160 + 46 * i, 174, lab, 13, "middle", True)
    for j, protocol in enumerate(protocols):
        y = 205 + 35 * j
        text(30, y + 5, protocol)
        for i, lab in enumerate(labs):
            x = 160 + 46 * i
            n = hits.get((lab, protocol))
            if n is None:
                text(x, y + 5, "–", 14, "middle", color=muted)
                continue
            chosen = (lab, protocol) in selected
            shade = max(0, min(1, 2 * n / pair_count - 1))
            fill = "#" + "".join(f"{round(248 - shade * k):02x}" for k in (125, 191, 166))
            draw(
                "rect",
                x=x - 21,
                y=y - 16,
                width=42,
                height=32,
                fill=fill,
                stroke=ink if chosen else "none",
                stroke_width=2,
            )
            text(x, y + 5, n, 14, "middle", chosen, "white" if shade > 0.68 else "black")
    text(30, 535, "Outlined settings enter B. Dashes mark unobserved settings.", 14, color=muted)
    text(
        30, 560, f"{full_common} pairs pass across all {len(coverage)} settings.", 14, color=muted
    )

    text(627, 174, "Lab", bold=True)
    text(698, 174, "Protocol", bold=True)
    text(1090, 174, "Error", 14, "end", True)
    for k in range(5):
        x = 790 + 60 * k
        draw("line", x1=x, x2=x, y1=188, y2=501, stroke="#ddddda")
        text(x, 525, f"{k / 10:.1f}", 13, "middle", color=muted)
    for j, (lab, protocol, _, value) in enumerate(medians):
        y = 205 + 35 * j
        if not j or lab != medians[j - 1][0]:
            if j:
                draw("line", x1=627, x2=1090, y1=y - 18, y2=y - 18, stroke="#bbbdbd")
            text(627, y + 5, lab, bold=True)
        text(698, y + 5, protocol)
        x = 790 + 600 * float(value)
        draw("line", x1=790, x2=x, y1=y, y2=y, stroke="#8f9291", stroke_width=1.5)
        draw("circle", cx=x, cy=y, r=5, fill=wine)
        text(1090, y + 5, format(float(value), ".3f"), 14, "end")
    text(910, 560, "Median absolute error (log₂ units)", 14, "middle", color=muted)
    ET.ElementTree(svg).write(path, encoding="utf-8", xml_declaration=True)


def run(out, upstream=None):
    require(not out.exists(), "Choose a new output directory")
    data, selected = inputs(upstream)
    targets, truth = references(data[ANNOTATION])
    require(len(targets) == 334 and len(truth) == 43, "Unexpected number of standards")
    cells = libraries(data, selected)
    totals = Counter(group for libs in cells.values() for group, _ in libs)
    require(
        len(cells) == 25 and totals == {"SynthA": 100, "SynthB": 99},
        "Unexpected laboratory settings or library counts",
    )
    errors = estimate(cells, targets, truth)
    coverage, medians, full_common, fingerprint = summarize(errors, CROSSED)
    require(full_common == 18 and medians[0][2] == 20, "Shared coverage changed")
    require(fingerprint == RESULT_SHA256, "Mismatch in 25 coverage or 9 error values")
    summary = {
        "status": "PASS",
        "version": VERSION,
        "study": "GSE94585",
        "upstream_repository": REPOSITORY,
        "upstream_commit": COMMIT,
        "input_sha256": INPUT_SHA256,
        "upstream_files": len(data),
        "mapped_count_files": len(selected),
        "libraries": sum(totals.values()),
        "libraries_by_pool": dict(totals),
        "oligos": len(targets),
        "pairs": len(truth),
        "minimum": MINIMUM,
        "settings": len(coverage),
        "all_setting_common": full_common,
        "crossed_settings": len(medians),
        "crossed_common": medians[0][2],
        "comparison_sha256": fingerprint,
        "error_decimal_places": 7,
        "note": (
            "Lab7 4N_NEXTflex SynthA replicate 4 has a provisional run link. "
            "The analysis uses the published count file. No accession lookup is required."
        ),
    }
    out.mkdir(parents=True)
    mirarmaudit.emit(out / "coverage.tsv", "lab protocol eligible_pairs", coverage)
    mirarmaudit.emit(
        out / "errors.tsv", "lab protocol shared_pairs median_absolute_error", medians
    )
    chart(out / "standards.svg", coverage, medians, len(truth), full_common)
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=VERSION)
    parser.add_argument("--out", required=True, type=Path, help="New output directory.")
    parser.add_argument(
        "--upstream",
        type=Path,
        help="Local root of the pinned source repository. Otherwise use HTTPS.",
    )
    args = parser.parse_args()
    try:
        result = run(args.out, args.upstream)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(
        f"Verified {result['settings']} coverage counts and {result['crossed_settings']} median "
        f"errors. See {args.out / 'standards.svg'}"
    )


if __name__ == "__main__":
    main()
