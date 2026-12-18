"""Rebuild sequence-count inputs for three human small-RNA GEO series (stdlib only)."""

from __future__ import annotations

import csv
import gzip
import hashlib
import re
import shutil
import tarfile
import time
import urllib.request
from contextlib import ExitStack

SOURCES = {
    "GSE118125": (
        "GSE118125_isomiR_expression_matrix.txt.gz",
        30,
        "cb92efc088de8af6aebb46a5f6d6f38a18fa49ceb3e50b724fa6b4fe8409d5fe",
        "37fb443854ab2995b2aef53ba08d23a87bb5f831e2b61597d42e84e375c30e2e",
    ),
    "GSE199533": (
        "GSE199533_NAFLD_isomiR_sample_miRge3.gff.gz",
        13,
        "80ac7e0838d6f79aaf5a2e1882a449849fb762e3266038958f129e216ef25740",
        "b6d58f34c3ea7769f271609dfc305de8b33bb81c86e7b5761eec0c9ff0b1a022",
    ),
    "GSE57780": (
        "GSE57780_RAW.tar",
        9,
        "b6e484fa6aeb42ed502624daf7d0eefce6ae9b49d21a699de2c2fad1e06d43c4",
        "70d16e25b745b87d1d9e2443842a076d0c604722ee538a2401b601805cb4a727",
    ),
}
PROTOCOL = {
    "mQ": ("miRNeasy", "QIAseq"),
    "mNF": ("miRNeasy", "NEXTflex"),
    "mCT": ("miRNeasy", "CleanTag"),
    "M_Q": ("MagnaZol", "QIAseq"),
    "M_NF": ("MagnaZol", "NEXTflex"),
}
DNA = re.compile("[ACGT]+")
TAB = "\t"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def get(url, digest, dest):
    if not dest.exists():
        temp = dest.with_suffix(dest.suffix + ".part")
        for attempt in range(3):
            try:
                with (
                    urllib.request.urlopen(url, timeout=90) as response,
                    temp.open("wb") as w,
                ):
                    shutil.copyfileobj(response, w)
                check(sha(temp) == digest, f"Source checksum mismatch: {url}")
                temp.replace(dest)
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(3 * (attempt + 1))
    check(sha(dest) == digest, f"Source checksum mismatch: {dest}")


def table(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        out = csv.DictWriter(f, rows[0].keys(), delimiter=TAB, lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def metadata(series, source, n):
    with gzip.open(source, "rt", encoding="utf-8", newline="") as f:
        selected = [
            r for r in csv.reader(f, delimiter=TAB) if r and r[0].startswith("!Sample_")
        ]
    fields = {r[0]: r[1:] for r in selected}
    titles, ids = fields["!Sample_title"], fields["!Sample_geo_accession"]
    check(
        len(set(titles)) == len(set(ids)) == len(ids) == len(titles) == n,
        "metadata shape",
    )
    metadata_rows = []
    for i, (title, gsm) in enumerate(zip(titles, ids)):
        props = dict(
            r[i + 1].split(": ", 1)
            for r in selected
            if r[0] == "!Sample_characteristics_ch1"
        )
        check(re.fullmatch(r"GSM\d+", gsm), "GSM identifier")
        visit = ""
        if series == "GSE118125":
            group, donor, visit = title.rsplit("_", 2)
            extraction, kit = (
                props["rna extraction method"],
                props["small rna library prep kit"],
            )
            check(
                PROTOCOL[group] == (extraction, kit)
                and donor in {"A", "B", "C"}
                and visit in {"1", "2"},
                "Plasma protocol labels",
            )
        elif series == "GSE57780":
            group, donor = title.split("-")
            check(
                donor == props["patient"] and group in {"NORMAL", "TUMOR", "META"},
                "Tissue labels",
            )
            extraction, kit = "Qiazol/miRNeasy", "TruSeq"
        else:
            group, donor = "NAFLD", str(i + 1)
            check(title == props["subject"] == f"patient{donor}", "GFF sample order")
            extraction, kit = "miRNeasy Serum/Plasma Advanced", "QIAseq"
        metadata_rows.append(
            dict(
                sample=gsm,
                group=group,
                title=title,
                donor=donor,
                timepoint=visit,
                extraction=extraction,
                kit=kit,
                source=fields["!Sample_source_name_ch1"][i],
            )
        )
    return metadata_rows


def plasma_matrix(path, samples):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        header = next(f).rstrip().split(TAB)
        check(
            header[0] == "Feature ID"
            and header[6:] == [s["title"] + "_Counts" for s in samples],
            "Plasma count order",
        )
        for line in f:
            row = line.rstrip().split(TAB)
            check(int(row[1]) == len(row[0]), "Length field")
            yield row[0], row[6:]


def gff(path, samples):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter=TAB)
        header = [next(reader)[0] for _ in range(4)]
        check(
            header[-1] == "## COLDATA: " + ",".join(s["donor"] for s in samples),
            "GFF labels",
        )
        for row in reader:
            check(
                len(row) == 9
                and row[1] == "miRBase22"
                and row[2] in {"ref_miRNA", "isomiR"},
                "GFF format",
            )
            tags = dict(
                item.strip().split("=", 1)
                for item in row[-1].split(";")
                if item.strip()
            )
            check(
                tags["Filter"] == "Pass" and tags["Expression"] == tags["Hits"],
                "GFF counts",
            )
            yield tags["Read"], tags["Expression"].split(",")


def collapsed(fileobj):
    with gzip.open(fileobj, "rt", encoding="ascii") as f:
        for header in f:
            label, count = header.split()
            check(label.startswith(">t"), "FASTA header")
            yield next(f).strip(), [count]


def convert(rows, cohort, samples):
    """Unique sequence validation, sparse count export, loss accounting for every library."""
    files = [cohort / "counts" / (s["sample"] + ".tsv") for s in samples]
    audits = [
        dict(
            sample=s["sample"],
            input_reads=0,
            ambiguous_reads=0,
            off_length_reads=0,
            retained_reads=0,
            retained_unique=0,
        )
        for s in samples
    ]
    seen = set()
    with ExitStack() as stack:
        outputs = [
            stack.enter_context(p.open("w", newline="", encoding="ascii"))
            for p in files
        ]
        for out in outputs:
            out.write("sequence\tcount\n")
        for seq, values in rows:
            check(
                seq and seq not in seen and len(values) == len(samples),
                "Empty or duplicate sequence, or wrong sample count",
            )
            seen.add(seq)
            key = (
                "ambiguous_reads"
                if not DNA.fullmatch(seq)
                else "off_length_reads"
                if not 17 <= len(seq) <= 30
                else "retained_reads"
            )
            for out, info, value in zip(outputs, audits, values):
                if value == "0":
                    continue
                check(
                    value.isdecimal() and int(value) > 0, "Missing or malformed count"
                )
                count = int(value)
                info["input_reads"] += count
                info[key] += count
                if key == "retained_reads":
                    info["retained_unique"] += 1
                    out.write(f"{seq}\t{count}\n")
    for info, path in zip(audits, files):
        info["source_sequence_rows"] = len(seen)
        info["sha256"] = sha(path)
        check(
            info["input_reads"]
            == sum(
                info[k]
                for k in ("ambiguous_reads", "off_length_reads", "retained_reads")
            )
            and info["retained_unique"] > 0,
            "Count balance or empty library",
        )
    return audits


def run(series, root, cache, offline):
    cohort = root / series
    (cohort / "counts").mkdir(exist_ok=True, parents=True)
    filename, n, data_hash, meta_hash = SOURCES[series]
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{series[:-3]}nnn/{series}/"
    matrix = series + "_series_matrix.txt.gz"
    sources = []
    for slug, name, digest in [
        ("suppl/", filename, data_hash),
        ("matrix/", matrix, meta_hash),
    ]:
        url = base + slug + name
        if offline and not (cache / name).is_file():
            raise FileNotFoundError(name)
        get(url, digest, cache / name)
        sources.append(dict(file=name, sha256=digest, url=url))
    samples = metadata(series, cache / matrix, n)
    src = cache / filename
    if series == "GSE57780":
        audits = []
        with tarfile.open(src) as tar:
            check(len(tar.getmembers()) == n, "Archive size")
            for sample in samples:
                filename = sample["sample"] + "_" + sample["title"] + "_clean.fa.gz"
                check(tar.getmember(filename).isfile(), "Unexpected archive type")
                with tar.extractfile(filename) as fp:
                    audits.extend(convert(collapsed(fp), cohort, [sample]))
    else:
        rows = (plasma_matrix if series == "GSE118125" else gff)(src, samples)
        audits = convert(rows, cohort, samples)
        if series == "GSE118125":
            check(
                all(
                    r["input_reads"] == 550000 and r["source_sequence_rows"] == 55177
                    for r in audits
                ),
                "Unexpected downsampled plasma totals",
            )
        else:
            check(
                all(r["source_sequence_rows"] == 258268 for r in audits),
                "GFF row count",
            )
    table(cohort / "sources.tsv", sources)
    table(cohort / "metadata.tsv", samples)
    table(cohort / "audit.tsv", audits)
    table(
        cohort / "manifest.tsv",
        [
            dict(sample=r["sample"], group=r["group"], path=f"counts/{r['sample']}.tsv")
            for r in samples
        ],
    )
    print(
        series,
        "libraries",
        len(audits),
        "retained",
        sum(r["retained_reads"] for r in audits),
        flush=True,
    )
