"""Build a human arm panel from miRBase and RNAcentral's MirGeneDB records."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import sys
import time
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import mirarmaudit as m

BASE = "https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/"
SOURCES = {
    "mature": (
        "https://mirbase.org/download/mature.fa",
        "52d69eeb3c23c5ed0f66c8c9f24e1ad2cd94cc34e72e4fc376c0dd438d2779ff",
    ),
    "hairpin": (
        "https://mirbase.org/download/hairpin.fa",
        "0b315c6071e84ee3bd8357c9696845f99b55842ec1cf8a83116fa01749467a5b",
    ),
    "rc_fasta": (
        BASE + "sequences/by-database/mirgenedb.fasta.gz",
        "5ce108fb3ca76acde2914e9d562e2f1fb9ebdcff235633adc41450c110e37d57",
    ),
    "rc_table": (
        BASE + "id_mapping/database_mappings/mirgenedb.tsv",
        "4add6740485ca1a8a208d3945ad524e4efdbf386957224ec271d69a1ed02d4b1",
    ),
}


def load(key, local):
    """Read whole releases only. Input names are never included in requests."""
    url, expected = SOURCES[key]
    if local is not None:
        data = local.read_bytes()
    else:
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=60) as stream:
                    if not stream.url.startswith("https://"):
                        raise ValueError("HTTPS required for reference downloads")
                    data = stream.read()
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(1 + attempt)
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {key}. Supply a matching pinned copy.")
    return data


def read_names(text):
    """Read bare pair names with no header, preserving case for exact lookup."""
    names = {}
    for i, line in enumerate(text.lstrip("\ufeff").splitlines(), 1):
        pair = line.strip()
        if not pair:
            continue
        key = pair.lower()
        if not re.fullmatch("hsa-[a-zA-Z0-9-]+", pair) or key.endswith(("-5p", "-3p")):
            raise ValueError(f"Line {i} needs one human miRBase pair name without an arm suffix")
        if key in names:
            raise ValueError(f"Duplicate name on line {i}")
        names[key] = m.label(pair)
    if not names:
        raise ValueError("Empty pair list")
    return sorted(names.values())


def fasta(data):
    for entry in data.decode("utf-8").split(">")[1:]:
        header, *lines = entry.splitlines()
        yield header.split(), "".join(lines).upper().replace("U", "T")


def index(data):
    """Index human products, associated hairpins and complete RNAcentral pairs."""
    products = defaultdict(dict)
    hairpins = {}
    sequences = {}
    for fields, seq in fasta(data["mature"]):
        name = fields[0]
        if name.startswith("hsa-") and name.endswith(("-5p", "-3p")):
            pair, arm = name[:-3], name[-2:]
            # Match the custom builder. A case change can merge two distinct names.
            if arm in products[pair]:
                raise ValueError("Duplicate mature product name")
            products[pair][arm] = (fields[1], seq)
    for fields, seq in fasta(data["hairpin"]):
        name = fields[0].lower()
        if name.startswith("hsa-"):
            if name in hairpins:
                raise ValueError("Duplicate precursor name")
            hairpins[name] = seq
    for fields, seq in fasta(gzip.decompress(data["rc_fasta"])):
        urs = fields[0]
        if urs.endswith("_9606") and sequences.setdefault(urs, seq) != seq:
            raise ValueError("Inconsistent RNAcentral sequence")
    mapped = defaultdict(dict)
    stream = io.StringIO(data["rc_table"].decode("utf-8"))
    for row in csv.reader(stream, delimiter="\t"):
        if len(row) < 5 or row[1] != "MIRGENEDB" or row[3:5] != ["9606", "miRNA"]:
            continue
        key, _, arm = row[2].removesuffix("*").rpartition("_")
        if key and arm in m.ARMS:
            urs = row[0] + "_9606"
            if urs not in sequences or mapped[key].setdefault(arm, urs) != urs:
                raise ValueError("Missing or inconsistent RNAcentral arm record")
    dual = {k: tuple(v[a] for a in m.ARMS) for k, v in mapped.items() if len(v) == 2}
    strings = {k: tuple(sequences[urs] for urs in ids) for k, ids in dual.items()}
    complete = sorted(k for k, v in products.items() if len(v) == 2)
    if not complete or not hairpins or not dual:
        raise ValueError("Incomplete human reference input")
    return complete, products, hairpins, dual, strings


def ordered(precursor, arms):
    """Require both products in order without overlap on one precursor."""
    start = precursor.find(arms[0])
    return start >= 0 and precursor.find(arms[1], start + len(arms[0])) >= 0


def classify(pair, ref, hairpins, strings, policy):
    if len(ref) != 2:
        return "missing_mature_arm", [], [], []
    pattern = re.compile(re.escape(pair.lower()) + r"(?:-\d+)?")
    arms = tuple(ref[a][1] for a in m.ARMS)
    precursors = sorted(name for name, seq in hairpins.items()
                        if pattern.fullmatch(name) and ordered(seq, arms))
    if not precursors:
        return "no_compatible_precursor", [], [], []
    hits = sorted(k for k, both in strings.items()
                  if any(ordered(hairpins[name], both) for name in precursors))
    if not hits:
        return "no_candidate", precursors, [], []
    # Post hoc primary-version convention. Strict checks every possible version.
    keep = [k for k in hits if policy == "strict" or
            not re.search(r"-v\d+$", k) or k.endswith("-v1")]
    if not keep:
        status = "no_primary_candidate"
    elif len({strings[k] for k in keep}) > 1:
        status = "conflicting_sequences"
    else:
        status = "matched"
    return status, precursors, hits, keep


def build(names, out, policy, local, offline=False):
    """Emit a countable panel and decision tables. None selects all paired names."""
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError("Choose a new or empty output folder")
    if policy not in ("primary", "strict"):
        raise ValueError("Unknown version policy")
    if offline and any(local.get(key) is None for key in SOURCES):
        raise ValueError("Offline mode requires all four reference files")
    with ThreadPoolExecutor(max_workers=4) as pool:
        files = dict(zip(SOURCES, pool.map(lambda k: load(k, local.get(k)), SOURCES)))
    complete, products, hairpins, dual, strings = index(files)
    selected = complete if names is None else sorted(names)
    decisions, candidates, crosswalk, panel = [], [], [], []
    states = Counter()
    for pair in selected:
        ref = products.get(pair, {})
        status, precursors, hits, keep = classify(pair, ref, hairpins, strings, policy)
        states[status] += 1
        assigned = keep if status == "matched" else []
        decisions.append((pair, status, "|".join(precursors) or None, len(hits),
                          len({strings[k] for k in hits}), len(keep), len(assigned)))
        for k in hits:
            candidates.append((pair, k, *dual[k], int(k in keep), int(k in assigned)))
        for i, arm in enumerate(m.ARMS):
            accession, exact = ref.get(arm, (None, None))
            other = strings[assigned[0]][i] if assigned else None
            crosswalk.append((pair, arm, accession, exact, "|".join(assigned) or None,
                              other, status))
            if len(ref) == 2:
                panel.append((pair, arm, "miRBase", exact))
            if other:
                panel.append((pair, arm, "MirGeneDB", other))

    out.mkdir(parents=True, exist_ok=True)
    m.emit(out / "panel.tsv", "pair arm rule sequence", panel)
    m.emit(out / "decisions.tsv", "pair status precursors candidate_ids distinct_sequences "
           "retained_ids assigned_ids", decisions)
    m.emit(out / "candidates.tsv", "pair id urs_5p urs_3p retained assigned", candidates)
    m.emit(out / "crosswalk.tsv", "pair arm MIMAT miRBase ids MirGeneDB status", crosswalk)
    summary = {
        "version": m.VERSION,
        "miRBase_release": "23.1",
        "RNAcentral_release": "28.0",
        "policy": policy,
        "selection": "all_paired_human" if names is None else "names",
        "names_sha256": hashlib.sha256(("\n".join(selected) + "\n").encode()).hexdigest(),
        "requested_pairs": len(selected),
        "miRBase_pairs": sum(row[2] == "miRBase" for row in panel) // 2,
        "MirGeneDB_pairs": states["matched"],
        "status": dict(sorted(states.items())),
        "pairs_with_different_sequences_before_filter": sum(r[4] > 1 for r in decisions),
        "pairs_with_version_filtering": sum(r[3] != r[5] for r in decisions),
        "sources": {key: {"url": url, "sha256": digest, "local": local.get(key) is not None}
                    for key, (url, digest) in SOURCES.items()},
        "outputs_sha256": {f.name: m.sha(f) for f in sorted(out.glob("*.tsv"))},
    }
    (out / "build.json").write_text(json.dumps(summary, indent=2) + "\n",
                                    encoding="utf-8", newline="\n")
    if not panel:
        raise ValueError("No paired miRBase products. Inspect decisions.tsv.")
    m.reference(out / "panel.tsv")
    return summary


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--version", action="version", version=m.VERSION)
    select = p.add_mutually_exclusive_group(required=True)
    select.add_argument("--names", help="One case-sensitive human miRBase pair name per line, or - for stdin")
    select.add_argument("--all-human", action="store_true", help="All paired human products")
    p.add_argument("--policy", choices=("primary", "strict"), default="primary",
                   help="Primary keeps unversioned and -v1 IDs. Strict checks all versions.")
    p.add_argument("--out", type=Path, required=True, help="New or empty output folder")
    p.add_argument("--offline", action="store_true", help="Require four local inputs")
    for key in SOURCES:
        p.add_argument("--" + key.replace("_", "-"), type=Path,
                       help="Pinned copy of " + SOURCES[key][0].rsplit("/", 1)[1])
    a = p.parse_args(argv)
    try:
        names = None
        if a.names is not None:
            text = sys.stdin.read() if a.names == "-" else Path(a.names).read_text(encoding="utf-8-sig")
            names = read_names(text)
        summary = build(names, a.out, a.policy, {k: getattr(a, k) for k in SOURCES}, a.offline)
    except (ValueError, OSError, EOFError, csv.Error) as exc:
        p.error(str(exc))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
