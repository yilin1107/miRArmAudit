"""Replay three public GEO studies from pinned source files or a local input cache."""

import argparse
import shutil
import json
from pathlib import Path
from statistics import median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "armcheck"))
import mirarmaudit as m
import mra_references
import custom_panel as cp
import geo_convert as io
import geo_tables, geo_extra
import geo_custom, geo_custom_ranks, geo_ranking, geo_screens, geo_donors, geo_groups, geo_matched
from geo_groups import rows, encode, require

SERIES = tuple(io.SOURCES)


def panel(source, file):
    assignments = []
    for r in rows(source):
        p, a, seq = r["pair"], r["arm"], r["archive"]
        for key in ("archive", "miRBase", "MirGeneDB"):
            if r[key] != "NA":
                assignments.append((p, a, key, r[key]))
        tags = {
            s[:n]
            for s in r["template_ends"].split("|")
            for n in range(max(18, len(seq) - 3), len(seq) + 4)
            if len(s) >= n
        }
        require(seq in tags, "Archive string absent from pool")
        for tag in sorted(tags):
            assignments.append((p, a, "pool", tag))
    file.parent.mkdir(parents=True, exist_ok=True)
    m.emit(file, "pair arm rule sequence", assignments)
    require(
        m.sha(file)
        == "94fc9c5af93da8fac21c07dda4e86d4754e2b060f65b633354db7ac769937be0",
        "Historical panel differs from the frozen version. Check Table S26.",
    )


def inputs(root, source, cache, offline):
    original = root / "armcheck/data/panel.tsv"
    panel(source / "S26_arm_crosswalk.tsv", original)
    cache.mkdir(parents=True, exist_ok=True)
    for series in SERIES:
        io.run(series, root / "external_a", cache, offline)
    for key in ("mature", "hairpin"):
        dest = cache / (key + ".fa")
        if offline and not dest.is_file():
            raise FileNotFoundError(dest)
        io.get(*mra_references.SOURCES[key], dest)
    cp.build(
        cache / "mature.fa",
        cache / "hairpin.fa",
        root / "custom/targets",
        "hsa-",
        original,
    )
    custom = root / "custom/targets/panel.tsv"
    require(
        m.sha(custom)
        == "7ee854389cd80bbf06beb4749148c965abc0c4791e9202a4185b900db702c915",
        "Additional panel differs from the frozen version",
    )
    sets = [{r["sequence"] for r in rows(file)} for file in (original, custom)]
    for series in SERIES:
        base = root / "external_a" / series
        dests = root / "projection" / series, root / "custom" / series / "projection"
        for path in dests:
            path.mkdir(parents=True, exist_ok=True)
        labels = []
        for r in rows(base / "manifest.tsv"):
            file = r["sample"] + ".tsv"
            labels.append((r["sample"], r["group"], file))
            c, _, _ = m.quantify(base / r["path"], set.union(*sets), "tsv")
            for path, tags in zip(dests, sets):
                m.emit(
                    path / file,
                    "sequence count",
                    sorted((k, v) for k, v in c.items() if k in tags),
                )
        for path in dests:
            m.emit(path / "manifest.tsv", "sample group path", labels)


def original(root):
    stats, protocols, deletions = [], [], []
    for series in SERIES:
        metadata = root / "external_a" / series
        studies = {r["sample"]: r for r in rows(metadata / "metadata.tsv")}
        reads = sum(int(r["retained_reads"]) for r in rows(metadata / "audit.tsv"))
        for n, share in [(10, "allow"), (1, "allow"), (25, "allow"), (10, "drop")]:
            main = (n, share) == (10, "allow")
            out = root / "results" / (series if main else f"{series}_{n}_{share}")
            args = argparse.Namespace(
                panel=root / "armcheck/data/panel.tsv",
                manifest=root / "projection" / series / "manifest.tsv",
                out=out,
                minimum=n,
                shared=share,
                format="tsv",
                contrast=None,
                variants=("archive", "pool") if main else None,
            )
            run = m.run(args)
            summary = rows(out / "summary.tsv")
            for a, b in dict.fromkeys((x["first"], x["second"]) for x in summary):
                part = [x for x in summary if (x["first"], x["second"]) == (a, b)]
                total = int(part[0]["common"]) * len(part)
                med = (
                    median(float(x["median_abs_shift"]) for x in part)
                    if total
                    else "NA"
                )
                stats.append(
                    dict(
                        series=series,
                        minimum=n,
                        shared=share,
                        libraries=len(part),
                        reads=reads,
                        first=a,
                        second=b,
                        n_first=run["eligible"][a],
                        n_second=run["eligible"][b],
                        common_all=run["common_all"],
                        common=part[0]["common"],
                        changed=part[0]["changed"],
                        median_abs_shift=med,
                        opposite=sum(int(x["opposite"]) for x in part),
                        ties=sum(int(x["ties"]) for x in part),
                        observations=total,
                    )
                )
            if main:
                for r in rows(out / "variants.tsv"):
                    deletions.append(
                        dict(series=series, **r, abs_change=abs(int(r["reduction"])))
                    )
                if series == "GSE118125":
                    for r in rows(out / "within.tsv"):
                        if (r["first"], r["second"]) != ("archive", "pool"):
                            continue
                        record = dict(pair=r["pair"])
                        for key in ("donor", "timepoint", "group", "kit", "extraction"):
                            record[key] = studies[r["sample"]][key]
                        for key in ("log2_first", "log2_second", "shift"):
                            record[key] = float(r[key])
                        record["dominance"] = r["dominance"]
                        protocols.append(record)
    deletions.sort(
        key=lambda r: (
            r["series"],
            -int(r["reduction"]),
            r["pair"],
            r["arm"],
            int(r["offset"]),
        )
    )
    for name, data in [
        ("S1_thresholds", stats),
        ("S4_protocols", protocols),
        ("S29_public_deletions", deletions),
    ]:
        (root / "tables" / (name + ".tsv")).write_bytes(encode(data, ".10g"))


def replay(root):
    tables = root / "tables"
    tables.mkdir(exist_ok=True)
    original(root)
    geo_tables.build(root)
    geo_custom.build(root)
    geo_custom_ranks.build(root)
    geo_ranking.build(root)
    geo_screens.build(root)
    (tables / "S66_donor_rank_coverage.tsv").write_bytes(
        geo_screens.encode(geo_donors.compute())
    )
    geo_groups.build(root)
    (tables / "S71_thyroid_paired_differences.tsv").write_bytes(geo_matched.calculate())
    geo_extra.build(root)


EXPECTED = Path(__file__).with_name("geo_expected.json")


def validate(root, entries, copy_to=None):
    for rel, digest in entries.items():
        source = root / rel
        if not source.is_file() or m.sha(source) != digest:
            raise ValueError("Unexpected file or digest: " + rel)
        if copy_to is not None:
            target = copy_to / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--inputs", type=Path, help="Folder containing S26_arm_crosswalk.tsv"
    )
    p.add_argument(
        "--cache", type=Path, help="Eight verified upstream files, downloaded if absent"
    )
    p.add_argument("--out", required=True, type=Path)
    p.add_argument(
        "--offline",
        action="store_true",
        help="Require local copies of all upstream files",
    )
    p.add_argument(
        "--from-projections",
        type=Path,
        help="Directory from a prior run. No network requests.",
    )
    a = p.parse_args()
    if a.out.exists() and any(a.out.iterdir()):
        p.error("Use a fresh output path")
    fixed = json.loads(EXPECTED.read_text(encoding="utf-8"))
    if a.from_projections is None:
        if not a.inputs or not a.cache:
            p.error("--inputs and --cache are required for an upstream run")
        inputs(a.out, a.inputs, a.cache, a.offline)
        validate(a.out, fixed["public_projection"])
    else:
        if a.inputs or a.cache:
            p.error("Supply --from-projections on its own with --out")
        validate(a.from_projections, fixed["public_projection"], a.out)
    replay(a.out)
    validate(a.out, fixed["tables"])
    n = len(fixed["tables"])
    report = dict(
        version=m.VERSION,
        mode="from_projections" if a.from_projections else "from_sources",
        upstream_files=0 if a.from_projections else 8,
        expected_sha256=m.sha(EXPECTED),
        projection_files=len(fixed["public_projection"]),
        tables_checked=n,
        table_sha256=fixed["tables"],
    )
    (a.out / "geo_replay.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf8"
    )
    print(f"Verified {n} public-study tables against frozen SHA-256 values.")


if __name__ == "__main__":
    main()
