"""Reproduce S5-S7 from the frozen custom panel and three public tag projections."""

import csv
import json
from collections import defaultdict
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

D = Path(__file__).resolve().parent

import custom_panel as cp
import mirarmaudit as m

SERIES = ("GSE118125", "GSE199533", "GSE57780")
TABLES = ("S5_custom_panel.tsv", "S6_custom_coverage.tsv", "S7_custom_results.tsv")
DETAIL = (
    "coverage.tsv",
    "eligibility.tsv",
    "library_coverage.tsv",
    "pair_coverage.tsv",
    "variants.tsv",
    "variant_libraries.tsv",
    "within.tsv",
)
ORIGINAL = D / "armcheck/data/panel.tsv"


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def disjoint(panel, custom):
    """Restrict the allow-policy output to names with no sequence in the old panel.

    Each target is counted independently under allow. Removing other targets
    cannot change retained target counts, arm ratios or omission effects.
    """
    old = defaultdict(set)
    for r in rows(ORIGINAL):
        old[r["sequence"]].add((r["pair"], r["arm"]))
    names, common = set(), set()
    for r in rows(panel):
        names.add(r["pair"])
        for prior, arm in old.get(r["sequence"], ()):
            common.add((r["pair"], r["arm"], prior, arm, r["sequence"]))
    m.emit(
        custom / "name_overlap.tsv",
        "pair arm original_pair original_arm sequence",
        sorted(common),
    )
    kept = names - {r[0] for r in common}
    summary = []
    for series in SERIES:

        def retained(file):
            return [r for r in rows(custom / series / file) if r["pair"] in kept]

        calls = retained("within.tsv")
        trials = retained("variants.tsv")
        opposite = sum(r["dominance"] == "opposite" for r in calls) if calls else None
        changed = sum(
            int(r["resolved"]) + int(r["new"]) > 0
            for r in trials
            if r["eligible_after"] == "1"
        )
        summary.append(
            (
                series,
                len(kept),
                len({r["pair"] for r in calls}),
                len(calls),
                opposite,
                len(trials),
                sum(int(r["reads"]) > 0 for r in trials),
                changed,
            )
        )
    m.emit(
        custom / "exclude_overlap.tsv",
        "series panel_pairs common_pairs observations opposite trials nonzero_trials any_changed",
        summary,
    )


def build(root):
    global ORIGINAL
    ORIGINAL = root / "armcheck/data/panel.tsv"
    output = root
    custom = output / "custom"
    tables = output / "tables"
    tables.mkdir(exist_ok=True)
    targets = root / "custom/targets"
    panel = targets / "panel.tsv"
    config = json.loads((targets / "build.json").read_text(encoding="utf-8"))
    if (
        m.sha(panel) != config["panel_sha256"]
        or m.sha(ORIGINAL) != config["exclude_panel_sha256"]
    ):
        raise ValueError("Frozen panel checksum mismatch")
    original = {r["pair"] for r in rows(ORIGINAL)}
    accepted = {
        r["pair"] for r in rows(targets / "decisions.tsv") if r["status"] == "accepted"
    }
    if original & accepted or {r["pair"] for r in rows(panel)} != accepted:
        raise ValueError("Inconsistent name exclusions")
    statuses = config["status"]
    n = sum(
        count
        for key, count in statuses.items()
        if key not in ("unpaired", "ambiguous_mature")
    )
    skip = statuses["excluded"]
    shutil.copyfile(targets / "decisions.tsv", tables / TABLES[0])
    coverage, summary, sensitivity = [], [], []
    with TemporaryDirectory() as tmp:
        for series in SERIES:
            target = custom / series
            target.mkdir(parents=True, exist_ok=True)
            manifest = root / "custom" / series / "projection/manifest.tsv"
            for policy in ("allow", "drop"):
                out = Path(tmp) / (series + policy)
                values = cp.audit(panel, manifest, out, shared=policy)
                trials = rows(out / "variants.tsv")
                nonzero = sum(int(r["reads"]) > 0 for r in trials)
                changed = sum(
                    int(r["resolved"]) + int(r["new"]) > 0
                    for r in trials
                    if r["eligible_after"] == "1"
                )
                lib = len(rows(manifest))
                line = (
                    series,
                    n,
                    skip,
                    n - skip,
                    len(accepted),
                    lib,
                    values["common_pairs"],
                    values["observations"],
                    values["opposite"],
                    values["opposite_rate"],
                    len(trials),
                    nonzero,
                    changed,
                    values["coverage_lost"],
                )
                if policy == "drop":
                    sensitivity.append(line)
                    continue
                summary.append(line)
                for row in rows(out / "coverage.tsv"):
                    coverage.append((series, *row.values()))
                for name in DETAIL:
                    shutil.copyfile(out / name, target / name)
                print(series, *line[1:], flush=True)
    header = (
        "series paired_names excluded_original other_names unique_precursor_panel libraries "
        "common_pairs observations opposite opposite_rate trials nonzero_trials any_changed coverage_lost"
    )
    m.emit(
        tables / TABLES[1],
        "series pairs libraries min_reads any_library_pairs at_least_80pct_pairs complete_pairs passing_cells all_cells",
        coverage,
    )
    m.emit(tables / TABLES[2], header, summary)
    m.emit(custom / "drop_shared.tsv", header, sensitivity)
    disjoint(panel, custom)
