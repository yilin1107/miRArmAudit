"""Repeat the ranked single omissions for names outside the original panel."""

import csv, io
from pathlib import Path
from collections import defaultdict

D = Path(__file__).resolve().parent


def read(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(name, columns, data, verify):
    stream = io.StringIO()
    w = csv.writer(stream, delimiter="\t", lineterminator="\n")
    w.writerow(columns.split())
    w.writerows(data)
    b = stream.getvalue().encode()
    f = D / "tables" / name
    if verify:
        if b != f.read_bytes():
            raise ValueError(f"Unexpected result in {name}")
    else:
        f.write_bytes(b)


def build(root):
    global D
    D = root
    verify = False
    summary, details = [], []
    for obs in read(next((D / "tables").glob("S7_*.tsv"))):
        g = obs["series"]
        src = D / "custom" / g
        if int(obs["common_pairs"]) == 0:
            assert int(obs["observations"]) == 0
            for method in ("top1", "top2", "all"):
                summary.append((g, method, 0, 0, 0, "NA", "NA", "NA", "NA"))
            continue
        trials = read(src / "variants.tsv")
        assert len(trials) == int(obs["trials"])
        changes = defaultdict(set)
        counts = defaultdict(int)
        for r in read(src / "variant_libraries.tsv"):
            key = (r["pair"], r["arm"], r["removed"])
            assert r["eligible_after"] == "1"
            counts[key] += int(r["count"])
            if (r["dominance_before"] == "opposite") != (
                r["dominance_after"] == "opposite"
            ):
                changes[key].add(r["sample"])
        groups = defaultdict(list)
        for t in trials:
            groups[t["pair"], t["arm"]].append(t)
        for group in groups.values():
            group.sort(key=lambda r: (-int(r["reads"]), r["removed"]))
        rows = []
        for (pair, arm), group in sorted(groups.items()):
            for i, t in enumerate(group, 1):
                key = (pair, arm, t["removed"])
                ch = changes[key]
                assert t["eligible_after"] == "1" and counts[key] == int(t["reads"])
                assert len(ch) == int(t["resolved"]) + int(t["new"])
                rows.append((pair, i, ch))
                details.append(
                    (
                        g,
                        *key,
                        i,
                        int(t["reads"]),
                        int(t["resolved"]),
                        int(t["new"]),
                        len(ch),
                    )
                )
        assert sum(bool(ch) for _, _, ch in rows) == int(obs["any_changed"])
        for method, limit in [("top1", 1), ("top2", 2), ("all", None)]:
            chosen = [r for r in rows if limit is None or r[1] <= limit]
            tied = (
                []
                if limit is None
                else [
                    u
                    for u in groups.values()
                    if len(u) > limit and u[limit - 1]["reads"] == u[limit]["reads"]
                ]
            )
            hit = {(pair, sample) for pair, _, ch in chosen for sample in ch}
            summary.append(
                (
                    g,
                    method,
                    obs["common_pairs"],
                    obs["observations"],
                    len(chosen),
                    sum(bool(ch) for _, _, ch in chosen),
                    len(hit),
                    len(tied),
                    sum(int(u[limit]["reads"]) > 0 for u in tied),
                )
            )
    write(
        "S35_custom_rank_summary.tsv",
        "series strategy pairs observations trials changed_trials affected_cells tied_boundaries positive_tied_boundaries",
        summary,
        verify,
    )
    write(
        "S36_custom_rank_details.tsv",
        "series pair arm removed rank reads resolved new affected_cells",
        details,
        verify,
    )
