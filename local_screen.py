"""Audit each library with nested exact and pooled rules. Companion to miRArmAudit 0.4.0."""

import argparse
import csv
import json
import math
import platform
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from armcheck import mirarmaudit as m


def ranks(weights):
    return {
        k: n for n, k in enumerate(sorted(weights, key=lambda k: (-weights[k], k)), 1)
    }


def direct_change(exact_gap, pool_gap, arm, count):
    """+1 if an opposite call resolves, -1 if it appears, 0 otherwise."""
    side = 1 if arm == "5p" else -1
    if exact_gap * pool_gap < 0:
        return int(exact_gap * side < 0 and count >= abs(pool_gap))
    return -int(exact_gap * side > 0 and count > abs(pool_gap))


@dataclass
class Observation:
    pair: str
    library: str
    status: str
    passing_libraries: int
    complete: bool
    counts: tuple
    omissions: list

    @property
    def opposite(self):
        if self.status != "ok":
            return None
        u, v, x, y = self.counts
        return int((u - v) * (x - y) < 0)

    @property
    def events(self):
        return [r for r in self.omissions if r["change"]]


class Screen:
    """Load a single series, then stream all pairs and libraries in manifest order."""

    def __init__(
        self,
        panel,
        manifest,
        rules,
        minimum=10,
        shared="allow",
        donors=None,
        fmt="auto",
        screen="all",
    ):
        if minimum < 1:
            raise ValueError("Minimum must be positive")
        if shared not in ("allow", "drop") or screen not in ("all", "local-top1"):
            raise ValueError("Unknown shared policy or screen")
        orig, flagged = m.reference(panel)
        if (
            len(rules) != 2
            or len(set(rules)) != 2
            or not set(rules) <= {k[0] for k in orig}
        ):
            raise ValueError("Supply two distinct rule names from the panel")
        self.rules = rules
        self.flagged = flagged
        self.minimum = minimum
        self.screen = screen
        self.refs = {
            k: {s for s in seqs if shared == "allow" or (k[0], s) not in flagged}
            for k, seqs in orig.items()
            if k[0] in rules
        }
        self.pairs = sorted({k[1] for k in self.refs})
        targets = set().union(*self.refs.values())
        self.counts = {}
        self.donors = {}
        seen = set()
        self.provenance = {
            "tool": m.VERSION,
            "companion": "local_screen.py",
            "companion_sha256": m.sha(Path(__file__)),
            "reader_sha256": m.sha(Path(m.__file__)),
            "python": platform.python_version(),
            "screen": screen,
            "panel_sha256": m.sha(panel),
            "manifest_sha256": m.sha(manifest),
            "rules": rules,
            "minimum": minimum,
            "shared": shared,
            "format": fmt,
            "library_sha256": {},
        }
        for r in m.tab(manifest, "sample group path"):
            i = m.label(r["sample"])
            m.label(r["group"])
            path = (manifest.parent / r["path"]).resolve(strict=True)
            if i in self.counts or path in seen:
                raise ValueError("Duplicate sample or repeated input path")
            seen.add(path)
            self.counts[i] = m.quantify(path, targets, fmt)[0]
            self.provenance["library_sha256"][i] = m.sha(path)
        if not self.counts:
            raise ValueError("Empty manifest")
        if donors is not None:
            self.provenance["donors_sha256"] = m.sha(donors)
            for r in m.tab(donors, "sample donor"):
                i = m.label(r["sample"])
                if i in self.donors:
                    raise ValueError("Duplicate sample in donor table")
                if r["donor"].strip().casefold() in {
                    "na",
                    "n/a",
                    "null",
                    "none",
                    "nan",
                    "missing",
                    "unknown",
                }:
                    raise ValueError(
                        "Missing donor identifier. Supply verified donor codes "
                        "or omit --donors when identity is unknown"
                    )
                self.donors[i] = m.label(r["donor"])
            if (
                set(self.donors) != set(self.counts)
                or len(set(self.donors.values())) < 2
            ):
                raise ValueError(
                    "Provide all and only manifest samples with at least two distinct donors"
                )

    def observations(self):
        for p in self.pairs:
            yield from self._pair(p)

    def _pair(self, p):
        refs = [
            self.refs.get((rule, p, arm), set())
            for rule in self.rules
            for arm in m.ARMS
        ]
        first, second = refs[:2], refs[2:]
        reason = None
        if not all(refs):
            reason = "missing_arm"
        elif any(len(r) != 1 for r in first):
            reason = "not_single_exact"
        elif not all(r <= b for r, b in zip(first, second)):
            reason = "non_nested"
        counts = {
            i: tuple(sum(c[k] for k in b) if b else None for b in refs)
            for i, c in self.counts.items()
        }
        passed = {i for i, z in counts.items() if not reason and min(z) >= self.minimum}
        tests = defaultdict(list)
        if passed:
            for arm, ref, pool in zip(m.ARMS, first, second):
                self._arm(arm, pool - ref, counts, passed, tests)
        for i, z in counts.items():
            status = reason or ("ok" if i in passed else "below")
            obs = Observation(
                p, i, status, len(passed), len(passed) == len(counts), z, tests[i]
            )
            # For nested positive counts and strict opposite signs a change
            # by any one tag must also occur for the largest on that arm.
            if obs.events and not any(x["local_rank"] == 1 for x in obs.events):
                raise ArithmeticError("Local maximum missed an affected observation")
            yield obs

    def _arm(self, arm, tags, counts, passed, tests):
        if not tags:
            return
        totals = Counter()
        by_donor = defaultdict(Counter)
        for i, c in self.counts.items():
            for k in tags:
                totals[k] += c[k]
                if self.donors:
                    by_donor[self.donors[i]][k] += c[k]
        global_rank = ranks(totals)
        training = {
            d: {k: totals[k] - dc[k] for k in tags} for d, dc in by_donor.items()
        }
        training_rank = {d: ranks(tt) for d, tt in training.items()}
        for i in passed:
            c = self.counts[i]
            donor = self.donors.get(i)
            u, v, x, y = counts[i]
            a, b = math.log2(u / v), math.log2(x / y)
            if self.screen == "local-top1":
                local = {min(tags, key=lambda k: (-c[k], k)): 1}
            else:
                local = ranks({k: c[k] for k in tags})
            for k, pos in local.items():
                n = c[k]
                xx = x - n * int(arm == "5p")
                yy = y - n * int(arm == "3p")
                if min(xx, yy) < self.minimum:
                    raise ArithmeticError(
                        "A nested omission cannot remove exact support"
                    )
                h = math.log2(xx / yy)
                z = int((u - v) * (x - y) < 0) - int((u - v) * (xx - yy) < 0)
                if z != direct_change(u - v, x - y, arm, n):
                    raise ArithmeticError("Disagreement with count-gap screen")
                tests[i].append(
                    {
                        "arm": arm,
                        "tag": k,
                        "count": n,
                        "shared": int((self.rules[1], k) in self.flagged),
                        "local_rank": pos,
                        "rank": global_rank[k],
                        "all_reads": totals[k],
                        "other_donors_rank": training_rank[donor][k] if donor else None,
                        "in_other_donors": training[donor][k] if donor else None,
                        "after5": xx,
                        "after3": yy,
                        "change": z,
                        "exact_log2": a,
                        "before_log2": b,
                        "after_log2": h,
                        "min_abs_log2": min(abs(a), abs(b), abs(h)),
                        "abs_movement": abs(h - b),
                        "min_pooled_gap": min(abs(x - y), abs(xx - yy)),
                    }
                )


def run(out, **kwargs):
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError("Choose a new or empty output directory")
    scan = Screen(**kwargs)
    out.mkdir(parents=True, exist_ok=True)
    totals = {key: Counter() for key in ("complete", "additional", "all_eligible")}
    pairs = {k: set() for k in totals}
    fields = [
        "arm",
        "tag",
        "count",
        "shared",
        "local_rank",
        "rank",
        "all_reads",
        "other_donors_rank",
        "in_other_donors",
        "after5",
        "after3",
        "change",
        "exact_log2",
        "before_log2",
        "after_log2",
        "min_abs_log2",
        "abs_movement",
        "min_pooled_gap",
    ]
    with (
        (out / "eligibility.tsv").open("w", encoding="utf8", newline="") as f,
        (out / "omissions.tsv").open("w", encoding="utf8", newline="") as g,
    ):
        cells = csv.writer(f, delimiter="\t", lineterminator="\n")
        cells.writerow(
            [
                "pair",
                "library",
                "status",
                "passing_libraries",
                "in_complete_set",
                "exact5",
                "exact3",
                "pool5",
                "pool3",
                "baseline_opposite",
                "tested",
                "events",
                "affected",
                "local_top1_hit",
            ]
        )
        details = csv.writer(g, delimiter="\t", lineterminator="\n")
        details.writerow(["pair", "library", *fields])
        for o in scan.observations():
            row = [
                o.pair,
                o.library,
                o.status,
                o.passing_libraries,
                int(o.complete),
                *o.counts,
                o.opposite,
            ]
            if o.status != "ok":
                cells.writerow([m.val(x) for x in [*row, None, None, None, None]])
                continue
            events = o.events
            local = int(any(x["local_rank"] == 1 for x in events))
            cells.writerow(
                [*row, len(o.omissions), len(events), int(bool(events)), local]
            )
            for x in o.omissions:
                details.writerow([o.pair, o.library, *[m.val(x[j]) for j in fields]])
            for key in ("all_eligible", "complete" if o.complete else "additional"):
                pairs[key].add(o.pair)
                totals[key].update(
                    observations=1,
                    opposite=o.opposite,
                    tested=len(o.omissions),
                    events=len(events),
                    affected=int(bool(events)),
                    local_top1_hit=local,
                )
    values = "opposite tested events affected local_top1_hit"
    m.emit(
        out / "summary.tsv",
        "support pairs observations " + values,
        (
            (
                s,
                len(pairs[s]),
                w["observations"],
                *[w[k] if w["observations"] else None for k in values.split()],
            )
            for s, w in totals.items()
        ),
    )
    (out / "run.json").write_text(
        json.dumps(scan.provenance, indent=2) + "\n", encoding="utf8"
    )
    return dict(totals["all_eligible"]) or {"observations": 0, "affected": None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ("panel", "manifest", "out"):
        parser.add_argument("--" + opt, required=True, type=Path)
    parser.add_argument("--rules", required=True, nargs=2, metavar=("EXACT", "POOL"))
    parser.add_argument("--minimum", type=int, default=10)
    parser.add_argument("--shared", choices=["allow", "drop"], default="allow")
    parser.add_argument(
        "--format", dest="fmt", choices=["auto", "tsv", "fastq", "bgi"], default="auto"
    )
    parser.add_argument(
        "--donors", type=Path, help="Optional TSV with sample and donor columns"
    )
    parser.add_argument("--screen", choices=["all", "local-top1"], default="all")
    args = parser.parse_args()
    try:
        print(json.dumps(run(**vars(args))))
    except (ValueError, OSError, csv.Error) as e:
        parser.error(str(e))


if __name__ == "__main__":
    main()
