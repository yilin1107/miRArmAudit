"""Replay the public benchmark, compare both annotation policies and build pools."""

import argparse
import csv
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "armcheck"))

import custom_panel  # noqa: E402
import mirarmaudit as audit  # noqa: E402
import mra_references as references  # noqa: E402
import mra_standards as standards  # noqa: E402


def compare(primary, strict, out):
    """Keep disagreements and missing coverage separate."""
    columns = "pair status"
    left, right = [
        {r["pair"]: r["status"] for r in audit.tab(p / "decisions.tsv", columns)}
        for p in (primary, strict)
    ]
    if not left or left.keys() != right.keys():
        raise ValueError("Reference policies did not evaluate the same names")
    audit.emit(out, "pair primary strict changed", [
        (k, left[k], right[k], int(left[k] != right[k])) for k in sorted(left)
    ])
    return sum(left[k] != right[k] for k in left)


def replay(out, names=None, upstream=None, inputs=None):
    out.mkdir(parents=True, exist_ok=False)
    result = {"version": audit.VERSION, "standards": standards.run(out / "standards", upstream)}
    with tempfile.TemporaryDirectory() as work:
        local = {}
        for key, (url, _) in references.SOURCES.items():
            supplied = inputs / url.rsplit("/", 1)[1] if inputs else None
            target = Path(work) / url.rsplit("/", 1)[1]
            target.write_bytes(references.load(key, supplied))
            local[key] = target
        for policy in ("primary", "strict"):
            info = references.build(names, out / policy, policy, local, offline=True)
            if info["requested_pairs"] != info["miRBase_pairs"]:
                raise ValueError("Unpaired names in selection. Inspect decisions.tsv before excluding names.")
            result[policy] = info
        result["different_status"] = compare(out / "primary", out / "strict", out / "policies.tsv")
        exclude = out / "primary" / "panel.tsv" if names else None
        pool = custom_panel.build(local["mature"], local["hairpin"], out / "pools",
                                  prefix="hsa-", exclude_panel=exclude)
        if names and pool["status"].get("excluded", 0) != len(names):
            raise ValueError("Exclusion count did not match the input names")
        result["pools"] = pool
        result["exclusion_applied"] = bool(names)
    result["checksums"] = {
        p.relative_to(out).as_posix(): audit.sha(p) for p in sorted(out.rglob("*")) if p.is_file()
    }
    (out / "replay.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path, help="New directory")
    p.add_argument("--names", type=Path, help="Reference selection and exclusion names, one per line")
    p.add_argument("--offline", action="store_true", help="Require both local source directories")
    p.add_argument("--upstream", type=Path, help="Pinned consortium repository")
    p.add_argument("--inputs", type=Path, help="Directory containing the four pinned reference files")
    a = p.parse_args()
    if a.offline and not (a.inputs and a.upstream):
        p.error("--offline needs --inputs and --upstream")
    try:
        names = references.read_names(a.names.read_text(encoding="utf-8-sig")) if a.names else None
        result = replay(a.out, names, a.upstream, a.inputs)
    except (OSError, ValueError, EOFError, csv.Error) as exc:
        p.error(str(exc))
    print("Verified standard settings:", result["standards"]["settings"])
    print("Matched pairs (primary, strict):", result["primary"]["MirGeneDB_pairs"],
          result["strict"]["MirGeneDB_pairs"])
    print("Accepted fixed-start pools:", result["pools"]["status"]["accepted"])
    print("Report:", a.out / "replay.json")


if __name__ == "__main__":
    main()
