"""Build run- and library-level calibrated counts for the two GSE94585 synthetic pools."""

import json
from collections import Counter, defaultdict

from fetch_published import ANNOT, CACHE, META, ROOT, check, fetch, rows, sha, write


def main():
    pins = fetch()

    def cache(p):
        return CACHE / pins[p]["git_blob"]

    defs = rows(cache(ANNOT))
    key = {r["sequence"]: r["new.seqID"] for r in defs}
    ids = set(key.values())
    check(len(defs) == len(key) == len(ids) == 334, "Nonunique formulation keys")
    check(all(set(k) <= set("ACGT") for k in key), "Not unambiguous DNA")
    meta = [r for r in rows(cache(META)) if r["pool.ID"] in ("SynthA", "SynthB")]
    cal = [r for r in meta if r["file.type"] == "CalibratorCounts"]
    genes = {r["FileBaseName"]: r for r in meta if r["file.type"] == "miRNASense"}
    check(len(cal) == len(genes) == 223, "Unexpected number of source files")
    check(len({r["file.path"] for r in cal}) == 223, "Nonunique files")
    check(len({r["InputReads"] for r in cal}) == 223, "Ambiguous metadata counts")
    ena = ROOT / "ena_runs.tsv"
    check(
        sha(ena.read_bytes().replace(b"\r\n", b"\n"))
        == "f803bd1efea16ea4fb0396150c8868b898f05718122aebf797015c399582b43c",
        "ENA snapshot changed",
    )
    erows = rows(ena)
    lookup = {r["read_count"]: r for r in erows}
    check(len(erows) == len(lookup) == 223, "ENA totals ambiguous")
    extra = set(lookup) - {r["InputReads"] for r in cal}
    check(len(extra) == 1, "Expected 1 unmatched ENA read total")
    residual = lookup[extra.pop()]
    details = []
    lane_counts = []
    library_members = defaultdict(list)
    aggregate = defaultdict(Counter)
    unlisted = []
    other_ids = set()
    for r in sorted(
        cal,
        key=lambda x: (
            x["Lab"],
            x["lib.method.detail"],
            x["pool.ID"],
            x["replicate"],
            x["Lane"],
        ),
    ):
        lab, prot, pool, rep, lane = (
            r[k] for k in ("Lab", "lib.method.detail", "pool.ID", "replicate", "Lane")
        )
        file = r["FileBaseName"]
        check(
            all(
                genes[file][k] == v
                for k, v in r.items()
                if k not in ("file.path", "file.type")
            ),
            "Metadata conflict",
        )
        key0 = {"lab": lab, "protocol": prot, "pool": pool, "replicate": rep}
        sample = "_".join(key0.values())
        key0["sample"] = sample
        path = r["file.path"].removeprefix("./")
        check(
            path.startswith("data/calibrator_mapped/" + file + "."), "Filename mismatch"
        )
        match = r["InputReads"] in lookup
        erec = lookup.get(r["InputReads"], residual)
        srr = erec["run_accession"]
        check(
            f"{prot}.{lab}.{pool} " in erec["experiment_title"],
            "ENA pool, platform or lab mismatch",
        )
        warning = r["adapter.confidence"] != "HIGH"
        switch = "Switched with" in r["Notes"]
        check(
            match
            or (
                warning
                and srr == "SRR5234358"
                and sample == "Lab7_4N_NEXTflex_SynthA_4"
            ),
            "Unexpected missing ENA match",
        )
        check(
            not switch
            or (
                lab == "Lab1"
                and prot == "NEBNext"
                and srr in ("SRR6381034", "SRR6381035")
            ),
            "Unexpected swap",
        )
        payload = cache(path).read_bytes()
        counts = {}
        for line in payload.decode("ascii").splitlines():
            n, name = line.split()
            check(n.isdigit() and name not in counts, "Invalid source count")
            counts[name] = int(n)
        other = set(counts) - ids
        check(
            all(x.endswith(";NA") for x in other), "Unrecognized annotated calibrator"
        )
        other_ids.update(other)
        values = {seq: counts.get(c, 0) for seq, c in key.items()}
        for seq, c in key.items():
            if c not in counts:
                unlisted.append(
                    {
                        "sample": sample,
                        "lane": lane,
                        "sequence": seq,
                        "calibrator_id": c,
                    }
                )
        meta0 = dict(**key0, lane=lane)
        lane_counts.append({**meta0, **values})
        aggregate[sample].update(values)
        detail = {
            **meta0,
            "original_name": file,
            "lane_label": r["lane"],
            "family": r["lib.method.simple"],
            "srr": srr if match else "",
            "srr_candidate": srr,
            "gsm": erec["sample_alias"],
            "ena_match": "unique_read_total_and_stratum"
            if match
            else "provisional_by_elimination_only",
            "machine": erec["experiment_title"].split(" sequencing:")[0],
            "ena_reads": int(erec["read_count"]),
            "input_reads": int(r["InputReads"]),
            "clipped_reads": r["SuccessfullyClippedReads"],
            "genome_qc": r["excerpt.qc.call.genomeMapped"],
            "adapter_confidence": r["adapter.confidence"],
            "adapter_warning": int(warning),
            "authors_corrected_pool": int(switch),
            "notes": r["Notes"],
            "formulated_ids_listed": len(ids.intersection(counts)),
            "formulated_assignments": sum(values.values()),
            "other_assignments": sum(counts[k] for k in other),
            "source_path": path,
            "blob": pins[path]["git_blob"],
            "sha256": sha(payload),
        }
        details.append(detail)
        library_members[sample].append((key0, detail))
    check(
        len(aggregate) == 199 and len({r["srr_candidate"] for r in details}) == 223,
        "Unexpected member count",
    )
    check(all(r["genome_qc"] == "PASS" for r in details), "Unexpected source QC")
    check(
        sum(r["adapter_warning"] for r in details) == 1
        and sum(r["authors_corrected_pool"] for r in details) == 2,
        "QC alerts changed",
    )
    libs = []
    matrix = []
    for sample, group in library_members.items():
        key0 = group[0][0]
        rr = [row for k, row in group]
        check(all(k == key0 for k, row in group), "Invalid lane group")
        four = key0["lab"] == "Lab6" and key0["protocol"] == "4N_B"
        check(
            [r["lane"] for r in rr] == (["1", "2", "3", "4"] if four else ["1"]),
            "Unexpected lane count",
        )
        check(all(r["machine"] == rr[0]["machine"] for r in rr), "Ambiguous instrument")
        values = aggregate[sample]
        lib = {
            **key0,
            "lanes": len(rr),
            "machine": rr[0]["machine"],
            "input_reads": sum(r["input_reads"] for r in rr),
            "formulated_assignments": sum(values.values()),
            "positive_targets": sum(x > 0 for x in values.values()),
            "genome_qc": "PASS",
            "adapter_warning": max(r["adapter_warning"] for r in rr),
            "authors_corrected_pool": max(r["authors_corrected_pool"] for r in rr),
            "srr": "|".join(r["srr"] for r in rr),
            "srr_candidate": "|".join(r["srr_candidate"] for r in rr),
            "gsm": rr[0]["gsm"],
        }
        libs.append(lib)
        matrix.append({**key0, **values})
    strata = sorted({(r["lab"], r["protocol"]) for r in libs})
    check(len(strata) == 25, "Unexpected design")
    design = []
    for lab, protocol in strata:
        sub = [r for r in libs if (r["lab"], r["protocol"]) == (lab, protocol)]
        a = "|".join(r["replicate"] for r in sub if r["pool"] == "SynthA")
        b = "|".join(r["replicate"] for r in sub if r["pool"] == "SynthB")
        check(
            a == "1|2|3|4"
            and b == ("1|2|4" if (lab, protocol) == ("Lab8", "TruSeq") else "1|2|3|4"),
            "Unexpected replication",
        )
        design.append(
            {
                "lab": lab,
                "protocol": protocol,
                "files": sum(r["lanes"] for r in sub),
                "libraries": len(sub),
                "A_replicates": a,
                "B_replicates": b,
                "input_reads": sum(r["input_reads"] for r in sub),
                "formulated_assignments": sum(r["formulated_assignments"] for r in sub),
                "machine": "|".join(sorted({r["machine"] for r in sub})),
                "adapter_warnings": sum(r["adapter_warning"] for r in sub),
                "corrected_labels": sum(r["authors_corrected_pool"] for r in sub),
            }
        )
    items = {
        "library_counts": matrix,
        "library_manifest": libs,
        "run_manifest": details,
        "run_counts": lane_counts,
        "unlisted": unlisted,
        "targets": defs,
        "design": design,
    }
    for name, vals in items.items():
        write(ROOT / (name + ".tsv"), vals)
    info = {
        "files": len(details),
        "libraries": len(libs),
        "strata": len(strata),
        "labs": len({r["lab"] for r in libs}),
        "protocols": len({r["protocol"] for r in libs}),
        "unlisted_entries": len(unlisted),
        "other_ids": len(other_ids),
        "total_input_reads": sum(r["input_reads"] for r in details),
        "formulated_assignments": sum(r["formulated_assignments"] for r in libs),
        "ena_exact_total_matches": sum(bool(r["srr"]) for r in details),
        "genome_qc_pass": sum(r["genome_qc"] == "PASS" for r in details),
        "sha256": {k: sha((ROOT / (k + ".tsv")).read_bytes()) for k in items},
    }
    (ROOT / "verification.json").write_text(
        json.dumps(info, indent=2) + "\n", encoding="utf8", newline="\n"
    )
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
