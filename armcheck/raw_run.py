"""Process single-end small RNA FASTQ and run nested arm audits. See docs/raw.md."""
import argparse
import csv
import gzip
import html
import json
import re
import shutil
import zlib
from collections import Counter
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory

import custom_panel
import local_screen
import mirarmaudit as m
import mra_references as refs

ADAPTERS = ("TGGAATTCTCGG", "AGATCGGAAGAG")
PROBE = 10000
QC = ("sample group adapter probed TGGAATTCTCGG_hits AGATCGGAAGAG_hits trim5 trim3 "
      "reads no_adapter outside_length ambiguous low_quality retained unique raw_sha256 counts_sha256")


def fastq(path):
    """Unwrapped four-line FASTQ. Treat quality as Phred+33 and preserve the sequenced strand."""
    with (gzip.open if path.suffix.lower() == ".gz" else open)(path, "rt", encoding="ascii") as f:
        for i, head in enumerate(f, 1):
            s, plus, q = f.readline().rstrip("\n").upper(), f.readline(), f.readline().rstrip("\n")
            if (not head.startswith("@") or not plus.startswith("+") or len(s) != len(q)
                    or not re.fullmatch("[ACGTN]+", s) or not re.fullmatch("[!-~]+", q)):
                raise ValueError(f"{path.name}: malformed FASTQ record {i}")
            yield s, q


def adapter(value):
    if value.lower() == "auto":
        return "auto"
    motif = value.upper()
    if not re.fullmatch("[ACGT]{8,64}", motif):
        raise ValueError("Adapter must be auto or an exact 8–64 base DNA motif")
    return motif


def inspect_adapter(path, requested):
    reads = 0
    hits = Counter()
    for s, _ in islice(fastq(path), PROBE):
        reads += 1
        for motif in ADAPTERS:
            hits[motif] += motif in s
    if not reads:
        raise ValueError(f"{path.name}: empty FASTQ")
    if requested == "auto":
        (best, n), (_, runner) = hits.most_common()
        if n < 10 or 5*n < reads or runner*10 >= reads or n < 5*runner:
            raise ValueError(f"{path.name}: insufficient or mixed adapter evidence "
                             f"{dict(hits)} in {reads} reads. Inspect the library and supply "
                             "the correct --adapter sequence or per-sample adapter.")
        requested = best
    return requested, reads, *(hits[k] for k in ADAPTERS)


def samples(a):
    root = a.input.resolve(strict=True)
    if not root.is_dir():
        raise ValueError("--input must be a directory")
    entries, labels, seen = [], set(), set()
    for r in m.tab(a.samples, "sample group"):
        sample, group = m.label(r["sample"]), m.label(r["group"])
        if not re.fullmatch("[A-Za-z0-9_][A-Za-z0-9_.+-]*", sample):
            raise ValueError("Use portable sample IDs (letters, digits, dot, plus, dash, underscore)")
        if "path" in r:
            path = (root / r["path"]).resolve(strict=True)
        else:
            choices = [p for suffix in (".fq", ".fastq", ".fq.gz", ".fastq.gz")
                       if (p := root / (sample + suffix)).is_file()]
            if len(choices) != 1:
                raise ValueError(f"{sample}: cannot identify exactly one FASTQ. Supply a path column.")
            path = choices[0].resolve(strict=True)
        if not path.is_file() or not path.is_relative_to(root):
            raise ValueError(f"{sample}: expected a FASTQ file under --input")
        if sample.casefold() in labels or path in seen:
            raise ValueError("Repeated sample or input path")
        labels.add(sample.casefold())
        seen.add(path)
        motif = adapter(r.get("adapter") or a.adapter)
        n5, n3 = int(r.get("trim5") or a.trim5), int(r.get("trim3") or a.trim3)
        if min(n5, n3) < 0:
            raise ValueError("Use nonnegative flank lengths")
        if "donor" in r and r["donor"].strip().casefold() in local_screen.MISSING_DONORS:
            raise ValueError("Missing donor identifier. Use verified codes or omit the donor column.")
        donor = m.label(r["donor"]) if "donor" in r else None
        entries.append((sample, group, path, motif, n5, n3, donor))
    groups = list(dict.fromkeys(row[1] for row in entries))
    if not entries:
        raise ValueError("No samples")
    contrast = a.contrast or (groups if len(groups) == 2 else None)
    if contrast and (len(set(contrast)) != 2 or set(contrast) != set(groups)):
        raise ValueError("Contrast requires exactly two groups, both present in the sample sheet")
    if a.paired:
        by_id = Counter((s[-1], s[1]) for s in entries)
        if (not contrast or not entries[0][-1] or
                any(by_id[d, g] != 1 for d, _ in by_id for g in groups)):
            raise ValueError("--paired requires one sample in each of two groups for every donor")
    return entries, contrast


def prepare(a, entry, path):
    sample, group, source, motif, n5, n3, _ = entry
    motif, n, truseq, neb = inspect_adapter(source, motif)
    counts = Counter()
    total = missed = outside = ambiguous = low = 0
    cutoff = chr(33 + a.min_phred)
    for seq, quality in fastq(source):
        total += 1
        start = seq.find(motif)
        if start < 0:
            missed += 1
            continue
        stop = start - n3
        if not a.min_length <= stop - n5 <= a.max_length:
            outside += 1
            continue
        insert = seq[n5:stop]
        if "N" in insert:
            ambiguous += 1
            continue
        if a.min_phred and min(quality[n5:stop]) < cutoff:
            low += 1
            continue
        counts[insert] += 1
    if not counts:
        raise ValueError(f"{sample}: no usable inserts. Check adapter, flanks and filters.")
    m.emit(path, "sequence count", sorted(counts.items()))
    kept = sum(counts.values())
    if total != missed + outside + ambiguous + low + kept:
        raise ArithmeticError("Read totals disagree")
    return (sample, group, motif, n, truseq, neb, n5, n3, total, missed, outside,
            ambiguous, low, kept, len(counts), m.sha(source), m.sha(path))


def nested(a, panel):
    if a.panel:
        shutil.copyfile(a.panel, panel)
        source = {"type": "user_panel"}
    else:
        with TemporaryDirectory(dir=a.out) as tmp:
            for key in ("mature", "hairpin"):
                name = key + ".fa"
                data = refs.load(key, a.refs / name if a.refs else None)
                (Path(tmp) / name).write_bytes(data)
            folder = a.out / "reference"
            built = custom_panel.build(Path(tmp) / "mature.fa", Path(tmp) / "hairpin.fa", folder, "hsa-")
            shutil.copyfile(folder / "panel.tsv", panel)
            source = {"type": "miRBase_23.1_human", "origin": "local" if a.refs else "HTTPS",
                      "urls": {k: refs.SOURCES[k][0] for k in ("mature", "hairpin")},
                      "status": built["status"]}
    lookup, _ = m.reference(panel)
    labels = {k[0] for k in lookup}
    rules = a.rules
    if not rules:
        known = sorted(labels & {"archive", "exact", "miRBase"})
        if len(known) != 1:
            raise ValueError("Choose the exact and pooled rule labels using --rules EXACT POOL")
        rules = (known[0], "pool")
    if len(set(rules)) != 2 or not set(rules) <= labels:
        raise ValueError("Choose two nested panel rules with --rules EXACT POOL")
    for pair in {p for r, p, arm in lookup if r in rules}:
        for arm in m.ARMS:
            exact = lookup.get((rules[0], pair, arm))
            if not exact or len(exact) != 1 or not exact <= lookup.get((rules[1], pair, arm), set()):
                raise ValueError(f"{pair} {arm}: a single exact sequence per arm must be nested in the pool")
    if a.panel:
        source["input_sha256"] = m.sha(a.panel)
    if labels != set(rules):
        m.emit(panel, "rule pair arm sequence",
               ((rule, pair, arm, tag) for (rule, pair, arm), strings in lookup.items()
                if rule in rules for tag in sorted(strings)))
    return rules, source


def report(base, info, qc, group_summary):
    esc = html.escape
    body = [
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>miRArmAudit | FASTQ</title>',
        '<style>body{margin:3em auto;font:16px/1.55 system-ui;max-width:960px;color:#203647}'
        'table{border-collapse:collapse;width:100%}th,td{padding:.4em;border-bottom:1px solid #ccc}'
        'td{text-align:right}td:first-child{text-align:left}a,h2{color:#145a62}</style>',
        f'<h1>miRArmAudit {m.VERSION} · FASTQ</h1>',
        f'<p>{info["retained"]:,} of {info["reads"]:,} reads retained across {len(qc)} libraries. '
        f'{info["common_pairs"]} pairs meet both rules in every library.</p>',
        '<table><tr><th>Library</th><th>Adapter</th><th>Reads</th><th>Retained</th>'
        '<th>Yield</th><th>Unique inserts</th></tr>',
    ]
    for row in qc:
        body.append(f'<tr><td>{esc(row[0])}</td><td>{row[2]}</td><td>{row[8]:,}</td>'
                    f'<td>{row[13]:,}</td><td>{row[13]/row[8]:.1%}</td><td>{row[14]:,}</td></tr>')
    body += ['</table><p><a href="qc.tsv">Read accounting</a> · <a href="run.json">Settings</a> · '
             '<a href="audit/report.html">Common-coverage audit</a></p>',
             '<h2>Single-library eligibility</h2>',
             f'<p>{info["full"]["observations"]} eligible pair–library observations. '
             '<a href="fast/summary.tsv">Top 1 by arm</a> · '
             '<a href="full/summary.tsv">All omissions</a> · '
             '<a href="full/omissions.tsv">Insert details</a></p>']
    if info["contrast"]:
        g, h = map(esc, info["contrast"])
        body.append(f'<h2>Group comparison · {g} minus {h}</h2>'
                    '<p>Inspect the <a href="ranges/ranges.tsv">lower and upper endpoints</a> '
                    'and <a href="ranges/trials.tsv">individual removals</a>. '
                    'The endpoints include the intact estimate and measure sensitivity, '
                    'without sampling uncertainty.</p>')
        if group_summary["pairs"]:
            size = group_summary["pairs"]
            events = group_summary["changed_trials"]
            body.append('<p>Both shortlists select up to two inserts per arm before checking '
                        'coverage. The fraction method selects the smallest and largest differences '
                        'in mean within-arm fractions. The closest estimate is an observed value. '
                        'A range spanning zero may contain no observation at zero.</p>'
                        '<table><tr><th>Shortlist</th><th>Eligible trials</th><th>Events found</th>'
                        '<th>Both limits recovered</th><th>Largest endpoint error (log₂)</th>'
                        '<th>Closest distance recovered</th></tr>')
            for name, title in (("top2", "Abundance Top 2"), ("fraction", "Fraction difference")):
                found = group_summary[name + "_changed_trials"]
                event_label = f"{found}/{events}" if events else "No events"
                matched = size - group_summary[name + "_pairs_with_missed_endpoint"]
                closest = size - group_summary[name + "_closest_abs_missed"]
                error = group_summary[name + "_max_E"]
                body.append(f'<tr><td>{title}</td><td>{group_summary[name + "_trials"]}</td>'
                            f'<td>{event_label}</td><td>{matched}/{size}</td>'
                            f'<td>{error:.5g}</td><td>{closest}/{size}</td></tr>')
            body.append('</table><p>Events count changes in opposite-sign status relative to the '
                        'first rule. The last three columns compare pairs with the full scan. '
                        '<a href="ranges/summary.json">Summary and file digests</a></p>')
        if info["paired"]:
            body.append('<p>Complete donor pairs. The mean paired difference equals the difference '
                        'of means. The audit/effects.tsv leave-one-out columns omit individual '
                        'libraries, not matched donors.</p>')
    if not info["common_pairs"]:
        body.append('<p>No pair passed the threshold in every library. Group effects are unavailable.</p>')
    (base / "report.html").write_text("\n".join(body) + "</html>\n", encoding="utf-8")


def run(a):
    if not (1 <= a.min_length <= a.max_length and 0 <= a.min_phred <= 93 and a.minimum >= 1):
        raise ValueError("Require positive length and count bounds and a Phred cutoff of 0–93")
    entries, contrast = samples(a)
    base = a.out
    if base.exists() and (not base.is_dir() or any(base.iterdir())):
        raise ValueError("Choose a new or empty output directory")
    base.mkdir(parents=True, exist_ok=True)
    panel, manifest = base / "panel.tsv", base / "manifest.tsv"
    rules, source = nested(a, panel)
    (base / "counts").mkdir()
    qc = [prepare(a, row, base / "counts" / (row[0] + ".tsv")) for row in entries]
    m.emit(base / "qc.tsv", QC, qc)
    m.emit(manifest, "sample group path", ((s, g, f"counts/{s}.tsv") for s, g, *_ in entries))
    donors = None
    if entries[0][-1] and len({s[-1] for s in entries}) >= 2:
        donors = base / "donors.tsv"
        m.emit(donors, "sample donor", ((r[0], r[-1]) for r in entries))
    opts = dict(panel=panel, manifest=manifest, minimum=a.minimum, shared=a.shared)
    audit = m.run(argparse.Namespace(**opts, out=base / "audit", format="tsv",
                                     variants=rules, contrast=contrast))
    screens = {label: local_screen.run(base / label, **opts, rules=rules, donors=donors,
                                        screen=method, fmt="tsv")
               for label, method in (("fast", "local-top1"), ("full", "all"))}
    for key in ("observations", "affected"):
        if screens["fast"][key] != screens["full"][key]:
            raise ArithmeticError("Full and local Top 1 screens disagree")
    group_summary = None
    if contrast:
        import ranges
        group_summary = ranges.from_audit(base / "audit", base / "ranges")
    info = dict(version=m.VERSION, samples_sha256=m.sha(a.samples), panel_sha256=m.sha(panel),
                panel=source, rules=rules, adapter_default=a.adapter, probe_n=PROBE,
                min_length=a.min_length, max_length=a.max_length, min_phred=a.min_phred,
                minimum=a.minimum, shared=a.shared, contrast=contrast, paired=a.paired,
                reads=sum(row[8] for row in qc), retained=sum(row[13] for row in qc),
                common_pairs=audit["variants"]["common_pairs"], **screens)
    report(base, info, qc, group_summary)
    (base / "run.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
    return info


def main(argv=None):
    p = argparse.ArgumentParser(prog="mirarmaudit run", description=__doc__)
    for key in ("input", "samples", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--species", default="human", choices=["human"])
    p.add_argument("--adapter", default="auto", help="auto or exact 3' adapter motif (DNA, 8–64 nt)")
    p.add_argument("--trim5", type=int, default=0, help="Fixed 5' flank length")
    p.add_argument("--trim3", type=int, default=0, help="Fixed flank before the adapter")
    p.add_argument("--min-length", type=int, default=17)
    p.add_argument("--max-length", type=int, default=30)
    p.add_argument("--min-phred", type=int, default=0, help="Phred+33 minimum across insert bases")
    p.add_argument("--minimum", type=int, default=10, help="Minimum counts per arm under both rules")
    p.add_argument("--shared", choices=["allow", "drop"], default="allow")
    g = p.add_mutually_exclusive_group()
    g.add_argument("--refs", type=Path, help="Offline directory of pinned mature.fa and hairpin.fa")
    g.add_argument("--panel", type=Path, help="Offline nested panel in TSV format")
    p.add_argument("--rules", nargs=2, metavar=("EXACT", "POOL"))
    p.add_argument("--contrast", nargs=2, metavar=("GROUP_A", "GROUP_B"),
                   help="Default for two groups: first seen minus second seen")
    p.add_argument("--paired", action="store_true", help="Check balanced pairs with a donor column")
    try:
        print(json.dumps(run(p.parse_args(argv)), indent=2))
    except (ValueError, OSError, EOFError, zlib.error, csv.Error, ArithmeticError) as exc:
        p.error(str(exc))
