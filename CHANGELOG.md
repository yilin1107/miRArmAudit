# Changes

## 0.6.0 · 19 December 2026

- Compare selection by signed differences in mean within-arm fractions with abundance Top 2 in `mirarm-ranges` and two-group `mirarmaudit run`. Selection uses rational scores reconstructed from integer per-library counts.
- Append endpoint errors, signed results nearest zero, driver identities, shortlist flags and trial margins to the existing tables. Two-group FASTQ reports include a summary of shortlist performance.
- Preserve binary64 values across counter TSV round trips. Absolute contrasts below 10⁻¹² are ties. Endpoint and closest-distance recovery use a separate tolerance of 10⁻¹⁰.
- Include an [offline example](docs/ranges.md) with four artificial libraries and regression tests for boundary values, ties, coverage and incomplete trial data.

## 0.5.0 · 18 December 2026

- Added the Windows quickstart, a sample sheet template and external FASTQ checks in [validation](docs/validation.md).
- Reject missing donor codes even for a single donor pair.
- Added a single-end raw FASTQ command, per-library QC, optional paired checks and a synthetic regression.
- Added group contrast ranges, directional changes, ranks and endpoint drivers.
- Integrated local screening in the installed package and added a study replay with separate data dependencies.
- Preserved previous version labels for the 0.3.0 resource logs and 0.4.0 matched screen benchmarks.


## 0.4.0 · 18 December 2026

- Reproduce synthetic-mixture coverage and contrast errors with `mirarm-standards`. The command verifies 225 source objects, reports 25 coverage values and nine shared-panel errors and draws both results in an SVG.
- Build countable reference panels with `mirarm-references`. Both version policies retain explicit records of ambiguous and absent assignments.
- Run `examples/replay.py` for a combined replay with output checksums and optional name exclusions. User-supplied reference files and a local upstream checkout support offline use.
- Retain the counting, ratio, omission and library-specific screening algorithms from 0.3.0.

## 0.3.0 · 18 December 2026

First public source release. The five command-line entry points support exact counting, construction of panels, ranking single-sequence omissions and checking for complementary targets. The separate source script `local_screen.py` adds library-specific eligibility and optional ranking using other donors. Donor mappings reject missing-value placeholders.

The example and expected results use constructed strings. Users supply their own reference files and sample data. No reference collection or research dataset is bundled.
