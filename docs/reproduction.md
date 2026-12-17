# Reproducing the analyses

Use Python 3.11 or later from the [versioned source](https://github.com/yilin1107/miRArmAudit/releases/tag/v0.4.0). Choose a fresh output directory for every command. The public replay requires no reads or user account.

## Run the public workflow

```sh
python -B -m unittest discover -s tests -v
python -B examples/demo.py demo
python -B examples/replay.py --out replay
```

The tests and demo run offline. The replay retrieves 225 published files for synthetic mixtures and four whole reference files. SHA-256 checks precede analysis. Outputs stay on the local machine. A successful replay ends with `replay.json`, including the software version, source checksums, coverage totals and hashes of all other outputs. If it stops early, inspect the error and restart in a new directory.

| Question | File under replay/ | Expected for the pinned sources |
| --- | --- | --- |
| Which settings support a contrast? | standards/coverage.tsv | 43 possible pairs in 25 settings. 18 pass in every setting. |
| How close are observations to the formulation? | standards/errors.tsv and standards/standards.svg | 20 shared pairs across nine settings. The command verifies all nine medians to seven decimal places. |
| How does version choice affect coverage? | primary/build.json, strict/build.json and policies.tsv | Of 1,020 human pairs with matching case, 400 and 355 are assigned under the two policies. These counts depend on the precursor rule. |
| Which pairs yield a fixed-start pool? | pools/decisions.tsv and pools/panel.tsv | 969 accepted without exclusions. Multiple compatible precursors, missing matches and short products are recorded separately. |

The [standards analysis](standards.md) reconstructs the numbers behind the coverage and error panels (Figure 2A–B). It uses published mapped counts. Repeating read-level alignment, timing or the other study figures requires separate inputs and tools. The [worked example](../EXAMPLES.md) explains the algorithm with invented counts. It does not reproduce any study cohort.

## Evaluate a selection and its complement

```sh
python -B examples/replay.py --names names.txt --out selection
```

Provide one case-sensitive pair name per line, with no header or arm suffix. The two reference builds use only those names. The fixed-start pool builder excludes those same names from all human pairs **before** testing precursor compatibility. This changes the set being assessed. For the original 72 names, 67 pairs match under the primary convention and 57 under the strict convention. Of the 72 exclusions, one would also fail the distinct-precursor requirement. The resulting complement has 898 accepted pairs.

The [reference workflow](references.md) uses the miRBase and RNAcentral records to check sequence concordance after the fact. These records do not determine how the original names were chosen or where the archived sequences ended. The selected names and historical endpoints are not supplied. A different name list defines a different experiment.

## Run from local sources

Supply the upstream repository root and a directory containing `mature.fa`, `hairpin.fa`, `mirgenedb.fasta.gz` and `mirgenedb.tsv` exactly as downloaded. See [sources and terms](sources.md).

```sh
python -B examples/replay.py --offline --upstream upstream --inputs inputs --out offline-run
```

## Count your own libraries

Prepare a [manifest](../README.md#use-your-own-inputs). Run each series separately so that the complete-coverage requirement applies to the intended libraries. The local screen can retain additional observations where only a subset of libraries passes.

```sh
python -B armcheck/mirarmaudit.py --panel replay/pools/panel.tsv --manifest manifest.tsv --variants miRBase pool --out common
python -B local_screen.py --panel replay/pools/panel.tsv --manifest manifest.tsv --rules miRBase pool --donors donors.tsv --screen all --out local
python -B local_screen.py --panel replay/pools/panel.tsv --manifest manifest.tsv --rules miRBase pool --donors donors.tsv --screen local-top1 --out top1
```

Omit `--donors` when grouping is unknown. The full scan reports every influential omission. Compare results using the same sharing policy, threshold and eligible observations. Check positive support before treating an out-of-donor rank as informative. For a two-group comparison add `--contrast A B` to the first command with the exact group labels. The difference of two means does not account for pairing.

## Scope of each source

[Plasma protocol comparisons](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118125), [circulating small RNAs](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199533) and [thyroid tissues](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57780) are separate public studies. The example commands accept user-prepared inserts and manifests. They do not download these studies, infer donor identities or reproduce matched-tissue permutations. Protect input lists, reports, sequences and file fingerprints according to their data-use terms.
