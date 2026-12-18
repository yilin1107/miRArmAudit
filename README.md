# miRArmAudit

**How much does the choice of a mature sequence change the apparent balance of the two microRNA arms?** miRArmAudit counts exact insert matches under alternative sequence definitions and compares log₂(5p / 3p). It can remove each additional isomiR in turn to identify which sequences change a conclusion.

## Start with raw FASTQ

miRArmAudit 0.6.0 accepts single-end small RNA FASTQ or FASTQ.gz and a tab-separated sample sheet with sample, group and an optional path. With Python 3.11 or newer, run from the source directory or install with `python -m pip install .` and replace `python -B armcheck/mirarmaudit.py` by `mirarmaudit`.

~~~sh
python -B armcheck/mirarmaudit.py run --input fastq --samples samples.tsv --species human --adapter auto --out results
~~~

Open results/report.html and review qc.tsv. The human default retrieves pinned miRBase files, constructs a nested panel and runs both local and full screens. Supply --refs or --panel for offline inputs. Adapter detection checks two exact motifs and stops on weak or conflicting evidence. Supply other adapters and known flank lengths explicitly. Two-group runs include signed changes and both limits of the group contrast after single omissions. Read the [raw guide](docs/raw.md) and [range definitions](docs/ranges.md).

For an offline smoke test with four synthetic libraries run `python -B examples/raw_demo.py raw_demo`. On Windows, extract the [source ZIP](https://github.com/yilin1107/miRArmAudit/releases/tag/v0.6.0) and follow the [quickstart in Traditional Chinese](quickstart/README_zh.md). The ZIP includes the launcher, a sample sheet template and the source tree. The wheel installs the command-line tools only.

See [external FASTQ checks](docs/validation.md) for two independent public sources, exact inputs, acceptance checks and limits of interpretation.

## Inspect a group contrast

With two groups, open `results/report.html` for event recovery, endpoint errors and the observed distance closest to zero. The report compares the two most abundant additional sequences per arm with a shortlist selected by differences in mean within-arm fractions. Both are checked against the full scan. Trace each result to its sequence in `results/ranges/trials.tsv`.

For count files, supply the labels used in your panel and manifest.

~~~sh
mirarmaudit --panel panel.tsv --manifest manifest.tsv --variants exact pool --contrast A B --out audit
mirarm-ranges --audit audit --out directions
~~~

From a checkout, try `python -B examples/shortlists.py toy`. In this [four-library example](docs/ranges.md) one shortlist recovers both limits but misses the observed contrast closest to zero. The other recovers the closest value but misses the lower limit. No network access is needed.

## Reproduce the research examples

See the [study guide](docs/study.md) for the offline and upstream modes of study/reproduce.py. The study scripts use separate research inputs and scientific Python packages. The software alone includes an artificial example. No sample data are uploaded.

## Try the counter offline

From this source tree, run the following commands with Python 3.11 or later. The core tool and tests require only the standard library.

```sh
python -B examples/demo.py demo
python -B -m unittest discover -s tests -v
```

Open `demo/audit/report.html`. The example constructs two pairs and four libraries from invented strings and counts. In the first red library, the exact rule favors 3p (10 versus 16 reads), while pooling favors 5p (22 versus 16). Removing either of two extra 5p tags produces a tie. See the [worked example](EXAMPLES.md) for the expected tables, denominators and individual commands. Choose a new output directory for each run.

## Reproduce the public analyses

Run the reference and mapped standards workflow below from a source checkout. It retrieves complete public reference files and counts for synthetic standards over HTTPS. It verifies the inputs, runs the benchmark, compares two annotation policies and builds fixed-start 3′ pools. No sample or target list is uploaded.

```sh
python -B examples/replay.py --out replay
```

Inspect `replay/standards/standards.svg` for coverage and median error, `replay/policies.tsv` for the effect of version choice, and `replay/replay.json` for the source versions and output checksums. The [reproduction guide](docs/reproduction.md) explains expected values, optional study inputs and the scope of the public checks.

To run one component from an installed package, use a new output directory.

```sh
mirarm-standards --out standards
mirarm-references --all-human --out refs
mirarm-references --all-human --policy strict --out refs-strict
```

The [standards workflow](docs/standards.md) checks 25 laboratory and protocol combinations and nine median errors against the published input design. The [reference builder](docs/references.md) resolves mature products from miRBase 23.1 and MirGeneDB records in RNAcentral 28.0. It reports missing and ambiguous pairs explicitly. See [source terms](docs/sources.md) before sharing outputs.

## Use your own inputs

Prepare UTF-8 tab-separated files with header rows.

| File | Required columns | Interpretation |
| --- | --- | --- |
| Panel | `rule`, `pair`, `arm`, `sequence` | One sequence assignment per row. Use `5p` or `3p`. Reference sequences contain A, C, G and T after case normalization and U-to-T conversion. |
| Manifest | `sample`, `group`, `path` | One unique sample and distinct input path per row. Relative paths resolve from the manifest directory. |
| Counts | `sequence`, `count` | Exactly two columns. Use nonnegative integer counts of complete inserts. Trimmed four-line FASTQ files with `.fastq` or `.fq` extensions also work. Both formats support gzip. |
| Optional donor map | `sample`, `donor` | For the local screen, identify libraries from the same donor so their counts can be excluded together when ranking by other donors. |

For direct counting, supply trimmed inserts in the sequenced orientation. The separate run command performs adapter trimming on raw input. The counter matches the complete insert without alignment, trimming or mismatch tolerance. Use FASTA files you have permission to process, or define a panel yourself. The [example commands](EXAMPLES.md#run-individual-stages) also show how to build the two rules from paired mature and precursor FASTA records.

```sh
python armcheck/mirarmaudit.py --panel panel.tsv --manifest manifest.tsv --variants exact pool --out audit
python local_screen.py --panel panel.tsv --manifest manifest.tsv --rules exact pool --screen all --out screen
```

Replace `exact` and `pool` with the rule labels in your panel. For the nested screen, the pooled set must contain the exact set for each arm. The custom FASTA builder defaults to the labels `miRBase` and `pool`. The label alone says nothing about the origin of a file.

## Interpret the results

- **Coverage.** By default, both arms must have at least 10 counts under each rule. The main comparison requires support in every library. The local screen evaluates each eligible pair and library separately. Keep excluded observations separate from observations without a change.
- **Direction.** Positive log ratios favor 5p and negative values favor 3p. Opposite calls require strictly different signs. Ties stay in the denominator. An optional `--contrast A B` reports the mean log ratio in group A minus the mean in group B. These are descriptive differences.
- **Sharing.** The default `--shared allow` credits a tag to each of its assignments within a rule. Use `--shared drop` to remove tags shared within that rule. Counts across targets may overlap.
- **Omissions.** The full screen tests each additional sequence in its assigned arm with all other assignments held fixed. For nested rules, `--screen local-top1` checks the largest additional count on each arm in each eligible library. It can flag a change in opposite status without listing every influential tag. A rank computed across libraries answers a different question. A rank among other donors can exist even for a tag with zero counts there. Check support before interpreting that rank.

## Optional installation

From the source root run `python -m pip install .` in a virtual environment. Building requires setuptools and wheel. Each command accepts `--help`.

| Command | Purpose |
| --- | --- |
| `mirarm-standards` | Recalculate coverage and errors from the multi-site synthetic mixtures. |
| `mirarm-references` | Build an arm panel from pinned miRBase and RNAcentral records. |
| `mirarmaudit` | Count targets and compare rules, with optional group contrasts and single-sequence omissions. |
| `mirarm-panel` | Convert labeled FASTA inputs to an exact-match panel. |
| `mirarm-custom` | Build exact and pooled definitions from mature and precursor FASTA files. |
| `mirarm-ranges` | Compare both shortlists with the full scan for events, endpoints and nearest-to-zero results. Report signed changes and sequence drivers. |
| `mirarm-rank` | Compare count-ranked subsets with the full omission scan from a completed audit. |
| `mirarm-strand` | Flag distinct reverse complements in a supplied background. A hit alone cannot establish read orientation. |

Run `python local_screen.py --help` in the source checkout for the companion screen. The installed FASTQ workflow runs both screens. The standalone wrapper, examples and tests are included in the source distribution.

## License, attribution and privacy

The [MIT License](LICENSE) covers the original software, documentation and synthetic examples in this repository. Cite the version and commit using [CITATION.cff](CITATION.cff). Record the source, release, checksums and applicable terms of your own references separately.

No third-party annotation collection, study panel or participant data is included. The software license grants no rights to those materials. Results can contain identifiers, sequences, counts and file fingerprints. Keep sensitive inputs and outputs in an approved environment. Use invented inputs for public bug reports.
