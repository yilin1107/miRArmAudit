# A worked example with invented sequences

Run these commands from the source checkout with Python 3.11 or later. The example uses the Python standard library, runs offline and requires a new output directory. On Windows, `py -3.12` can replace `python` if that version is installed.

```sh
python -B examples/demo.py demo
python -B -m unittest discover -s tests -v
```

Open `demo/audit/report.html` locally. Inspect `demo/built/decisions.tsv` to see how the two pairs were selected, then compare the tables below. Tests generate fresh inputs in a temporary directory and remove them on completion. Use a fresh name for each run, such as `demo-2`.

## What the example illustrates

The generator constructs four 19-base strings from repeating patterns. It places each pair into a longer string and invents counts for four libraries. The groups `red` and `blue` and the block labels are arbitrary. The custom panel tool uses `miRBase` as its default exact-rule label even for these generated strings. The example uses no database files. It checks program behavior only.

The builder accepts two pairs and generates 24 assignments. Four are exact references and 20 belong to the pooled rule. Each pool includes the reference and four alternative lengths, spanning 18 to 22 bases with the same start.

For `toy-Alpha` in `red1`, the exact counts are 10 on the 5p arm and 16 on the 3p arm. Two longer 5p tags contribute six counts each, shifting the pooled counts to 22 and 16. Omitting either tag yields a tie at 16. Both omissions change whether the rules favor opposite arms. They affect the same pair in the same library, so two events contribute one affected observation.

| Output under `demo/` | Expected result |
| --- | --- |
| `built/audit/eligibility.tsv` | With a minimum of 10 per arm per rule, only `toy-Alpha` passes in all four libraries. The rules favor opposite arms in 2 of 4 observations. |
| `audit/contrasts.tsv` | For `toy-Alpha`, the red minus blue difference in mean log2(5p/3p) is −0.2630 under the exact rule and +0.6885 under pooling. |
| `rank/summary.tsv` | Ranking by total counts across libraries, Top 1 tests two tags and finds one changed trial. The full scan tests eight and finds two. Both identify two affected observations. |
| `all/summary.tsv` | The library-specific screen admits three more observations from `toy-Beta`. Across seven eligible observations it tests 56 omissions and finds four events in three observations. |
| `local-top1/summary.tsv` | Selecting the highest-count tag per arm within each library tests 14 omissions and finds three events in three observations. |
| `all/eligibility.tsv` | `toy-Beta` in `blue2` has only two 5p counts. Its status is `below` and its affected flag is `NA`. |
| `flags.tsv` | Only `toy-Alpha` 5p has a distinct reverse complement in the generated background. This flag records a sequence match. |

The ranking table counts one trial per omitted tag across all libraries for each completely supported pair. The library-specific tables count a separate test in each eligible library. A tie counts as neither arm being favored. These distinctions explain the different totals.

## Compare group shortlists

Run `python -B examples/shortlists.py toy` from the checkout root. The [four-library walkthrough](docs/ranges.md) explains the expected events, endpoints and nearest contrasts. For the count audit above, run `python -B armcheck/ranges.py --audit demo/audit --out demo/directions`. The closest value for toy-Alpha is +0.076002. Both shortlists reproduce the limits.

## Run individual stages

The following commands reproduce the example in a second directory. The first command writes only the invented inputs. The custom builder also runs an initial eligibility audit. The separate audit command adds a group contrast.

```sh
python -B examples/demo.py demo-steps --inputs-only
python -B armcheck/panel_from_fasta.py --fasta exact demo-steps/mature.fa --out demo-steps/exact.tsv
python -B armcheck/custom_panel.py --mature demo-steps/mature.fa --hairpin demo-steps/precursor.fa --manifest demo-steps/manifest.tsv --out demo-steps/built
python -B armcheck/mirarmaudit.py --panel demo-steps/built/panel.tsv --manifest demo-steps/manifest.tsv --variants miRBase pool --contrast red blue --out demo-steps/audit
python -B armcheck/rank_omissions.py --run demo-steps/audit --out demo-steps/rank
python -B armcheck/strand_audit.py --panel demo-steps/exact.tsv --background demo-steps/background.tsv --out demo-steps/flags.tsv
python -B local_screen.py --panel demo-steps/built/panel.tsv --manifest demo-steps/manifest.tsv --rules miRBase pool --donors demo-steps/blocks.tsv --screen all --out demo-steps/all
python -B local_screen.py --panel demo-steps/built/panel.tsv --manifest demo-steps/manifest.tsv --rules miRBase pool --donors demo-steps/blocks.tsv --screen local-top1 --out demo-steps/local-top1
```

The block table lets the screen calculate ranks using counts outside the current block. The tests also combine both red libraries into one block and verify that the tool excludes both together. Omit `--donors` if the grouping is unknown.
