# Public FASTQ checks for miRArmAudit 0.6.0

These checks use public human cell-line libraries that are separate from the bundled synthetic examples and the study replay. Each check starts from untrimmed single-end reads. All three scripts call the installed command and independently recount every retained insert. The two multi-library checks also recalculate arm totals from the generated panel, repeat the omission calculations and verify both endpoints of the group contrast. They test implementation agreement conditional on the panel and trimming choices. They cannot establish biological accuracy, a clinical effect or a preferred counting rule.

## Repeat the checks

Use a source checkout with Python 3.11 or later. The following commands install the CLI and request public downloads. Keep Python assertions enabled. Use new work directories.

~~~sh
python -m pip install .
python -B examples/verify_ena_full.py --work validation-run/ena-full --fetch
python -B examples/verify_ena.py --work validation-run/ena --fetch
python -B examples/verify_encode.py --work validation-run/encode --fetch
~~~

Pass `--refs DIR` to use local pinned miRBase 23.1 files. Otherwise the command retrieves them. Pass `--cli PATH` for an installed command outside PATH. Each completed check writes `verification.json` and a `run/` directory. Repeat using `--verify-only` in place of `--fetch` to check the retained files. The scripts check digests before analysis. On an interrupted transfer, rerun with the same cache if no run directory has been created. When source bytes or reference hashes differ, investigate the version before using a new file.

All checks used the default human panel of 969 paired targets, the 17–30 nt insert filter, no quality cutoff and an eligibility threshold of 10 reads on each arm under both definitions. An observation is one target pair in one library. A local event occurs when removing a single additional sequence changes whether exact and pooled counts favor opposite arms. Group trials use one omission across the entire contrast. The full scan checks every additional sequence in the panel, including zero-count entries.

| Input | Reads checked | Retained | Eligible observations | Pairs eligible across all libraries | Local trials, full | Group trials |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ENA, one complete file | 653,470 | 377,387 | 14 | 14 | 165 | Single group |
| ENA, three fixed prefixes | 375,000 | 319,538 | 7 | 2 | 84 | 24 |
| ENCODE, two complete files | 16,723,885 | 11,255,286 | 147 | 51 | 1,755 | 609 |

## ENA · one complete library with automatic detection

The [whole-file check](../examples/verify_ena_full.py) covers [SRR12463631](https://www.ebi.ac.uk/ena/browser/view/SRR12463631), a 50 nt single-end miRNA library from parental MDA-MB-231 cells in [PRJNA657635](https://www.ebi.ac.uk/ena/browser/view/PRJNA657635). The 13,052,734 compressed bytes match ENA MD5 `f2f441accc8f359d1f9a7d76afe59026`. If HTTPS is unavailable, retrieve the [same file by anonymous FTP](ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR124/031/SRR12463631/SRR12463631.fastq.gz) as `validation-run/ena-full/SRR12463631.fastq.gz` and omit `--fetch`. Both MD5 and SHA-256 are checked before analysis. We used the FTP copy.

The automatic probe found the `TGGAATTCTCGG` prefix in 9,550 of 10,000 reads. The independent recount agreed on all 41,547 distinct retained sequences. Three of 14 eligible pairs favored opposite arms under exact and pooled rules. The local Top 1 and full screens flagged the same pair, hsa-miR-452, with one event in 28 and two events in 165 trials, respectively. One library allows a local screen only.

## ENA · three fixed prefixes with automatic detection

For [PRJNA509424](https://www.ebi.ac.uk/ena/browser/view/PRJNA509424) we read the first 125,000 complete records in each TruSeq file. The three 4 MiB compressed prefixes were obtained twice and agreed byte for byte. Full downloads were interrupted. The [ENA checker](../examples/verify_ena.py) verifies HTTP byte ranges 0–4,194,303 and SHA-256 for both the compressed prefix and the extracted records. Whole-file MD5 values in the script are archival metadata only. To work offline supply the exact prefixes under `slices/<run>.gz` in the work directory and give the command `--refs DIR`.

| Run | Group label | Adapter hits in first 10,000 | Retained |
| --- | --- | ---: | ---: |
| [SRR8311267](https://www.ebi.ac.uk/ena/browser/view/SRR8311267) | HEK293T | 9,788 | 103,296 |
| [SRR8311270](https://www.ebi.ac.uk/ena/browser/view/SRR8311270) | HeLa | 9,806 | 112,516 |
| [SRR8311271](https://www.ebi.ac.uk/ena/browser/view/SRR8311271) | HeLa | 9,778 | 103,726 |

Automatic detection selected `TGGAATTCTCGG` in all three libraries. The independent calculation agreed for 2,907 pair–library combinations. No local changes occurred across 14 Top 1 or 84 full trials. The two most abundant additional sequences per arm missed an endpoint for each of the two evaluable group contrasts. The fixed prefixes have limited coverage. The HEK293T minus HeLa labels exercise the software without making any genotype or biological inference.

## ENCODE · explicit adapter and 5′ trimming

The [ENCODE checker](../examples/verify_encode.py) uses one complete 43-cycle file from [K562](https://www.encodeproject.org/experiments/ENCSR638BGL/) and one from [HepG2](https://www.encodeproject.org/experiments/ENCSR201MAS/). The initial automatic probe correctly stopped on insufficient evidence. Specifying `--adapter ACGGGCTA --trim5 6` allowed both files to run. We verified the archive MD5s, compressed file SHA-256 values, 1,171,151 distinct insert rows across the two files and 1,938 pair–library combinations. See the [protocol links and numerical checks](encode.md) for the effective length limit and a worked example of a missed endpoint.

## Interpretation

The fast screen and full scan identified the same 12 affected ENCODE observations. The full scan found 15 local changes and the fast screen found 12. Across 51 pairs, restricting each arm to the top two additional sequences missed at least one endpoint for 11 pairs. A screen can identify the affected observations while underestimating how much an estimate moves. This result is specific to these input files. Each ENCODE group has one file.
