# Replaying the standards, orientation and comparator results

The study archive supplies `../study_data/stand_inputs/` separately from the MIT source tree. Use the original study supplements S8, S12–18, S26–28, S33, S47–48 and S83–84 under `../study_data/tables/`. Treat the inputs and the source as separate materials. More details on reference versions and attribution appear in [sources](sources.md).

## Short replay from measured counts

Run in the source root. Reference environment was CPython 3.12.10 on Windows, NumPy 2.4.4 and pandas 2.3.3. Use a fresh destination for every command that creates a study run. Keep Python assertions enabled.

~~~sh
python -m pip install numpy==2.4.4 pandas==2.3.3
python -B study/stand.py --inputs ../study_data/stand_inputs --tables ../study_data/tables --out ../checked
~~~

With dependencies installed this run needs no network access. It checks 97 input digests. A successful run produces `verification.json`, a command log, a working copy of the scripts in `study/stand_legacy/` and 22 regenerated tables. The comparison requires matching row order and columns, numeric relative tolerance 1e−8 and absolute tolerance 1e−9. The original inputs remain intact.

- **Figure 2.** The 199 library-level mapped count vectors derive from 223 lane-level files. The second analysis starts from 48 full-depth forward projections with 607,367,007 source records in total. These 48 libraries also occur in the first analysis. S12–18 and S27–28 cover contrasts, thresholds, calibration error, sign errors and technical sensitivity. Unlisted formulated targets in sparse count files contribute zero. The nominal effects use the concentration ratios in `study/truth_pairs.tsv`.
- **Figure 3.** The orientation check starts from 32,064 per-target records across 48 libraries and two length rules, then 2,672 records for the deeper eight-library check. It verifies sampling coordinates, read totals and direct counts, recomputes the 516 setting-by-pair rows and 43 depth rows, and checks summaries, complementary dyads, paired errors and S33. At cutoff 10, the primary two-alignment comparison contains 152 estimates, 139 with nonzero nominal effects. Wrong signs total four under the default search and one with forward search.
- **Figure 4.** Reconstruct the original panel from S26. Recalculate miRDeep2 intersections using the 71-pair precursor projection, and IsoMiRmap results using the positive audit counts, assignment categories and mature accession lists for 52 public libraries. Sequence-plus-accession reconstruction agrees for 90, 117 and 342 paired observations. Restricting to exclusive assignments produces 14 discordances among 315 eligible thyroid observations. Historical time summaries are recalculated from the S47 logs. Measurements in S84 are checked against S83. Neither comparison promises that another machine will reproduce elapsed seconds.

## Cross-check from public source files

First create `../geo` with [the GEO workflow](geo.md). The additional command below verifies each positive panel count against the GEO projections. It also reconstructs all 52 measured screen inputs byte for byte from the full sequence exports. The original timing projections included an auxiliary set of 86 standard-arm definitions. Sequences outside the 72-pair panel are ignored by the screen. With `--reference`, the script downloads two pinned upstream files and verifies all 334 synthetic targets against the combined reference with 1,237 distinct strings. Omit this flag to run without a download.

~~~sh
python -B study/stand.py --inputs ../study_data/stand_inputs --tables ../study_data/tables --geo ../geo --reference --out ../replayed_stand
~~~

Use the study panel only under its applicable terms. A custom or freshly annotated panel defines a separate analysis. The [synthetic study](https://doi.org/10.1038/nbt.4183), [GSE94585](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94585) and [CrossU01 source files](https://github.com/rspengle/CrossU01_exRNA_Manuscript2017/tree/e055602f59d3ff76ee051d59d7ebfd9b90028686/data) supply the benchmark inputs. To rebuild mapped counts from the 225 pinned Git objects and recompute the contrasts, run from the newly created `../replayed_stand/` directory.

~~~sh
python calibrators/prepare.py
python crosslab.py mapped
~~~

The [public standards workflow](standards.md) provides an independent check of 25 coverage and nine median-error values.

## Remeasure the two screens

From the source root, supply the extracted [v0.4.0 source](https://github.com/yilin1107/miRArmAudit/releases/tag/v0.4.0) at commit 272952ad000ddce08b0919efb997ff6ab83178ba. Use the preceding replay with `--geo` to recover the exact timing inputs. The `--source` option selects the software under test. Omitting it measures the current checkout. The archived wrapper hash predates this path selector. The measured screen and count reader retain the recorded v0.4.0 hashes. Never overwrite archived timing tables with new measurements.

~~~sh
python study/stand_timing.py --source ../miRArmAudit-0.4.0 --geo ../replayed_stand --rounds 6 --out ../new_timings
~~~

The script alternates screen order within each series and rotates series order across rounds. Each timed process includes Python startup, input loading, ranking (including donor ranks), omission testing and output. It checks the same library-by-pair eligibility and affected flags across all 36 processes. In the reported runs 194 of 1,049 eligible observations were affected, across 30, 13 and 9 libraries. Testing the largest extra tag per arm in each library required 2,098 omission evaluations and found 194 events. The full scan evaluated 12,694 and found 273 events. These counts use library-specific coverage. S83–84 and `comparators/screen_environment.json` record the benchmark. Windows uses kernel CPU time and peak working set in MiB. Other systems report CPU time with peak memory unavailable. The older S47–48 measurements used v0.3.0 and different workloads. Their logs and software hashes are retained in `comparators/runtime_environment.json`. The new matched comparison measures neither FASTQ processing nor the broader annotation work of IsoMiRmap.

## Optional independent heavy reruns

The following are separate source-level paths. They use large downloads, external software and new output files. Run in a fresh working copy of `replayed_stand/` produced with both options above. Keep an untouched copy of the checkpoints for comparisons. Do not distribute fetched dependencies or third-party reference files with the code.

### Full-depth and orientation processing

Provide SRA Toolkit 3.4.1, Bowtie 2 and bowtie2-build 2.4.4. The reference run extracted with Windows Python 3.12.10 and aligned with Ubuntu Python 3.10.12. Use the same archive routes as the study (40 NCBI SRA and 8 ENA FASTQ), recorded MD5 values, read names, qualities and order. Allow space for complete archives, extraction scratch and alignment outputs. The first command stages the original archive layout without duplicating downloads.

~~~sh
python orientation/acquire.py --base . --jobs 3
python study/quantify.py --tool fasterq-dump --workers 3
python fourN/quantify.py --sra-tool fasterq-dump --workers 3
python crosslab.py both
python support.py
python orientation/extract_real.py --base . --tool fastq-dump --workers 6
python3 orientation/align_real.py --jobs 4 --threads 4
python orientation/summarize.py
python orientation/depth_real.py extract --base . --tool fastq-dump --jobs 6
python3 orientation/depth_real.py align --jobs 4
python orientation/depth_real.py summarize
python orientation/verify_real.py
python strand_summary.py
~~~

The fixed adapters begin TGGAATTCTCGG (TruSeq and 4N_B) or AGATCGGAAGAG (NEBNext). The 4N_B extraction also removes four bases at both insert ends. The primary intervals retain 125,000 valid 17–30 nt inserts in each of four blocks per library. The depth experiment uses 750,000 per block from the same eight Lab5 TruSeq archives. See `orientation/windows.tsv` and `orientation/depth_windows.tsv` for one-based coordinates. The two Bowtie 2 calls use the same index and reordered streams, changing only `--norc`. An updated archive or aligner can change tie resolution.

### Human GEO comparators

These commands need the **complete** filtered 17–30 nt GEO exports from `geo/external_a/`. Full exports preserve the per-file SHA-256 in `external_a/*/audit.tsv`. For IsoMiRmap the program expands sequence frequencies with constructed read labels and constant quality. Those data cannot restore sequencing order or original base qualities. Run from `../replayed_stand/`. Bash, Perl 5.34.0 and Bowtie 1.3.1 including bowtie-build are needed for the miRDeep2 quantifier. On Windows the helper invokes WSL Ubuntu-22.04 for the Perl tool. The wrapper downloads pinned source and checksums for [miRDeep2](https://github.com/rajewsky-lab/mirdeep2/tree/0a7bde6a00735a6cff7b742433c16d046c1d0ff4) and the reference hairpins. The IsoMiRmap wrapper uses [commit 08ef5d4](https://github.com/TJU-CMC-Org/isoMiRmap/tree/08ef5d4e6f9c5408e5152abf7cd063ba73cc516d) and its miRBase v22, GRCh38 BundleRev_001.

~~~sh
python comparison/fetch.py
python comparison/external_align.py --source ../geo/external_a
python comparators/matched.py --inputs projection --deep-dir comparison/work
python comparators/fetch_isomirmap.py
python comparators/run_iso.py --source ../geo/external_a --workers 3
python armcheck/mirarmaudit.py --panel armcheck/data/panel.tsv --manifest ../geo/external_a/GSE118125/manifest.tsv --inserts --out complete/GSE118125
python armcheck/mirarmaudit.py --panel armcheck/data/panel.tsv --manifest ../geo/external_a/GSE199533/manifest.tsv --inserts --out complete/GSE199533
python armcheck/mirarmaudit.py --panel armcheck/data/panel.tsv --manifest ../geo/external_a/GSE57780/manifest.tsv --inserts --out complete/GSE57780
python comparators/summary_iso.py --results complete
~~~

The above comparator scripts rerun third-party tools on public exports. Run each from a clean work directory and compare against `../study_data/stand_inputs/comparators/`. Full-depth processing, independent alignments and fresh resource measurements are outside the short replay.
