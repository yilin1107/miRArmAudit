# Replay the public GEO studies

This workflow reconstructs both target panels, converts three deposited data formats into whole-insert counts, recomputes coverage and all single-omission results, and verifies 35 supplementary tables used in the public examples. It runs from a source checkout with Python 3.11 or later and the standard library. Reserve space for the original files, decompressed counts and result tables. Each run needs a fresh output path.

## From public source files

Place the study supplement `S26_arm_crosswalk.tsv` under `../study_data/tables/` beside the checkout. The original target names, exact sequences, precursor ends and historical alternatives are fixed by S26. Running the current reference builder with default settings can change that historical comparison.

```sh
python -B study/geo.py --inputs ../study_data/tables --cache ../geo_cache --out ../geo
```

The script downloads only complete upstream files over HTTPS and checks their SHA-256 digests. No study inputs are transmitted. If a download is unavailable, place the verified file under its original filename in the cache. To forbid all network requests, provide all eight files and add `--offline`. Expected digests and source URLs are in [geo_convert.py](../study/geo_convert.py) and [mra_references.py](../armcheck/mra_references.py). Later releases may require different identifiers. A failed hash check stops the replay.

| Public input | Files in the cache | Samples and interpretation |
|---|---|---|
| [GSE118125](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE118125) | `GSE118125_isomiR_expression_matrix.txt.gz`, `GSE118125_series_matrix.txt.gz` | 30 plasma libraries from three donors, two draws per donor and five workflows per draw. Read the count columns from the downsampled matrix. |
| [GSE199533](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE199533) | `GSE199533_NAFLD_isomiR_sample_miRge3.gff.gz`, `GSE199533_series_matrix.txt.gz` | 13 plasma libraries. Check GFF column order against the subject IDs, require passing records and compare Expression with Hits. |
| [GSE57780](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE57780) | `GSE57780_RAW.tar`, `GSE57780_series_matrix.txt.gz` | Three donors with primary tumor, normal thyroid and nodal tissue. Read nine collapsed clean FASTA files and the multiplicity in each header. |
| [miRBase](sources.md) | `mature.fa`, `hairpin.fa` | The study version of the two FASTA files creates the additional human panel with the 72 original names excluded. |

The three submissions supply processed sequence counts. The archive named RAW contains collapsed FASTA data. Use the separate raw FASTQ workflow for untrimmed reads. The GEO parser checks sample identities, feature uniqueness and integer counts. It retains ACGT sequences of 17–30 nt, with an input balance and checksum for every library. The 72-pair panel is reconstructed by taking each fixed-start template from S26 over the reference length ±3 nt with a minimum length of 18 nt. The 898-pair panel uses the custom FASTA builder. The input counts are projected onto each panel before auditing. Their source denominators remain in `external_a/<series>/audit.tsv`.

## From frozen projections

A completed upstream replay creates a second, portable starting point. The 120 relative paths and expected hashes are in the `public_projection` section of [geo_expected.json](../study/geo_expected.json). Use the separate study inputs under `../study_data/geo/` with the same directory structure. To repeat the upstream run above from its projections, pass `--from-projections ../geo`.

```sh
python -B study/geo.py --from-projections ../study_data/geo --out ../repeated
```

This mode uses the checked count projections, panel decisions, extraction summaries and sample maps. It does not contact external services or recreate the original count files. Both modes validate the regenerated tables and write `geo_replay.json`. Reuse of third-party files is subject to the corresponding source terms. The software distribution supplies code and expected digests. Study inputs are obtained separately.

## What to check

| Tables | Calculation |
|---|---|
| S1–S7 | Read thresholds, library and donor denominators, paired plasma workflows, candidate decisions, coverage and additional-panel comparisons. |
| S9, S11, S29–S31, S34–S36 | Single omissions, changes within libraries, donor exclusions, ranked trials and sequence-level increments. |
| S49–S55, S66 | Common versus per-library support, study and local ranking, held-out donors, and source eligibility. |
| S60–S65, S71 | Six matched plasma draws, primary thyroid tumor minus normal tissue within each donor, six- versus nine-library ranking, and leave-one-donor-out checks. |
| S77, S78 | Retain all submissions for the main analysis. In a second run exclude GSM5974774, the patient 5 outlier documented in [the original study](https://www.mdpi.com/1422-0067/25/2/890), and recompute common coverage and ranks. Examine omissions outside the top two meeting a 0.10 distance from zero in the per-library GSE118125 screen. |
| S79, S80, S82 | Change the thyroid eligibility set from all nine libraries to the six comparison libraries. Keep the three tumor–normal pairs and the six-library ranking fixed. S80 enumerates all 407 trials in the expanded set. S82 gives both [directional endpoints](ranges.md) for both designs. |

Reference checks on the original panel are 86 opposite observations in 412 eligible library–pair combinations and 99 affected observations across 50 influential omissions. The per-library maximum detects all 99 observations and 30 of those 50 omissions. Excluding patient 5 gives 97/480 opposite observations, 107 affected and 55 influential omissions. On the additional panel the all-other-donor ranking finds 64/65 affected observations. Limiting sources to eligible other donors gives 58/59 with six further observations lacking a source. In the thyroid comparison the six-library requirement increases the number of pairs from 30 to 34 and the number of influential trials from 10 to 11.

The [aggregate range example](ranges.md) computes both endpoints from the thyroid trial table S64.
