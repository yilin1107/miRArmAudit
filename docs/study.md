# Reproducing the Technical Note

The Python package contains the general analysis tools. Research reproduction uses the source tree and the separately supplied study materials. The MIT software package includes no participant records, historical reference panel or third-party annotation archive.

## Run the offline replay

Use a Python 3.12 environment with the packages pinned in the source checkout. The following commands assume that the separate study inputs are in `../study_data/` beside the checkout. Run all commands from the checkout root with Python assertions enabled.

- `../study_data/geo/` holds the 120 projections and supporting files indexed by `public_projection` in [geo_expected.json](../study/geo_expected.json).
- `../study_data/stand_inputs/` holds the measured checkpoints and their `checksums.json` manifest.
- `../study_data/tables/` holds the 35 files indexed by `tables` in the same JSON file, plus S8, S12–18, S26–28, S33, S47–48 and S83–86. Preserve the supplementary filenames and original bytes.

The checkout supplies all scripts, including [the Figure 1 example](../study/figure1_example.py). Use a new output directory for each run. For a self-contained check requiring only the software and Python, try [the constructed FASTQ example](raw.md) instead.

~~~sh
python -m pip install -r study/requirements.txt
python -B study/reproduce.py --data ../study_data --out ../replay
~~~

After installation the replay runs offline. It constructs six libraries for Figure 1, verifies the projections and recalculates the three GEO studies. It checks mapped and direct estimates, retained alignment assignments, comparator summaries, count conservation and recorded resource measurements. Inspect `../replay/verification.json`, `../replay/geo/geo_replay.json` and `../replay/stand/verification.json`. The replay stops on a missing input, an unexpected digest or a failed numerical check. Environment and font differences can affect plot file hashes.

To reproduce Figure 1 calculations alone, supply S26 under `../study_data/tables/` and run `python -B study/figure1_example.py --data ../study_data --out ../example`. This command needs only the Python standard library.

## Start further upstream

~~~sh
python -B study/reproduce.py --data ../study_data --out ../upstream --upstream --cache ../geo_cache --reference
~~~

The GEO mode obtains two files per series and two pinned miRBase references, applies the study definitions supplied in S26 and checks the 35 regenerated tables. The reference flag also checks the synthetic reference files used in the alignment study. This mode replaces the frozen GEO projections. It still requires the supplementary tables and the checkpoints in `../study_data/stand_inputs/`. See [GEO data](geo.md) and [standards, alignment, comparators and timing](stand-study.md) for individual stages and separate workflows for the resource-intensive comparisons.

Run these checks separately as needed. The raw test fetches large ENA FASTQ files. Consult the individual guides for cache and offline options.

~~~sh
python -B examples/replay.py --out calibration
python -B examples/raw_public.py --orientation ../study_data/stand_inputs/orientation --cache ../ena --work ../raw_test --fetch
~~~

The first command reconstructs the mapped-count calibration (225 input files) and rebuilds references with both version policies. To check the study panel, use `python -B study/names.py ../study_data/tables/S26_arm_crosswalk.tsv names.txt`, then run the same command with `--names names.txt --out selected` in place of `--out calibration`. The 72 names recover 67 and 57 paired assignments and exclude 71 otherwise eligible pairs from 969. The original endpoint definitions are separate.

The second command tests eight technical libraries at the same 32 raw intervals used for the strand control. It checks adapter choice, count equality and target totals. The default short replay only verifies saved read totals. Re-running all 48 libraries, external aligners and machine-dependent timings requires the additional procedures in the standards guide.

## Interpreting a successful run

| Material | Expected check |
|---|---|
| Constructed example | A1–A3 affected. Archive, MirGeneDB and pool contrasts of −2, +2 and 0. |
| Mapped standards | 984 eligible estimates, 25 settings and nine balanced errors checked. |
| Fixed strand inputs | 152 eligible estimates, 139 nonzero expected contrasts, four versus one sign errors. |
| Original human panel | 86/412 initial disagreements, 99 affected observations, 50 influential omissions. After one exclusion, 97/480, 107 and 55. |
| Additional human panel | 468 locally eligible, 65 affected, 64 recovered by other donors. Eligible donors give 58/59 with six missing sources. |
| Thyroid | 30 to 34 eligible pairs and 10 to 11 influential omissions when coverage uses only the six tissues compared. |
| Raw window check | 4,178,952 records, 4,000,000 retained and 2,672 matching target counts. |

The replay redraws Figures 1–6 in PNG, PDF and SVG under `../replay/figures/`. Historical measurements from 0.3.0 and the 0.4.0 screen timings retain their version labels. See [source terms](sources.md) before sharing any derived data.
