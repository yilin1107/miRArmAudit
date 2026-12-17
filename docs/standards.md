# Synthetic standards across laboratories

Reproduce the **25 coverage counts and nine median absolute errors in Figure 2A–B** from the published mapped counts for the two ratiometric mixtures in [GSE94585](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94585). The check uses the miRArmAudit contrast engine. It requires Python 3.11 or later and uses only the standard library.

## Run the benchmark

From the root of the source checkout, run

```sh
python -B armcheck/mra_standards.py --out standards
```

After installing the package, use `mirarm-standards --out standards` instead. Choose a **new directory** for each run. Open `standards/standards.svg` in a browser to view the two panels.

The default run retrieves 225 upstream files over HTTPS from GitHub, with jsDelivr as a fallback. Access to these two domains may be required. The download includes the cleaned experiment metadata, the formulation table and 223 count files for the synthetic mixtures. The tool verifies the metadata before using any of its file paths. It then checks a SHA-256 digest of the complete input set. It processes the files in memory and uses temporary tables during each contrast. No read files, study-specific reference panel or participant-level inputs are required.

### Use a local copy without network access

Obtain the [pinned upstream revision](https://github.com/rspengle/CrossU01_exRNA_Manuscript2017/tree/e055602f59d3ff76ee051d59d7ebfd9b90028686). Pass the directory **containing** its `data` folder. Preserve the original bytes, including line endings. A Git checkout that converts LF to CRLF will fail validation. The source ZIP for the same revision avoids automatic line-ending conversion.

```sh
mirarm-standards --upstream /path/to/upstream-checkout --out local-standards
```

If verification fails, check the upstream revision and line endings before repeating the run. A checksum error stops the benchmark before it writes the result directory.

## Inspect the outputs

| File | What to check |
| --- | --- |
| `coverage.tsv` | One row per observed laboratory and protocol. Values give eligible pairs out of 43. The other 56 combinations were unobserved. |
| `errors.tsv` | Median absolute error in log₂ units for 20 pairs shared across the nine selected settings. Values retain seven decimal places. |
| `standards.svg` | Panel A shows counts with outlines for the settings in B. Panel B rounds each median to three decimal places for display. |
| `summary.json` | The version, upstream revision, checksums, denominators and a run-link caveat. A successful run records `PASS`. |

The program compares a checksum of all 25 counts and all nine seven-decimal errors against the reference result. The checksum also covers the laboratory and protocol names and the shared denominator. For example, Lab2 using 4N_B has 43 eligible pairs. Its median error on the shared 20 is 0.0839121 log₂ units.

## How to interpret the benchmark

1. **Combine lanes.** Sum assignments within the same laboratory, detailed protocol, mixture and replicate. The 223 files represent 199 technical libraries across nine laboratories and nine protocols. There are 100 SynthA and 99 SynthB libraries. Use the corrected mixture labels in the upstream metadata, including the Lab1 NEBNext correction.
2. **Identify the paired standards.** The 334 formulated oligonucleotides include 43 names with both a 5p and a 3p entry. Use the upstream sequence identifier to read the mapped counts. An absent identifier contributes zero assignments to that target.
3. **Assess coverage.** Require at least ten counts on each arm in every library of the setting. Eighteen pairs pass in all 25 settings. Twenty pairs pass across the nine combinations of Lab2, Lab4 and Lab5 with 4N_B, NEBNext and TruSeq.
4. **Calculate the error.** For each pair, subtract the mean log₂(5p/3p) in SynthB from the mean in SynthA. The expected difference is log₂ of the nominal A/B concentration ratio on 5p divided by that on 3p, with the division inside the logarithm. Take the absolute difference between the observed and expected contrasts. Report the median across the same 20 pairs within each of the nine settings.

The Lab7 4N_NEXTflex SynthA replicate 4 entry carries an adapter warning. Its match to a sequencing accession remains provisional. This analysis retains the published count file and does not depend on the accession assignment. Lab7 contributes to panel A only.

The results evaluate estimates conditional on the original mapping pipeline. Reproducing raw-read processing, strand-specific alignment or the full-depth comparisons in Figure 2C–D requires additional inputs and workflows.

## Provenance

Cite [Giraldez et al., Nature Biotechnology (2018)](https://doi.org/10.1038/nbt.4183) and the [upstream data revision](https://github.com/rspengle/CrossU01_exRNA_Manuscript2017/tree/e055602f59d3ff76ee051d59d7ebfd9b90028686/data). The original source files remain with their providers. Consult their terms for any redistribution.
