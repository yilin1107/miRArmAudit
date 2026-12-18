# Directional group sensitivity

Use `mirarm-ranges` to compare the full set of single-sequence omissions with two shortlists. A two-group `mirarmaudit run` from FASTQ already creates the same tables in `ranges/`. To start from counts, use the rule and group labels in your own files.

~~~sh
mirarmaudit --panel panel.tsv --manifest manifest.tsv --variants exact pool --contrast A B --out audit
mirarm-ranges --audit audit --out directions
~~~

From a checkout, replace the two commands with `python armcheck/mirarmaudit.py` and `python armcheck/ranges.py`. Use new or empty output folders. The examples assume that each pooled arm contains the matching exact reference. A complete two-group audit from version 0.5.0 is also usable. Keep `run.json`, `effects.tsv`, `variants.tsv`, `qc.tsv` and `variant_libraries.tsv` together in the original order. Reprocessing counts with version 0.6.0 preserves floating-point precision when passing contrasts between commands.

## Try a four-library example

From a checkout, run `python -B examples/shortlists.py toy`. The script generates artificial counts and checks the output against directly calculated values. For an installed CLI, run `python -B examples/shortlists.py toy --inputs-only` instead, then use the two commands above with `toy/panel.tsv` and `toy/manifest.tsv` as input paths.

The intact contrast is +0.014950 log₂. Each row removes a single additional 5p sequence, with the intact pool restored before the next trial.

| Rank by reads | Fraction in group A | Fraction in group B | A minus B | Revised contrast | Selected by |
|---|---:|---:|---:|---:|---|
| 1 | 0.40 | 0.50 | −0.10 | +0.277985 | Both |
| 2 | 0.26 | 0.25 | +0.01 | −0.004415 | Abundance Top 2 |
| 3 | 0.16 | 0.00 | +0.16 | −0.236588 | Fraction difference |

The reference contrast is negative. The second and third omissions each resolve the initial sign disagreement. The fraction shortlist recovers both endpoints, yet its nearest result is the intact estimate. Top 2 finds the nearest value and misses the lower endpoint by 0.232173. Each shortlist captures one of the two events.

## What is calculated

For a pair, let *x* be the exact-rule difference in mean log₂(5p/3p) between A and B and *y* the intact pooled difference. For each additional sequence on an arm, the audit removes that assignment across all libraries, checks coverage and recomputes the pooled difference *z*.

- The full low and high are the smallest and largest of *y* and all eligible *z*. Each shortlist also starts with *y*. The exact-rule estimate *x* supplies the fixed reference for comparing signs and does not enter the range.
- A trial changes group status when exactly one of the comparisons (*x*, *y*) and (*x*, *z*) has opposite signs. Values with magnitude below 10⁻¹² count as ties. Opposite status can change even when every library favors 5p throughout.
- **Abundance Top 2** sorts additional sequences within each arm by descending total count, breaking ties in lexical sequence order. It retains the first two available ranks.
- **Fraction difference** divides each sequence count by the intact pooled arm count in the same library. It subtracts the mean fraction in B from the mean fraction in A. Ranking uses exact rational numbers from integer counts. It retains the lowest and highest signed differences per arm. Ties favor the earlier abundance rank. A constant score retains the first two available ranks. A lone candidate is selected once.
- Both lists select before filtering trials that lose coverage. A disqualified trial cannot be replaced by a lower priority candidate. A pair with no eligible omissions retains the intact estimate. Both rankings need counts for every candidate. The command evaluates the full scan for comparison.
- Libraries carry equal weight within groups. In complete pairs with one library per group per donor, the difference of means equals the mean paired difference. These ranges describe sensitivity to counting rules. They provide no confidence limits, sampling probabilities or evidence of a biological switch.

## Outputs

| File | Contents |
|---|---|
| `ranges.tsv` | One row per pair eligible under both rules. Full, abundance and fraction limits, drivers, endpoint errors and closest estimates. |
| `trials.tsv` | One row per eligible omission. Includes the actual sequence and signed result, whether opposite status changed, selection by each ranking, and flags for endpoint and closest-distance membership. The input `variants.tsv` also lists excluded omissions. |
| `summary.json` | Input digests, group order, tolerances, counts of trials and affected pairs, and errors of both shortlists relative to the full scan. |

### Pair table

The complete scan uses unprefixed columns. The two shortlists use `top2_` and `fraction_`.

- `low`, `high` and `closest` are signed log₂ contrasts. `closest_abs` gives the smallest absolute value observed. A range that straddles zero can have a positive closest distance.
- A `driver` is `arm:abundance rank:sequence` or `intact` for the intact estimate. A vertical bar separates multiple omission drivers of the same signed value. An equal distance from zero favors the intact estimate, then lexical arm and sequence order. Use the trial flags to find all ties, including values with opposite signs at the same distance.
- `top2_E` and `fraction_E` are the larger of the two inward gaps to the full range. Each method's `lower_error` equals its low minus the full low. Its `upper_error` equals the full high minus its high. Both endpoints count as recovered if E ≤ 10⁻¹⁰. A `closest_abs_missed` flag indicates a closest distance greater than the full distance by over 10⁻¹⁰.
- `changed_trials` counts events. Several omissions can change the same pair. The `trials` counts for both methods include eligible selected trials only.
- For compatibility, the unprefixed `lower_missed`, `upper_missed` and `peak_missed` flags compare Top 2 with the full scan. The last checks the largest absolute change from the intact estimate. Flags ending in `01_missed` identify a full shift reaching 0.10 log₂ in one direction while the corresponding shortlist shift remains below that distance. The unprefixed flags refer to Top 2.

### Trial table

`fraction_difference` gives the signed fraction score. `fraction` and `top2` indicate selection. `changed_opposite` reports a change in opposite status. `margin` is the minimum of the absolute values of *x*, *y* and *z*. To examine events away from zero, filter `changed_opposite = 1` and `margin >= 0.02`, for example. Count `fraction = 1` and `top2 = 1` within the filtered rows and use all filtered rows as the denominator. A zero denominator means there were no qualifying events. This descriptive cutoff differs from a directional displacement or endpoint error.

The `full_`, `top2_` and `fraction_` flags for `low`, `high` and `closest` identify all retained omissions attaining that method's endpoints or minimum absolute distance. Multiple flags can be true. Inspect `pooled` in the pair table for the intact value.

## Audit the thyroid trial table

From the checkout root, use the separately supplied S64 file or the S64 output of the [GEO workflow](geo.md).

~~~sh
python -B study/geo_ranges.py --table ../study_data/tables/S64_thyroid_events.tsv --out ../thyroid_ranges
~~~

The S64 analysis uses six-library ranks for pairs eligible in all nine libraries. Its endpoints agree to the precision of the input. The GEO workflow generates S82 directly from full-precision counts for both coverage requirements. An aggregate trial table can represent only pairs with trial rows. Aggregate-only inputs do not carry library fractions. Their fraction columns are NA.
