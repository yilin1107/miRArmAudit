# Directional group sensitivity

The optional `mirarm-ranges` command summarizes how far a group difference can move down or up when an extra insert is omitted from one arm across the libraries. The raw FASTQ workflow calls this step for a two-group contrast. The command also accepts completed count-based audits. Use the rule names in your panel. The examples assume that the pooled rule includes each exact reference.

```sh
mirarmaudit --panel panel.tsv --manifest manifest.tsv --variants exact pool --contrast A B --out audit
mirarm-ranges --audit audit --out directions
```

From a source checkout, replace the commands with `python armcheck/mirarmaudit.py` and `python armcheck/ranges.py`. Both output directories must be new or empty.

## What is calculated

For a pair, let *x* be the exact-rule difference in average log₂(5p/3p) between A and B and *y* the intact pooled difference. For each additional sequence in each arm, the audit removes that assignment from all libraries, checks coverage, and recomputes the pooled difference *z*. Each trial starts with the intact definition.

* The low and high endpoints are the smallest and largest of *y* and all eligible *z*. The signed changes are relative to *y*. The exact-rule value *x* only supplies a fixed comparison for determining opposite signs.
* A trial changes group status when only one of the comparisons (*x*, *y*) and (*x*, *z*) has opposite signs. The same tie convention as in the counter applies. An effect with magnitude below 10⁻¹² is a tie. No requirement is imposed on changes within individual libraries. A change in the group result can occur even when every library favors 5p throughout.
* The comparator ranks extra sequences separately on each arm by total abundance across libraries, breaking ties by the sequence string. The top two are selected before filtering trials that lose coverage. Excluded trials count toward their original rank and cannot resolve a discordance.
* The range describes the enumerated perturbations. It provides no confidence limits, sampling probabilities or evidence for a biological switch. The two-group calculation weights libraries equally within group. In an exactly balanced design with one library per condition per donor, this yields the same point estimate as averaging the paired differences. Use an explicit design for patient exclusions, additional replicates or incomplete pairs.

## Outputs

| File | Contents |
|---|---|
| `ranges.tsv` | One row per pair eligible under both rules. The intact pooled estimate is retained even if no eligible omission exists. Each `driver` is `arm:rank:sequence` or `intact` if the baseline shares the endpoint. Multiple nonbaseline drivers are separated by a vertical bar. |
| `trials.tsv` | Every eligible trial with a signed change, group-status indicator and endpoint membership flags. This table also records ties with the intact estimate. The audit file `variants.tsv` contains all excluded trials. |
| `summary.json` | Input digests, group order and counts of trials, affected pairs and missed endpoints. |

The `lower_missed` and `upper_missed` flags compare the top-two and complete endpoint estimates with a numerical tolerance of 10⁻¹⁰. The `peak_missed` flag separately compares the maximum absolute change. A fast screen can reproduce the largest change on one side while missing a smaller movement on the other. Flags ending in `01_missed` record a full shift reaching 0.10 log₂ in one direction while the corresponding top-two shift stays below that distance. The 0.10 value is an exploratory reporting convention. It differs from filtering sign transitions by the distances of *x*, *y* and *z* from zero.

## Audit the thyroid trial table

From the checkout root, use the separately supplied S64 file or the S64 output of the [GEO workflow](geo.md).

~~~sh
python -B study/geo_ranges.py --table ../study_data/tables/S64_thyroid_events.tsv --out ../thyroid_ranges
~~~

The S64 analysis uses six-library ranks for pairs eligible in all nine libraries. Its endpoints agree to the precision of the input. The GEO workflow generates S82 directly from full-precision counts for both coverage requirements. An aggregate trial table can represent only pairs with trial rows.
