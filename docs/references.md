# Comparing human arm definitions

`mirarm-references` constructs a two-rule panel from the paired products in miRBase and the MirGeneDB records distributed by RNAcentral. The inputs are public reference files. You can supply your own list of pair names. The program does no read processing or expression-based selection.

## Run the builder

From the source root with Python 3.11 or later, run the following commands. After installation, the command `mirarm-references` replaces `python armcheck/mra_references.py`.

```sh
python armcheck/mra_references.py --all-human --out references
python armcheck/mra_references.py --all-human --policy strict --out references-strict
```

For a subset, create a UTF-8 file with one human miRBase pair name per line. Omit the header and the terminal `-5p` or `-3p`. Preserve case and use the human `hsa-` prefix. Blank lines are ignored. Duplicate names, including duplicates differing only in case, are rejected. Use `--names -` to read the list from standard input.

```sh
python armcheck/mra_references.py --names pairs.txt --out subset
python armcheck/mirarmaudit.py --panel subset/panel.tsv --manifest manifest.tsv --out audit
```

Choose a new or empty output directory each time. See the [manifest and count formats](../README.md#use-your-own-inputs) for the second command. Use the two rules for an exact-reference comparison. They have no nesting requirement and can differ at either end. The single-isomiR omission screen needs a separate nested panel.

## How a name becomes a paired assignment

1. Select human mature products with exactly matching name stems and explicit arm suffixes in miRBase. The all-human option includes every such pair. In a named subset, a missing arm appears as `missing_mature_arm`. Unpaired definitions contribute no panel rows.
2. Search miRBase precursor names case-insensitively for the pair name, optionally followed by a hyphen and digits. Require the mature products to occur in 5p then 3p order without overlap on a single precursor. Multiple compatible precursors can contribute candidates.
3. Use RNAcentral taxonomy 9606 for both the mapping table and the FASTA records. Retain MirGeneDB microRNA entries, strip a terminal star from the arm identifier and link each arm to its RNAcentral sequence. Convert U to T. A complete candidate needs both arm strings in order without overlap on the same compatible precursor. This tests sequence compatibility and cannot establish a unique locus of origin.
4. Apply the version policy below. An assignment requires one distinct pair of arm strings. If several identifiers have identical strings on both arms, preserve all identifiers and count each sequence once per pair and arm.

| Policy | Handling of versioned records |
| --- | --- |
| `primary` (default) | Retain unversioned identifiers and those ending in `-v1`. Reject unresolved sequence conflicts among those retained. This post hoc convention reproduces a specific reference choice. It gives no evidence for biological preference. |
| `strict` | Consider all version numbers. Require agreement across all candidate arm strings. A pair with conflicting versions loses its MirGeneDB assignment. A single candidate can qualify regardless of its version. |

A missing compatible precursor, no candidate, no retained primary version or conflicting sequences leaves the MirGeneDB rule undefined for that pair. Keep the available miRBase definition. Missing assignments are distinct from observed zero counts. Check the number of assigned pairs before comparing the two policies.

## Inspect the result

| Output | Contents |
| --- | --- |
| `panel.tsv` | Exact `miRBase` and `MirGeneDB` assignments for the main counter. If no MirGeneDB assignment survives, only miRBase is available. |
| `crosswalk.tsv` | One row per requested arm, with mature accession, arm strings, assigned identifiers and status. Multiple identifiers use a vertical bar. |
| `decisions.tsv` | Per-pair status, compatible precursor names and counts of candidate identifiers, distinct two-arm sequence combinations, retained and assigned identifiers. |
| `candidates.tsv` | All compatible identifiers, both RNAcentral sequence identifiers and flags for retention by policy and final assignment. |
| `build.json` | Tool version, policy, coverage, reference URLs, input and output SHA-256 digests. The name digest uses sorted names, each followed by a single LF. |

With the pinned files, `--all-human` selects 1,020 paired names. The primary policy assigns 400 MirGeneDB pairs and the strict policy assigns 355. Under either policy, 618 names lack a compatible RNAcentral candidate and one lacks a compatible miRBase precursor. The remaining unresolved names reflect conflicting sequences. These counts depend on the precursor naming and placement criteria.

## Inputs and offline use

Every missing file is downloaded in full from the corresponding provider. No pair names are sent in requests. A changed checksum stops the run. For strictly offline use, save the four files separately and pass all paths with `--offline`. Keep the FASTA from RNAcentral compressed and preserve the original bytes of every file.

```sh
mirarm-references --offline --all-human --mature mature.fa --hairpin hairpin.fa --rc-fasta mirgenedb.fasta.gz --rc-table mirgenedb.tsv --out local-references
```

| Input | Source |
| --- | --- |
| `--mature` | [miRBase 23.1 mature FASTA](https://mirbase.org/download/mature.fa) |
| `--hairpin` | [miRBase 23.1 precursor FASTA](https://mirbase.org/download/hairpin.fa) |
| `--rc-fasta` | [RNAcentral 28.0 MirGeneDB FASTA](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/sequences/by-database/mirgenedb.fasta.gz) |
| `--rc-table` | [RNAcentral 28.0 MirGeneDB identifier mapping](https://ftp.ebi.ac.uk/pub/databases/RNAcentral/releases/28.0/id_mapping/database_mappings/mirgenedb.tsv) |

The [builder source](../armcheck/mra_references.py) contains the pinned digests. The miRBase download links can change with later releases. Keep verified local copies if you need long-term reproducibility.

Cite [miRBase](https://doi.org/10.1093/nar/gkag1249), [MirGeneDB](https://doi.org/10.1093/nar/gkae1094) and [RNAcentral](https://doi.org/10.1093/nar/gkaf1329) when using their records. Consult the [miRBase public-domain notice](https://mirbase.org/download/CURRENT/LICENSE/) and [RNAcentral CC0 terms](https://docs.rnacentral.org/license.html). Generated files can disclose your own selected targets. The software license does not determine whether those lists may be shared.
