# ENCODE validation of miRArmAudit 0.5.0

We used one complete, nominally 43-cycle single-end microRNA-seq file from each of two human cell lines. Both files were generated on the Illumina NextSeq 500 and released by ENCODE on 2020-06-11. We omitted the separate 74-cycle files from each experiment to keep read lengths comparable. Each file represents one library with no biological replication. The contrast tests software behavior. It does not estimate a population effect.

| Cell line | Experiment | Library | FASTQ | Reads | Retained | Distinct inserts |
|---|---|---|---|---:|---:|---:|
| K562 | [ENCSR638BGL](https://www.encodeproject.org/experiments/ENCSR638BGL/) | ENCLB423FXU | [ENCFF691LGG](https://www.encodeproject.org/files/ENCFF691LGG/) | 8,489,290 | 5,391,970 | 639,499 |
| HepG2 | [ENCSR201MAS](https://www.encodeproject.org/experiments/ENCSR201MAS/) | ENCLB418RFI | [ENCFF705UFG](https://www.encodeproject.org/files/ENCFF705UFG/) | 8,234,595 | 5,863,316 | 531,652 |

## Trimming

The [library protocol](https://www.encodeproject.org/documents/49f43842-5ab4-4aa1-a6f4-2b1234955d93/) and [K562 set 1](https://www.encodeproject.org/documents/5a4b1af0-9a13-482c-a0ab-c3aa60679f1b/) and [HepG2 set 4](https://www.encodeproject.org/documents/3c61acf1-982d-48b2-bb64-5972fb082a9d/) instructions describe the adapter design. The source [set 1](https://github.com/sorenar/miRNA-seq-adapters/blob/master/cutadapt_set1.sh) and [set 4](https://github.com/sorenar/miRNA-seq-adapters/blob/master/cutadapt_set4.sh) scripts document the 5′ adapters.

We used `--trim5 6 --adapter ACGGGCTA` with the first eight bases of the 3′ adapter. Each read was trimmed by position at the 5′ end, without verifying its barcode. The 3′ motif required an exact match. The supplied FASTQ records span 35–43 nt, so recoverable inserts are at most 29 nt despite the default 17–30 nt filter. These settings differ from the ENCODE Cutadapt workflow. Neither built-in automatic adapter candidate was found among the first 10,000 reads in either file. A separate automatic run stopped with the expected insufficient-evidence message at the first library.

## Reproduction

From the repository root use an installed mirarmaudit 0.5.0 executable, a new working directory and the human miRBase 23.1 input cache. The script uses the Python standard library. Only the two named public files are downloaded by the script. The CLI can also retrieve its reference inputs if `--refs` is omitted.

```sh
python -B examples/verify_encode.py --work encode_check --fetch --refs /path/to/cache
```

To reuse existing inputs, place both files as `<file accession>.fastq.gz` under `encode_check/raw/` and omit `--fetch`. To repeat verification of an existing run, use `python -B examples/verify_encode.py --work encode_check --verify-only`. The script checks ENCODE MD5 and pinned SHA-256 digests on compressed files and SHA-256 on the reconstructed 969-pair panel. It independently recounts every retained insert, checks QC totals, and recalculates each omission and both endpoints from the count tables. The output is `verification.json`.

## Observations

- Of 1,938 pair–library combinations, 147 met the 10-count threshold. Exact and pooled arm preferences were opposite in 19.
- Full omission scanning found 15 status changes in 1,755 trials. Testing the most abundant noncanonical insert per arm and library found 12 in 294 trials. Both procedures identified the same 12 affected pair–library combinations in these two files.
- The K562 minus HepG2 log₂ arm-ratio contrast was evaluable for 51 pairs. Of 609 omission trials, eight changed the opposite-direction classification across seven pairs. Restricting to the two most abundant extra inserts per arm captured all eight changes but missed at least one range endpoint for 11 pairs.
- For hsa-miR-330, the full scan found a maximum decrease of 0.1075 log₂ units from the pooled estimate. The two most abundant extra inserts per arm captured a maximum decrease of 0.0353. The full scan detected a downward shift of at least 0.10 for this pair while the restricted scan did not. The opposite-direction classification remained unchanged.
