# From single-end small RNA FASTQ to an arm audit

The installed command is `mirarmaudit run`. From a source checkout use `python -B armcheck/mirarmaudit.py run` in its place. Python 3.11 or later suffices. Check the library chemistry first, particularly for randomized flanks. The two built-in adapter prefixes do not establish whether flanks are present.

## Run the offline example

From the software source directory run

~~~sh
python -B examples/raw_demo.py raw_demo
~~~

The demo constructs four fictional libraries including plain and gzip FASTQ, two automatic motifs, a fixed four-base flank on each side of one insert set and a library with an explicit custom motif. It builds a nested panel, executes the same command as below, and checks the resulting counts and contrasts. Open `raw_demo/analysis/report.html`. The example filters at Phred 20. It retains 556 of 572 reads, with four each excluded for missing adapter, length, ambiguous bases and quality. Two eligible pair–library observations change their opposite-arm status. The local Top 1 screen records two events and the full screen records four.

In the pair called `contrast`, every library favors 5p. The two alpha libraries have 80/20 exact counts and 80/40 pooled counts. Both beta libraries retain 60/20. The difference in mean log₂ ratios changes from +0.415 to −0.585. Removing one extra 3p insert restores +0.415. This group change illustrates why per-library reversal counts alone cannot describe a group comparison.

## Analyze your libraries

Create a UTF-8 tab-separated sheet, one row per library. Under `--input`, store a single read file for each library. Example `samples.tsv` content follows.

~~~tsv
sample	group	path
T1	tumor	T1.fastq.gz
N1	normal	N1.fastq.gz
T2	tumor	T2.fastq.gz
N2	normal	N2.fastq.gz
~~~

~~~sh
mirarmaudit run --input fastq --samples samples.tsv --species human --adapter auto --contrast tumor normal --out results
~~~

Only the FASTQ files listed by the sheet are processed. Omit `path` when each sample ID exactly matches one filename stem with extension `.fq`, `.fastq`, `.fq.gz` or `.fastq.gz`. Use short pseudonymous IDs with letters, numbers, underscores, dashes or dots. Begin with a letter, number or underscore. Avoid reserved filenames on your operating system. Choose an empty or new output directory. Keep the sheet and results in an approved environment. Results include IDs, input hashes and observed insert sequences.

For two groups the default comparison subtracts the second group encountered in the sheet from the first. Set `--contrast GROUP_A GROUP_B` to specify the order. With one or more than two groups the workflow reports library-level audits only. Add a `donor` column and pass `--paired` to require one library per donor per group in two groups. Under this balanced design the difference of means equals the mean of donor differences. The leave-one-out columns of `audit/effects.tsv` omit individual libraries, including in a balanced design. They do not represent donor deletion. If a donor column is present, use verified identifiers for all rows. Empty values and placeholder codes (NA, N/A, null, none, NaN, missing or unknown) are invalid. Omit the entire column for libraries with unknown donors. Donor-excluded library rankings require at least two different donors.

## Specify the library design

Each file must contain unwrapped four-line single-end FASTQ in sequenced orientation with DNA bases A/C/G/T/N and Phred+33 quality scores. The workflow never reverse-complements reads. Process multiplexing and paired reads upstream. To use already trimmed reads or counts, use the [main counter](../README.md) directly.

| Option | Action |
|---|---|
| `--adapter auto` | Count reads containing each exact 12-base motif TGGAATTCTCGG and AGATCGGAAGAG among the first 10,000 reads of **each** library, or all reads if fewer. Require the winner in at least 10 reads and 20% of the probe, at least five times the runner-up count, with the runner-up in fewer than 10% of reads. Mixed or weak evidence stops the run. These are heuristic safeguards. |
| `--adapter SEQUENCE` | Match the supplied 8–64 base DNA motif exactly, from its first occurrence. Use a known prefix if the sequenced tail is shorter than the full adapter. No approximate or partial matching is applied. Inspect yields to detect unexpected sequencing designs. |
| `--trim5 N --trim3 M` | After locating the adapter, discard N leading bases and M bases immediately before the adapter. Both default to zero. For a known 4N_B design use `--trim5 4 --trim3 4`. No UMI extraction or deduplication occurs. |
| `--min-length 17 --max-length 30` | Keep insert lengths in the inclusive window. Adjust to cover the intended panel when necessary. |
| `--min-phred 0` | Optional minimum over all retained insert bases. Zero disables quality filtering. Quality trimming could change the inferred ends, so a failing read is discarded as a unit. |
| `--minimum 10` | Require this many reads on each arm under both rules. |
| `--shared allow` | Count each matching assignment. With `drop`, shared strings are removed within each rule. Check `full/eligibility.tsv` for missing or non-nested sets after this filter. |

For mixed protocols include optional columns `adapter`, `trim5` and `trim3` in the sheet. Entries override command defaults library by library. Blank entries inherit the corresponding flag. Adapter verification cannot identify an unknown library design, detect padding, recover truncated adapters or establish read orientation. Avoid automatic mode for protocols outside the two tested prefixes.

Counts collapse identical full inserts after four mutually exclusive filters in order of missing adapter, length outside the chosen interval, any N in the insert and minimum quality. Each retained read contributes one count. Memory for this stage scales with the number of distinct retained sequences in a library. An empty input, malformed FASTQ or no retained reads halts the command. Only a completed workflow writes the top-level `run.json`. Use a new directory after an interrupted run.

## Reference selection

The default human workflow downloads only the two complete [miRBase 23.1 reference files](sources.md) and verifies both SHA-256 values. It sends no library files, sample names or target list. Automatic panel building uses explicit hsa- 5p/3p products of at least 18 nt mapping uniquely in order on exactly one eligible precursor. The pool retains the same 5′ start, varying the templated 3′ end by up to three bases in either direction with a minimum length of 18 nt and no extension beyond the precursor. The pinned build accepts 969 pairs. The study's historical target list and the separate RNAcentral crosswalk are distinct analyses.

For offline execution add either of the following.

- `--refs refs` reads the pinned `refs/mature.fa` and `refs/hairpin.fa`. Use this if upstream download links change.
- `--panel nested.tsv` supplies tab-separated `rule`, `pair`, `arm` and `sequence` columns. Each arm must have a single exact assignment contained in its pool. The default detects one of `miRBase`, `archive` or `exact` with `pool`. Specify `--rules FIRST SECOND` for custom or ambiguous rule labels. Only the selected two rules are used. An exact miRBase versus MirGeneDB comparison alone cannot define a nested omission analysis.

## Read the output

- `report.html`, `run.json`, `qc.tsv` link results to settings, library counts and digests. The probe records both motif frequencies even when the adapter is specified explicitly.
- `counts/`, `panel.tsv` and `manifest.tsv` can be reused without rereading FASTQ. A generated `reference/` includes inclusion decisions and provenance.
- `audit/` contains both rule-specific arm counts, ratios and a complete single-sequence omission scan restricted to common coverage.
- `fast/` tests the most abundant additional tag on each arm locally. `full/` enumerates all eligible omissions at the individual library level. Both include partially covered pairs. The workflow checks agreement on the numbers of eligible and affected observations. A tied result can resolve an initially opposite call.
- With two groups, `ranges/ranges.tsv` includes the original pooled group estimate, both extremes over valid one-at-a-time omissions and the sequences attaining them. `ranges/trials.tsv` identifies changes in group status. See [group sensitivity](ranges.md) for the fraction and abundance shortlists, endpoint errors and signed values closest to zero. Ranges measure the impact of counting definitions without providing confidence intervals.

## Recheck public read processing

From the software source directory, point `--orientation` at the study bundle containing `runs.tsv`, `windows.tsv` and `direct_counts.tsv`. The default command below fetches missing ENA FASTQ files into the named cache. To use an existing cache remove `--fetch`. For a fully offline replay also supply `--refs DIR`.

~~~sh
python -B examples/raw_public.py --orientation ../stand_inputs/orientation --cache ena --work raw_control --fetch
~~~

The script verifies the archive MD5 for each of eight [GSE94585](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94585) libraries, extracts four untrimmed windows per library in recorded order and checks accepted counts against 334 formulated sequences including zeros. The test shares the original control intervals. It checks implementation agreement in these technical standards and cannot assess new protocol specificity. Allow several GB for archives and working files. Supply `--jobs 1` for serial extraction. A two-stage replay can run `--extract-only` followed by `--reuse` with the same paths.

Expected output in `raw_control/validated.tsv` and `validation.json` includes 4,178,952 input reads, 4,000,000 retained, agreement for all 2,672 sequence–library counts (551 zeros) and 3,409,165 retained reads matching the formulated targets. Both prefixes agree with the four TruSeq and four NEBNext assignments. The subsequent automatically constructed human nested panel uses a different reference and denominator. The public check treats these technical libraries as one group.
