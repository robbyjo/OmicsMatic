# Match measured features between runs

Use `maxlfq match` when you have **measured LC–MS peaks** and direct tandem identifications in other runs. The Java command aligns retention times, transfers unambiguous identities and emits a table for [MaxLFQ quantification](maxlfq.md). No MaxQuant installation is needed to match prepared features.

**Review transfers before quantification.** Matching has no false discovery rate control here. A direct identification, a transferred identity and a protein interaction score carry different evidence. Keep their provenance separate. A transfer never counts as a new tandem identification.

[P032](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) reports MaxQuant 2.4.7 with matching enabled. It used MSstats through artMS for label-free comparisons and SAINTexpress for spectral counts. The authors' original intensity tables and detailed settings are [unavailable in the public deposit reviewed here](msstats/P032.md). This implementation covers the matching step. Licensed search, raw peak detection, precursor mass calibration and the original study fit remain outside that scope. The example MaxLFQ handoff is a separate workflow.

## Run with your own measured features

Use UTF-8 TSV, optionally gzip compressed, with the exact header and order below. Each row represents a peak. Supply two empty trailing fields for an unlabelled row. A source and target in this example are already on the same time axis.

```sh
printf 'id\trun\tsample\tset\tfraction\tcharge\tmass\ttime\tintensity\tprotein\tfeature\n1\tA\tS1\tG\t1\t2\t900\t8\t300\tP\tF1\n2\tB\tS2\tG\t1\t2\t900.001\t8.2\t270\t\t\n' > example.tsv
java -jar omicsmatic.jar maxlfq match --alignment none --input example.tsv --out example
```

The second peak receives F1 from peak 1, retains intensity 270 and has `msms=0` in the measurement output. Use a fresh output directory on each run.

| Column | Meaning |
| --- | --- |
| `id` | Unique peak key across the input. |
| `run`, `sample` | One sample per raw run. Distinguish replicate samples. Downstream MaxLFQ sums fractions of one sample. |
| `set`, `fraction` | One matching set and positive fraction number per run. Give all unfractionated runs in a comparable set fraction 1. |
| `charge`, `mass` | Positive integer charge and positive measured neutral mass in Da. Never substitute theoretical mass. |
| `time`, `intensity` | Nonnegative retention time in minutes and positive linear intensity for the peak. |
| `protein`, `feature` | A single protein group and an opaque modified peptide key. Supply both only for direct identifications. Keep keys consistent across samples. Charge is included in the identity. |

Use the default automatic alignment for unaligned runs. The `none` option trusts your input time axis. Set boundaries prevent transfers. They do not split a later MaxLFQ analysis. Quantify incompatible experiments separately.

```sh
java -Xmx2g -jar omicsmatic.jar maxlfq match --input features.tsv --ppm 5 --alignment-window 20 --match-window 0.5 --min-anchors 10 --out matched
java -Xmx2g -jar omicsmatic.jar maxlfq quantify --input matched/measurements.tsv --out quantified
```

## Prepare existing MaxQuant tables

For unquoted, uncompressed exports with the columns described below, the optional [Python 3 importer](../../tools/literature/mqprofile/prepare.py) requires only the standard library. Give an explicit `design.tsv` with header `run`, `sample`, `set`, `fraction` separated by tabs. Map each Raw file once. Where present, Experiment must match sample. Use the same export for all files and preserve the original number formatting.

```sh
python -B tools/literature/mqprofile/prepare.py --peaks allPeptides.txt --evidence evidence.txt --design design.tsv --out prepared
java -Xmx2g -jar omicsmatic.jar maxlfq match --input prepared/features.tsv --out matched
```

The importer reads Raw file, Charge, m/z, Retention time, Intensity and MS/MS IDs from allPeptides. It calculates measured neutral mass as (m/z − 1.0072764666) × charge. Use the raw retention time. The [MaxQuant column definitions](https://cox-labs.github.io/coxdocs/output_tables.html) distinguish measured m/z from predicted Mass.

Only MULTI-MSMS evidence with a positive MS/MS Count, positive intensity, empty Reverse and Potential contaminant flags and a single numeric Protein group IDs value can donate. The modified peptide key comes from Mod. peptide ID. A peak must match on raw file, charge, intensity text and at least one MS/MS ID. Unresolved and repeated assignments are withheld. Inspect the excluded counts and file hashes in `summary.json`. The importer targets this export layout. Review version-specific columns, direct evidence types and filtering upstream. It cannot restore omitted peaks.

## Interpret the output

Read `WARNINGS.md` first. For exit 3, restore the missing file or skip the analysis if it is unavailable. For exit 2, correct the reported data, design, settings or output path and retry with a new directory. A successful command with `NO_RESULT` transferred no labels. Review input identities, compatible sets, units and shared landmarks before downstream use.

- `matches.tsv` retains one row per input peak. A TRANSFER row identifies its donor, counts candidates and reports signed target-minus-donor mass error (ppm) and aligned time error (minutes). DIRECT rows keep the input labels. NO_MATCH rows lack an eligible donor. AMBIGUOUS indicates conflicting labels. PRESENT means the identity already has direct evidence in the target run. COMPETING indicates more than one candidate target for that identity. All four unresolved outcomes stay unlabelled.
- `runs.tsv` gives the design, time-axis component and decisions by run. Runs in separate components cannot donate to one another.
- `merges.tsv` records the run pair, tree sizes, similarity and landmark count at each step. `knots.tsv` gives the fitted correction on the moving subtree's current axis. A constant end shift applies outside the landmark range. The common axis can extend below zero.
- `measurements.tsv` retains labelled peaks only. Its feature key appends `/z` and charge. Within a run, repeated direct measurements for the same group and charged feature are summed. Check for duplicated input peaks. A transferred row retains its own measured intensity. A run without eligible measurements is absent from this table.

## Alignment and transfer rules

The implementation follows the hierarchical alignment and two-dimensional Gaussian density ridge described by [Cox et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4159666/). The specific landmark selection, linkage, bandwidth, interpolation and conflict rules below are independent choices. The defaults are local settings. The study did not publish those values.

1. Pair peaks of equal charge in compatible runs within the same or adjacent fractions. Use absolute mass error divided by the smaller mass times one million, with an inclusive 5 ppm cutoff. Seek reciprocal nearest neighbours within 20 minutes of raw time, preferring smaller mass error and then time error. Drop exact ties.
2. Require at least ten landmarks by default. Link runs in descending order of twice the number of landmarks divided by the two peak counts combined. Prefer more landmarks and then lexical run order on ties. Apply each correction to the smaller subtree. Keep the subtree with the earliest run name fixed on equal size.
3. Estimate the mode of the time difference conditional on moving time at up to 65 quantile knots. The horizontal Gaussian bandwidth is the larger of 1/40 of the time span and half the distance to the seventh nearest landmark, or the last available one. The shift bandwidth is the larger of 1/32 of the alignment window and 1/192 of the shift span. Truncate at four bandwidths. Refine the grid maximum by weighted means. Apply isotonic regression with a minimum slope of 0.01 and linearly interpolate. Neither identities nor intensities enter the calibration.
4. Require a direct donor from a different run in the same component and set, equal charge, fraction distance at most one, the same inclusive ppm cutoff and an absolute aligned time difference **strictly below** 0.5 minutes by default. When several donors agree on one identity, record the nearest in Euclidean distance scaled by the two cutoffs, breaking ties by donor ID. Never chain transfers.

Automatic alignment supports up to 1,024 runs, 500,000 features per run and two million features total. Both candidate searches have separate limits of 50 million comparisons. Check units and independent set boundaries if a limit is reached.

## Check the public benchmark

The [PXD002370 archive](https://ftp.pride.ebi.ac.uk/pride/data/archive/2015/11/PXD002370/Ratio2_txt.zip) contains six Ratio2 runs exported by MaxQuant 1.5.1.2. The historical settings give a 0.7-minute match window. This independent check uses the Java defaults including 0.5 minutes. Leave all 427,634 measured peaks in place. Mask every label in one run at a time, keeping donors in the other five. The evaluation starts from vendor-calibrated measurements. No theoretical mass, calibrated retention time, sequence or vendor match score is used in matching.

| Comparison group | Reference rows | Same identity | Different identity | Unassigned |
| --- | ---: | ---: | ---: | ---: |
| Hidden direct labels | 62,020 | 53,126 | 20 | 8,874 |
| Subset also observed directly in another run | 60,008 | 53,126 | 7 | 6,875 |
| Historical transfers, assessed separately | 11,818 | 5,946 | 4 | 5,868 |

Recovery was 85.66% of the hidden direct labels. Thirteen of the 20 errors arose when the correct identity was missing from all donor runs. **Another 4,357 transfers have no linked comparison label.** The measured error fraction among directly verified transfers does not establish the global false discovery rate. Historical transfers are comparison points, not independent ground truth.

The direct linkage step withheld 172 otherwise eligible evidence records that lacked a unique matching peak. In the historical comparison, run, charge, intensity and raw time within 0.00501 minutes linked the previously transferred peaks. With all direct labels visible, the Java command transferred 10,286 identities. It retained 62,020 direct labels and withheld 85 ambiguous, 4,329 already present and 1,577 competing cases. The other 349,337 peaks lacked matches.

[Validation record](maxlfq/matching.json) · [Independent alignment calculations](../../tools/literature/mqprofile/reference.py) · [Packaged checks](../../tools/literature/mqprofile/check_matching.py)

Use Python 3.11 or later and Java. Omit `--archive` to run only the generated controls. The full comparison also checks the file hashes, tests all six holdouts and passes the first fold to the Java quantifier. Of 13,416 protein and sample rows in this first fold, 4,276 had component zero and lacked valid ratio support. Treat those zeros as unavailable. Five proteins had separate components. Compare samples only within a positive component for the same protein. The check also repeats the full unmasked import and matching workflow. It writes large temporary tables. Use a new disposable directory.

```sh
python -B tools/literature/mqprofile/check_matching.py --jar omicsmatic.jar --archive Ratio2_txt.zip --out checks
```
