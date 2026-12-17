# AmpliconSuite cohort summaries for R005

Use these commands to review **prepared, anonymous human tumor measurements** or count published events. Read `WARNINGS.md` and `analysis-status.json` even on success. **SKIP3** means restore the missing input if available, otherwise leave that analysis skipped. **FAIL2** means correct the reported input, option or destination error. Use a new output directory on retry. Neither status returns a result table.

## Published sample classifications

```
java -jar omicsmatic.jar ampliconsuite cohort --input table1.tsv --out counts
```

Use the built JAR's actual name. Supply tab-separated columns `analysis_type sample_id amplicon_index amplicon_classification` from the first worksheet of [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549044.1/41588_2024_1949_MOESM3_ESM.xlsx). These are columns A, B, C and F below the title and header. Keep `single timepoint` and `multi timepoint` separate. Each event must have a unique index within its sample and stratum. Use the literal `#N/A` in both event fields for a sample explicitly listed without amplification. Do not convert missing reports to negative samples.

The first table below gives **events** and the second gives **sample records**. A sample with both classes counts once under ecDNA. A sample with only ChrAmp events counts under ChrAmp. Only a reported negative row qualifies as NoAmp.

| Stratum | ecDNA | ChrAmp |
| --- | ---: | ---: |
| Single timepoint | 654 | 2,126 |
| Multi timepoint | 47 | 258 |

| Stratum | Samples | ecDNA | ChrAmp | NoAmp |
| --- | ---: | ---: | ---: | ---: |
| Single timepoint | 2,196 | 458 | 397 | 1,341 |
| Multi timepoint | 148 | 41 | 24 | 83 |

These are checks on the 4,509 supplied rows. Do not extrapolate them to the [paper's](https://doi.org/10.1038/s41588-024-01949-7) full study or interpret timepoint records as independent people. Inspect `events.tsv`, `samples.tsv` and `cohort.tsv` for the three levels of reporting.

## Statistical review

```
java -jar omicsmatic.jar ampliconsuite review --input profiles.tsv --segments summaries.tsv --out review
```

Both files use tab separators and the same stratum and sample identifiers. Use letters, digits, underscores, dots or hyphens for identifiers. Start with a letter, digit or underscore and avoid the missing value marker `NA`.

- Supply `analysis_type sample_id subject axis start end log2` in summaries.tsv. Use anonymous axes, nonnegative integer starts and larger ends, with width equal to end minus start. Use a common measurement scale. `measurements.tsv` reports the estimated copies as 2 raised to the power of log2 plus one, and the inclusive width and copy thresholds of 50,000 and 4.5. The command groups eligible intervals by sample in the single stratum and by subject in the multi stratum. It merges touching and overlapping intervals per axis and reports the union width and number of components. Each member receives the same group summary. Avoid summing these repeated values.
- Start profiles.tsv with `analysis_type sample_id amplicon_index`. Add the five nonnegative evidence weights `invalid linear trivial noncyclic cyclic`, then `rearrangements complex_content cyclic_content above_minimum`. The rearrangement count must be an integer. The remaining three values are nonnegative content totals. The command divides weights by the larger of one and their sum.
- Finish with four fractions `foldback bfb_weight distal bfb_ratio`, the nonnegative maximum `maximum`, a supplied 0 or 1 indicator `bfb_has_ec` for ecDNA evidence in a breakage–fusion–bridge profile and a nonnegative integer cluster count `ec_clusters`. Supply zero clusters for unflagged profiles. To record a reported negative, put `#N/A` in every column after the sample ID.
- Review initial and final classes, flags and the count before fallback in `profiles.tsv`. An initially positive ecDNA flag with no clusters can leave a positive historical count but a negative final flag. Use the final flag for the event summary. Check every unresolved specimen, every singleton in the longitudinal stratum and every disagreement with interval eligibility. Invalid-only evidence or a missing report cannot establish a negative sample.

The [pipeline commit](https://github.com/AmpliconSuite/AmpliconSuite-pipeline/commit/75a862bb9564eb00f16ed2aafceb02ee2060884e) and study cite 0.1344.2. The script at that commit identifies itself as 0.1344.1. The [classifier comparison](https://github.com/AmpliconSuite/AmpliconClassifier/blob/f65fca00dca571e9b139999422428614c2009921/amplicon_classifier.py) uses 0.4.11. The Java code checks numerical decisions on supplied summaries. It does not reconstruct graphs, estimate input evidence from raw data, assign vertices or reproduce the complete historical analysis. No clinical interpretation is supported.

## Reproduce the comparison

Run [the verifier](ampliconsuite/verify.py) with Python 3.11 or later and openpyxl. Java use alone has no Python requirement. The verifier checks SHA-256 before loading three numerical functions from the two upstream scripts. It retrieves the scripts and workbook from pinned URLs or reads the three files named in `PINS` from an optional local `--source` directory. Use an absolute path for a custom Java executable.

```
python docs/literature/ampliconsuite/verify.py --java java --jar omicsmatic.jar --out comparison.json
```

Across 480 deterministic synthetic profiles, the classification checks include 51 breakage–fusion–bridge flags and 26 empty-cluster fallbacks. The verifier checks 1,440 copy calculations, independently sums elementary spans for 240 paired subjects and compares all 2,344 published sample records. The profiles and spans are synthetic controls. Only the cohort check uses the published worksheet.
