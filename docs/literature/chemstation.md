# Evaluate ChemStation GC-FID chromatograms

**Check the denominator and the integration boundaries before interpreting composition.** Keep the complete fatty-acid signal, including compounds outside a selected panel. Verify peak assignments with standards and review matrix quality controls for every run. Area percentage alone does not correct for unequal detector responses.

[Yan et al., AJHG, R049](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087407/) used an Agilent 7890 and ChemStation 8.04 to evaluate adipose fatty-acid methyl ester chromatograms. A separate Visual Basic application exported results to Excel. The public articles omit the original signals, integration settings, participant export and response factors. The Java operations cover trace reading, instrument-reported areas, reviewed linear integration and downstream composition. They cannot establish the original settings, identify compounds automatically or reproduce the instrument's proprietary peak splitting. Individual records require [TwinsUK access](https://twinsuk.ac.uk/researchers/access-data-and-samples/request-access/).

## Read a trace or report

Use a new output directory for each run. Give the sample a non-identifying ID. Keep reports paired to the same injection, even if their time ranges match.

```sh
java -jar omicsmatic.jar chemstation trace --signal refs/V179.D/FID1A.ch --out trace --no-config --no-log
java -jar omicsmatic.jar chemstation report --sample V179 --signal refs/V179.D/FID1A.ch --report refs/V179.D/Result.xml --out injection --no-config --no-log
java -jar omicsmatic.jar chemstation report --sample run1 --report refs/001F0101.D/Report.TXT --out legacy --no-config --no-log
```

* `trace.tsv` gives minutes and pA for zero-offset GC-FID .ch encodings 179 and 181. These numbers describe binary layouts. They do not identify the software release. Preserve negative acquisition starts. Verify the original file digest because an aligned truncation can leave a plausible sample count.
* `peaks.tsv` preserves the FID1 A vendor area in pA·s, retention time, height, width, percentage and denominator. XML supplies start and end times and baseline levels. A text Area Percent table lacks these boundaries. Pairing XML with a signal enables `CHECK_AREA` and `CHECK_RELATIVE_ERROR`, calculated as (check − original) / original. Review isolated discrepancies above 0.01%. Check method-specific splits for any `OVERLAP` flag. Values unavailable from the report or trace are marked `NA`.
* [Agilent's report documentation](https://www.agilent.com/cs/library/usermanuals/public/CS-LTS_01.11_Concepts_en.pdf#page=193) distinguishes area percentages from calibrated measurements. When a listed total differs from the sum of rows, inspect excluded or reference peaks. The reader retains both quantities in the manifest.

## Integrate reviewed windows

Supply a tab-separated file of unique peak IDs and non-overlapping intervals. In this example the first and last levels are explicit. To draw the baseline through the measured endpoints use a dot in both baseline columns.

```text
PEAK	START_MIN	END_MIN	BASE_START_PA	BASE_END_PA
1	39.626667	39.993332	2.056719	2.057612
```

```sh
java -jar omicsmatic.jar chemstation integrate --sample V179 --signal refs/V179.D/FID1A.ch --windows windows.tsv --out integrated --no-config --no-log
```

Integration uses linear interpolation at fractional boundaries, subtracts the specified straight baseline and sums signed trapezoids in seconds. It reports the time and height of the largest baseline-corrected sample or endpoint. Every interval must contain an interior measurement and yield positive net area. The percentage total covers **only these windows**. A single selected window reports 100% by construction.

## Build profiles from complete assigned areas

Use `peaks.tsv` or a TSV with `SAMPLE PEAK AREA` columns. For multiple injections use one header and distinct sample IDs. For every key supply a reviewed assignment. The example below uses artificial values.

```text
SAMPLE	PEAK	TRAIT	CLASS	MULTIPLIER
control	1	C12:0	SFA	2
control	2	C16:0	SFA	1
control	3	remainder	OTHER	1
control	4	standard	EXCLUDE	1
```

```sh
java -jar omicsmatic.jar chemstation profile --areas areas.tsv --assignments assignments.tsv --ratios ratios.tsv --out profile --no-config --no-log
```

Each corrected amount is `AREA × MULTIPLIER`. Use positive finite values in compatible units. Review the standard's calibration convention before converting it to a multiplier. The input must include the full denominator. Use `OTHER` to include an unlisted component outside named class sums and `EXCLUDE` to remove a reference peak. Peaks with the same trait are summed. The optional ratio table has columns `TRAIT NUMERATOR DENOMINATOR` and uses component IDs, for example `C16:0/C12:0`, `C16:0`, `C12:0`.

Review the correction ledger in `corrected.tsv`. In `profiles.tsv`, components and class sums are percentages of the full corrected total. Ratios are unscaled. Missing components across samples yield `NA` for the affected component, class and ratio. Missing components can also make the observed denominator incomplete. Resolve missingness before interpreting percentages. No absent peak is imputed as zero.

**Skipped or failed analysis.** A missing local input yields `SKIP3`. Restore the indicated file. Invalid signals, mismatched XML acquisition limits, overlapping manual windows and inconsistent assignments yield `FAIL2`. Read stderr, `WARNINGS.md` and `analysis-status.json`, correct the issue and retry in a new directory. A successful report with warnings still needs review.

## Reproduce the checks

The Java commands above use only the JAR. For the separate comparison use Python 3.12, NumPy 2.3.5, rainbow-api 1.10.0 and lxml 6.1.1. If installation is unavailable, skip the Python signal comparison. The paper check uses the standard library. [fetch.py](../../tools/literature/chemstation/fetch.py) retrieves 18 checksum-pinned public files including the licenses. For offline use, restore the same paths and hashes under `refs`.

```sh
python -B tools/literature/chemstation/fetch.py --out refs
python -B tools/literature/chemstation/study.py --refs refs --out study
python -B tools/literature/chemstation/compare.py --jar omicsmatic.jar --refs refs --out checked
```

[compare.py](../../tools/literature/chemstation/compare.py) and [signals.py](../../tools/literature/chemstation/signals.py) check seven paired traces and exports from [IFPEN GC2ASM](https://github.com/ifpen/GC2ASM/tree/b336d6af3f0952e796cc388e2edf054e8561679b/src/test/resources) and [FAIRChemistry Chromhandler](https://github.com/FAIRChemistry/Chromhandler/tree/5b5b0f48826d9f1cbfd5f87ef4244645a73263c9/docs/usage/data/agilent_txt). These independent instrument fixtures have no assigned TwinsUK identities.

| Check | Observed result |
| --- | --- |
| Detector samples | 146,152 timestamps within 10⁻¹² min of rainbow and all corresponding intensities equal |
| Vendor peaks | All 135 XML and nine text peak records matched the exported numeric fields |
| Isolated XML intervals | 124 independently integrated areas, largest relative difference 0.00534% |
| Overlapping intervals | 11 flagged, largest straight-baseline difference about 118% |
| V179 unit response | 24 anonymous peak percentages within 0.000001 percentage point of the report |

For the five version 181 files rainbow emits one extra intensity without a corresponding timestamp. The Java reader follows the [documented trailing zero interpretation](https://github.com/openreadout/openreadout/blob/f529b57666f8dc3f4d7c31942245f30e3b55ec51/docs/provenance/chemstation.md) and keeps all timed values. Counting that last word as another sample increases the maximum isolated area error in V181.D from 0.00214% to 4.83%. In THREE-CHANNELS.D the FID percentages sum to 141.54%. The first peak explains the difference between the listed areas and the reported sum within rounding. The reason for the exclusion is unknown.

[study.py](../../tools/literature/chemstation/study.py) compares AJHG Table 1 to [the companion study's Table 2](https://www.nature.com/articles/s41387-026-00438-6/tables/2). All 21 sample counts, medians and means agree. Twelve displayed standard deviations square to the printed variances after rounding. All 21 are compatible when both quantities are allowed half a unit of rounding in their last decimal place. The two articles describe the same cohort.

**Confirm class membership before using R049.** AJHG lists four monounsaturated fatty acids. The companion article separates the trans fat, and its sample count differs from the class count. Participant coverage varies. Do not force the 18 selected components to sum to 100%. The generated `ratios.tsv` preserves the directions of the 15 ratios reported in AJHG Table 2 out of 41 screened. The comparison checks those directions using artificial numbers. Neither paper supplies individual chromatograms or original peak-level quality flags.
