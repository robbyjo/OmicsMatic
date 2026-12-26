# GATK copy ratios in human exomes

[Normalize interval counts and denoise copy ratios](gatk-denoise.md) with Java from TSV or HDF5. Check retained targets and GC correction before fitting segments.

[Plot modeled copy ratios and allele fractions](gatk-segment-plots.md) locally. Check segment boundaries and missing values in the offline viewer.

[Count copy-number events and affected patients](cna-burden.md) from R006, event ledgers or GATK segments. Resolve the conflicting R006 group totals before interpreting comparisons.

[Review tumor and normal allele counts](gatk-hets.md) with native GATK site selection. Fitted runs also check the original site exports. Review depth and sample pairing before interpreting allele balance.

**Start with `WARNINGS.md` and `statistics.tsv`.** A zero call can mean the caller had too little information to estimate its baseline. Check `call_status` before summarizing any gains, losses or neutral regions.

| Status | What to do |
| --- | --- |
| `UNDEFINED_BASELINE` | Withhold calls. Check normalization, interval coverage and the prespecified neutral range. GATK can write all zeros even for large shifts. |
| `ZERO_SPREAD` | Review scale, rounding and coverage. The estimated standard deviation is zero. |
| `NO_COPY_POINTS` or `NO_ALLELE_POINTS` | Treat the corresponding result as missing. Never infer balance from missing allele measurements. |
| `SKIP3` | Restore the requested file or the official JAR and a compatible Java executable. Skip model fitting if installation is unavailable. |
| `FAIL2` | Correct the reported input, resource or runtime problem. Retry with a new output directory. |

## Run a model or call existing segments

The Java caller accepts an existing GATK `.cr.seg` file without an external dependency. To fit segments first, use the original [ModelSegments](https://gatk.broadinstitute.org/hc/en-us/articles/360037260971-ModelSegments-BETA) local JAR from [4.7.0.0](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0) or [4.1.9.0](https://github.com/broadinstitute/gatk/releases/tag/4.1.9.0). Extract the matching `gatk-package-*-local.jar` from the official archive. Check the [release and input digests](../../tools/literature/gatk_cn/inputs.json). The adapter verifies the binary and version before execution. No download is needed for a native call.

Substitute the paths to the OmicsMatic JAR, official GATK JAR and data. These examples use the public control filenames. Choose a separate new output directory for each command. The default GATK version is 4.7.0.0. Set `--gatk-version 4.1.9.0` to select the earlier release. Optional runtime controls are `--java PATH`, `--memory-mb 2048` and `--timeout 3600` in seconds.

```text
java -jar omicsmatic.jar gatk-tools --method call-copy-ratio-segments --input control.seg --out calls --no-config --no-log
java -jar omicsmatic.jar gatk-tools --method model-segments --ratios ratios.tsv --tumor-counts tumor.tsv --normal-counts normal.tsv --gatk gatk.jar --out paired --no-config --no-log
```

Omit both count files for ratios alone. Omit only the normal for tumor-only genotyping. Tumor-only analysis can miss constitutional heterozygotes. Check the matched sample, purity and ploidy independently. The workflow begins with denoised ratios or prepared segments. It does not determine absolute copy number, call loss of heterozygosity (LOH) or provide a clinical interpretation.

Use uncompressed tab-delimited GATK files with a SAM sequence dictionary and one sample (`@SQ` and `@RG` with `SM`). Use one-based inclusive, nonoverlapping coordinates in sequence order. Keep dictionary order, lengths, assembly and MD5 tags consistent. Match tumor identifiers across inputs. The normal needs a distinct identifier and the same ordered sites and reference bases. Different observed alternate bases trigger a warning and pass through unchanged.

| Input | Required columns in order |
| --- | --- |
| Denoised ratios | `CONTIG START END LOG2_COPY_RATIO` |
| Counts | `CONTIG POSITION REF_COUNT ALT_COUNT REF_NUCLEOTIDE ALT_NUCLEOTIDE` |
| Existing segments | `CONTIG START END NUM_POINTS_COPY_RATIO MEAN_LOG2_COPY_RATIO` |

## Reading the results

The [native caller](../../src/main/java/org/jlinalg/cli/GatkSegmentCaller.java) follows the [original calculation](https://github.com/broadinstitute/gatk/blob/4.1.9.0/src/main/java/org/broadinstitute/hellbender/tools/copynumber/caller/SimpleCopyRatioCaller.java). Convert the mean log2 ratio back to linear space. Select the closed neutral range (`--lower 0.9 --upper 1.1`). Weight by inclusive genomic length. Divide the weighted sum of squared deviations by total length times (k − 1)/k for k selected segments. Trim once at `--outlier-z 2`, then refit. Segments in the original band retain a zero call. For others the deviation must strictly exceed `--calling-z 2` standard deviations for a + or − call. Both methods accept these settings. Use prespecified values and document changes.

* `statistics.tsv` records the two fits. `calls.seg` preserves the input SAM records. `calls.igv.seg` provides the viewer table. GATK can normalize the SAM header version when rewriting a file.
* `regions.tsv` joins mean log2 ratios and calls with point counts and posterior 10th, 50th and 90th percentiles. These posterior medians can differ substantially from the caller input. `NOT_MODELED` identifies standalone calls. Missing model estimates remain `NaN`.
* `sample.*` retains upstream model tables. Inspect `manifest.yaml` for input digests and settings and `analysis-status.json` for execution status. Protect outputs, paths, logs and sample identifiers.

## What was checked

The [catalog mapping](gatk-copy-number-papers.tsv) separates the R006 copy-number use from its base recalibration and single-cell steps, the P114 germline CNV model and [other GATK operations](../gatk-germline-studies.md). In [R006](https://www.nature.com/articles/s41588-024-01929-x), [supplementary methods, page 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=10) describe a GATK workflow and in-house review. They do not specify this pair of subcommands or a copy-number release. Page 9 identifies 4.1.9.0 for recalibration. Churchill, the authors’ segment files and their LOH decisions remain unreplicated.

The [published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx) reports 145 events in 100 samples, 48 with at least one event. Table 6 gives chromosome detail for 37 of the same samples. All 37 totals match Table 5, with seven losses, one gain and seven copy-neutral LOH events. **Do not add the tables together.** The remaining 63 samples account for 130 events without that detail. The [workbook check](../../tools/literature/gatk_cn/r006.py) exports aggregates only.

The separate [software comparison](../../tools/literature/gatk_cn/compare.py) uses official test files. For each release it checks model tables byte for byte, both call tables after SAM metadata, interval summaries and both sets of statistics at the precision printed by GATK. The three fits each have 93 ratio intervals and five segments. Of 196 sites per count file, two contribute to the tumor-only fit and one to the paired fit. In the paired control the other four segments lack allele measurements. Only one segment lies in the default neutral band. All five calls are zero with an undefined baseline. Further controls exercise a wider range, unequal spans, outlier removal, zero variation and missing observations.

For offline verification use Python 3.10 or later, Java 21 and the exact files named in the [manifest](../../tools/literature/gatk_cn/inputs.json). Supply absolute executable and JAR paths and fresh JSON paths. Run the first command for the study only. The second also repeats the study check.

```text
python -B tools/literature/gatk_cn/r006.py --workbook reference/R006.xlsx --out study.json
python -B tools/literature/gatk_cn/compare.py --java JAVA --jar JAR --gatk419 GATK419 --gatk470 GATK470 --inputs reference --report comparison.json
```
