# From read counts to copy ratios

Use `gatk-tools --method denoise-read-counts` to normalize one sample and, with a compatible panel of normals, remove technical variation. This native Java operation implements [GATK 4.7.0.0 DenoiseReadCounts](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/copynumber/DenoiseReadCounts.java). It accepts GATK count tables and HDF5 files on Windows without installing GATK. It does not train a panel.

**Check WARNINGS.md and normalization.tsv before using the result.** Supply read counts for the same assembly, assay and ordered target intervals as the original panel. Keep patient identifiers and results private. With no panel, the two output tables are identical. Zero components still apply the panel's filtering and normalization. Neither case removes technical components.

## Run

Use a fresh output directory. Replace paths with your own files.

```sh
java -jar omicsmatic.jar gatk-tools --method denoise-read-counts --input patient.counts.tsv --annotated-intervals targets.tsv --out corrected
java -jar omicsmatic.jar gatk-tools --method denoise-read-counts --input patient.counts.hdf5 --count-panel capture.pon.hdf5 --number-of-eigensamples 1 --out normalized
```

* Use an uncompressed GATK TSV with SAM sequence dictionary and one sample in the read groups, followed by CONTIG, START, END and COUNT. Use tab separators, one-based inclusive coordinates and nonnegative integer counts. The HDF5 alternative uses the single-sample CollectReadCounts layout.
* With no panel, optionally supply a matching GATK dictionary and the same first three interval columns followed by GC_CONTENT. Extra annotation columns are ignored. Use finite GC fractions from 0 to 1. With a panel, the panel controls GC correction. An explicitly supplied annotation file must exist but is ignored, with a warning.
* Use a [format 7.0 HDF5 panel](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/copynumber/denoising/HDF5SVDReadCountPanelOfNormals.java). The count intervals must match all **original** targets, even those later filtered out. The Java reader requires matching dictionary order, lengths, assembly and MD5 fields. It rejects differing dictionaries where GATK may warn. Regenerate incompatible inputs before continuing.
* Omit `--number-of-eigensamples` to use all available components. Requests above the available count use all with a warning. With no panel the setting is ignored. The basis requires memory proportional to the number of selected components times the number of retained targets. No square target-by-target projection is built.

## What the calculation does

1. Divide by the total count across original targets. Optional [GC correction](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/copynumber/denoising/GCBiasCorrector.java) uses 101 rounded GC bins. Smooth bin medians with weights equal to bin size times exp(−distance / 2.02), divide by that estimate and restore the sum.
2. If a panel is supplied, keep its filtered intervals in order and divide each adjusted fraction by the corresponding panel median.
3. Divide by the sample median, apply a floor of 10⁻⁹, take log₂ and subtract the median on the log scale. The two centering steps matter for even numbers of intervals.
4. Following [GATK’s projection](https://github.com/broadinstitute/gatk/blob/4.7.0.0/src/main/java/org/broadinstitute/hellbender/tools/copynumber/denoising/SVDDenoisingUtils.java), subtract the projection of that standardized vector onto the requested leading orthonormal eigensamples. No singular-value scaling is applied.

## Interpret results

`normalization.tsv` lists the original and retained interval counts, coverage, medians, GC choice and actual component count. Inspect `intervals.tsv` for targets filtered by the panel and values affected by the log floor. A filtered target has no reported ratio. Both `sample.standardizedCR.tsv` and `sample.denoisedCR.tsv` preserve the sample and target order. The ratios are written at Java double precision. GATK writes six decimal places.

* **SKIP3** means a requested input or runtime is unavailable. Restore the file or skip the analysis if installation is prohibited.
* **FAIL2** means a required check or calculation failed. Check counts, GC values, sample and dictionary, targets, positive medians, panel format and options. Retry in a new directory. No partial ratio table should be used.
* Use `sample.denoisedCR.tsv` as `--ratios` for [model-segments](gatk-copy-number.md). That separate operation needs a supported GATK runtime. A single fitted segment can leave the baseline undefined. Withhold the call if statistics.tsv shows UNDEFINED_BASELINE. Check purity, ploidy and matched allele evidence separately. A ratio alone cannot establish loss of heterozygosity.

## Study attribution and validation

[Stiff et al., R006](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/#Par49) describe the Churchill analysis of matched exomes. Their [supplementary methods, PDF page 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=10) identify a GATK copy-number workflow. The exact denoising command, release, panel and decision rule for loss of heterozygosity are unresolved. Keep this study analysis pending. The example below is a Broad Institute software control using chromosome 20.

[Results and provenance](gatk-denoise-validation.json) cover 48 combinations per build of two count formats, two annotation settings, three panel settings and four component choices. Both public panels retain 85 of 94 intervals and have two components. The original statistical calculations were run through GATK’s Java API, with JHDF for file access. On Windows the verifier reported SKIP3 because GATK's native HDF5 dependency was unavailable. Test inputs and official JAR digests are pinned in [the verifier](../../tools/literature/gatk_cn/verify_denoise.py) and [runtime manifest](../../tools/literature/gatk_cn/inputs.json).

### Reproduce the comparison

Use Python 3.11+, Java 17 or newer and the official GATK 4.7.0.0 local JAR. Verify the JAR digest against the manifest first. Run from the project root. Supply the built OmicsMatic JAR. Use a separate fresh directory per comparison.

```sh
python -B tools/literature/gatk_cn/verify_denoise.py --inputs controls --fetch
python -B tools/literature/gatk_cn/verify_denoise.py --inputs controls --java java --jar omicsmatic.jar --gatk470 gatk.jar --out comparison
```

The second command requires native HDF5 support in the upstream runtime. For Windows use the [reference driver](../../tools/literature/gatk_cn/GatkOracle.java) after fetching the same five verified fixtures. The driver is specific to the two single-chunk test panels. GATK must appear first on the classpath. The OmicsMatic package supplies JHDF. The driver compares input metadata and counts before calling the original GATK normalization and projection methods.

```powershell
java -cp "gatk.jar;omicsmatic.jar" tools/literature/gatk_cn/GatkOracle.java controls reference
python -B tools/literature/gatk_cn/verify_denoise.py --inputs controls --java java --jar omicsmatic.jar --reference reference --out comparison
```

Use only trusted reference files. The verifier checks all output coordinates and values against GATK tables with half a unit of rounding tolerance. The driver also writes unrounded values in standardized then denoised order. When unrounded files are present, the verifier requires the full set and checks the absolute differences against 10⁻¹². Exit code 0 from a fixture fetch verifies the inputs only.
