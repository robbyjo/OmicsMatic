# Array genotyping for R040

[A cross-population compendium of gene–environment interactions](https://doi.org/10.1038/s41586-025-10054-6) reports genotyping the J-MICC/HERPACC Japonica NEO samples using Applied Biosystems Analysis Power Tools (APT) and SNPolisher, with a 95% sample call threshold. See [Supplementary Methods, lines 470–476](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf#page=30) and [Reporting Summary, page 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM2_ESM.pdf#page=1), which specifies APT 2.12.0.

This native command takes **normalized, summarized human array intensities and fitted posterior cluster parameters**. It supports the diploid two-dimensional scoring stage and a separate contrast quality check. There is no CEL processing, normalization, feature summarization, estimation of cluster parameters or vendor runtime. Restrict use to autosomal, diploid, biallelic probesets in a common fitted batch. These statistical checks do not establish equivalence to the authors' complete workflow.

## Score a batch

```sh
java -jar omicsmatic.jar array-genotyping call --input intensities.tsv \
  --models posteriors.tsv --out new-calls
```

Use tab-separated text. In the intensity file each sample occupies one contiguous block, with each modeled probeset exactly once. Values must be nonnegative **linear** A and B summaries on the scale used to fit the clusters. Mark missing measurements as paired `NA` fields so that they remain in the denominator.

```text
sample_id	probeset_id	a	b
example-1	p1	2048	512
example-2	p1	1024	1024
example-3	p1	NA	NA
```

The matching synthetic fitted model uses APT's compact seven-value layout. Each comma-separated field holds the contrast mean and variance, mean strength, variance strength, size mean and variance, and contrast–size covariance. The mean strength must be positive, variance strength nonnegative and the covariance matrix positive definite. Variance strength is a fitting parameter retained for input compatibility. Use a final posterior model, with cluster updates already applied.

```text
id	BB	AB	AA
p1	-2,0.1,2,2,10,0.1,0	0,0.1,2,2,10,0.1,0	2,0.1,2,2,10,0.1,0
```

The [public APT input/output source](https://github.com/rcallahan/affymetrix-power-tools/blob/9ad9f1031af12ba93bb6c59fd336ffa30f19f21c/sdk/chipstream/QuantLabelZIO.cpp) also defines expanded labels. Supply `id` plus all seven named columns per genotype using prefixes `Cluster_AA_`, `Cluster_AB_`, `Cluster_BB_` and suffixes `Mean`, `Variance`, `MeanStrength`, `VarianceStrength`, `YM`, `YSS`, `YXSS`. Compact values are read at single precision and expanded values at double precision. Metadata lines beginning with `#` are ignored. Intercluster fitting parameters are unused.

### Scoring and configurable assumptions

The [Axiom user guide](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0018363-AxiomDataAnalysis-UG-RUO.pdf#page=16) describes the log-scale coordinates. The following choices come from the [public APT Axiom example](https://github.com/rcallahan/affymetrix-power-tools/blob/9ad9f1031af12ba93bb6c59fd336ffa30f19f21c/sdk/apt/VIGNETTE-Axiom-probeset-genotype.dox) and [two-dimensional scoring source](https://github.com/rcallahan/affymetrix-power-tools/blob/9ad9f1031af12ba93bb6c59fd336ffa30f19f21c/sdk/label/snp.label.cpp). The paper does not specify the precise Japonica NEO cluster configuration.

1. Compute contrast as log₂(A) − log₂(B) and size as the average of the two logs. The [MvA transformation](https://github.com/rcallahan/affymetrix-power-tools/blob/9ad9f1031af12ba93bb6c59fd336ffa30f19f21c/sdk/chipstream/GenoUtility.cpp) replaces exact zeros with 0.001 and the command reports these replacements.
2. Evaluate three bivariate normal densities. Multiply each covariance matrix by 1 + `--inflate`/mean strength (default inflation parameter zero). With `--weights strength`, weight each density by its fraction of total mean strength. With `--weights equal`, leave each density unscaled.
3. Normalize together with a constant background density `--ocean` (default 0.00001). The highest genotype probability sets the forced call. Exact ties favor BB, then AB, then AA. Error is one minus that probability. Retain calls at or below `--max-error` (default 0.15), otherwise emit NC. There is no additional copy-number confidence adjustment.
4. Compare the fraction of accepted calls with `--min-call-rate` (default 0.95, inclusive). Failed samples are flagged and remain in the output.

`calls.tsv` reports coordinates, three genotype probabilities, background probability, error, forced call and final call. `samples.tsv` gives counts, call rate, heterozygosity among calls and the sample flag. `probesets.tsv` counts all samples and reports the minor allele frequency among accepted calls. For [snp-polisher](snp-polisher.md), use the appropriate retained sample set and join the probe-to-SNP mapping and required discriminant and offset metrics separately. These counts do not measure those metrics.

## Inspect nonpolymorphic control contrasts

```sh
java -jar omicsmatic.jar array-genotyping dqc --input controls.tsv --minimum 0.80 --out new-dqc
```

Use `sample_id`, `channel` (`AT` or `GC`) and `contrast` columns. Supply the prepared control contrasts used for Dish QC, separately from the genotype intensities. The example threshold is illustrative. Choose one appropriate for the assay. The source [non-overlap statistic](https://github.com/rcallahan/affymetrix-power-tools/blob/9ad9f1031af12ba93bb6c59fd336ffa30f19f21c/sdk/chipstream/MultiChannelNonOverlapCelListener.cpp) compares each AT contrast to the GC mean plus two [sample standard deviations](https://github.com/rcallahan/affymetrix-power-tools/blob/9ad9f1031af12ba93bb6c59fd336ffa30f19f21c/sdk/chipstream/CumulativeStats.h). `dish.tsv` reports the fraction of AT observations at or above that threshold. GC observations, the mean, the standard deviation and the threshold use the original single-precision rounding steps. At least one AT and two GC observations are required per sample.

**Check warnings before downstream use.** Read stderr, `WARNINGS.md` if present and `analysis-status.json`. **SKIP3** requires restoring a missing input or the matching posterior model. **FAIL2** requires correcting the table layout, invalid parameters, incompatible cluster matrices or incomplete sample blocks. Retry with a new output directory.

## Verification

The [independent verifier](array-genotyping/verify.py) uses the ten numeric rows from the [public APT posterior fixture](https://raw.githubusercontent.com/rcallahan/affymetrix-power-tools/9ad9f1031af12ba93bb6c59fd336ffa30f19f21c/sdk/chipstream/apt-convert-priors/test-posteriors.txt) with SHA-256 `610f8bf2d565fd6489883f190306e18d50a42f14400e873e5d6cce5bd89fb63c`. These are software test parameters. The study does not supply matched Japonica NEO intensities, fitted clusters and individual calls for direct comparison.

SciPy independently evaluates the normal log densities and normalization across 24 simulated samples per model for each of two configurations. It checks 480 calls, including missing inputs, and recomputes both sets of QC tables. Three independent contrast controls yield 0.60, 0.80 and 1.00. JUnit also verifies the inclusive 19/20 pass boundary. The controls do not execute vendor software.

```sh
python -I -B -X utf8 docs/literature/array-genotyping/verify.py \
  --source EXISTING_SCRATCH_DIRECTORY --java /path/to/java \
  --jar /path/to/omicsmatic.jar --out new-report.json
```

Use Python 3.11 or newer with NumPy and SciPy. Only the verifier requires these dependencies.
