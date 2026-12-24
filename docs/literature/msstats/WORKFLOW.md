# MSstats protein abundance comparisons

[Summarize peptide intensities in Java](native-summary.md) and pass the protein table directly to `msstats compare-native`. Confirm a single fraction and light label before running. Review imputation counts and missing runs. The MSstats spike-in check covers three normalization methods and 270 comparisons. The original P032 pulldown measurements remain unavailable.

OmicsMatic runs the original MSstats 4.8.7 feature-processing and comparison functions through `msstats dda`. The Java `msstats compare-native` command fits fixed or mixed effects from log₂ protein-run summaries. Both commands take a named contrast table and write `results/comparisons.tsv`. [Original MSstats package](https://bioconductor.org/packages/3.17/bioc/html/MSstats.html)

## From measured features

```sh
java -jar "$JAR" msstats dda --features features.tsv --contrasts contrasts.tsv \
  --normalization equalizeMedians --rscript /usr/bin/Rscript \
  --r-library "$HOME/.local/opt/omicsmatic/msstats/4.8.7/library" --out dda-results
```

Use a new output directory. The DDA input is a UTF-8, tab-separated file with the columns `ProteinName`, `PeptideSequence`, `PrecursorCharge`, `FragmentIon`, `ProductCharge`, `IsotopeLabelType`, `Condition`, `BioReplicate`, `Run` and `Intensity`. The R bridge reads plain TSV, optionally gzip-compressed. Tabs and newlines delimit fields and records, and quote characters are literal. Supply raw, nonnegative feature intensities. Empty, `NA` and `NaN` intensity fields denote missing measurements. Every run must belong to one biological replicate and condition. The default `--condition-class character` treats condition names as literal text. If the original R `Condition` column was a factor, use `--condition-class factor` and put its original factor levels in order in the contrast-table header. MSstats 4.8.7 can encode feature-level group labels differently for these two R input types.

The available normalizations are `equalizeMedians` (default), `none` and `quantile`. The original package performs feature processing, protein summarization and design-dependent model fitting. The output includes processed features, protein-run summaries, contrast estimates, fitted model classes and singularity flags, and the original R objects. The manifest and `results/run.json` record options, versions and file hashes. [Install or check the pinned R runtime](SETUP.md)

## From log₂ protein-run summaries

```sh
java -jar "$JAR" msstats compare-native --runs dda-results/results/protein-runs.tsv \
  --contrasts contrasts.tsv --out comparison-results
```

Each input row identifies a `Protein`, `RUN`, `GROUP` and `SUBJECT` and supplies a `LogIntensities` value. Include the original `TotalGroupMeasurements`, `NumMeasuredFeature` and `NumImputedFeature` columns to reproduce feature missingness and imputation percentages. Keep one table per normalization. For [paired samples and technical replicates](repeated.md), use stable biological subject IDs across conditions. Inspect `results/models.tsv` for each fit and any competing zero-variance solution.

The first contrast column is `Label`. Provide one coefficient column per observed condition. Each row needs both positive and negative weights that sum to zero. In this example a positive estimate means the protein was more abundant in the treated samples.

```tsv
Label	Control	Treated
Treated_minus_Control	-1	1
```

Results include the log₂ fold change, SE, t statistic, residual degrees of freedom, two-sided P value, Benjamini–Hochberg adjusted P value within each contrast, source issue flag and feature-coverage percentages. The 95% intervals are derived from the reported estimate, SE and degrees of freedom. For a one-subject dilution series the intervals quantify technical variation.

## Warnings and recovery

- **SKIP3, a required file or runtime is missing.** Read `WARNINGS.md`, restore the named file, or run the pinned runtime check before retrying with a new output directory. Installing the original R runtime is optional for the Java comparison command. [Runtime setup](SETUP.md)
- **FAIL2, invalid or unreportable analysis.** Check the condition names, contrast weights, run identifiers, replication pattern and residual variance. For the original workflow, inspect `original.log`. Inspect diagnostic results retained for an unreportable fit.
- **A contrast side has no observed data.** MSstats can report `oneConditionMissing`, a signed infinity and an adjusted P value of zero. Exclude these rows from significance claims. A `completeMissing` result has no estimated contrast. Loss of all measurements can also remove the protein identifier from the original result.
- **Competing variance estimates.** Review `competingZero` fits against the original R output. The [paired benchmark](repeated.md) shows three changed adjusted decisions.
- **Singular mixed model.** Inspect `results/models.tsv`, the fitted R object and the replicate design before interpreting uncertainty. Review finite, issue-free estimates separately from failed fits.

## Study and original comparisons

P032 used MSstats 4.8.7 through artMS 1.18.0. The public archive provides identification files, study design and SAINTexpress interaction results. An exact between-state MSstats fit still requires the original feature intensities, artMS settings and signed contrasts. [P032 source audit](P032.md)

The six-protein Latin-square benchmark has known concentrations, six mixtures and three technical injections per mixture. The checked-in original tables cover two normalizations. The native fit matched the original across all 180 contrasts. The largest absolute difference in log₂ fold change was 8.0 × 10⁻¹⁵. The largest P-value difference was 2.0 × 10⁻¹⁵. In a further 24 comparisons with selected groups withheld, the native command preserved all seven signed infinite effects and both entirely missing comparisons, including the source adjustments and issue flags. [Native comparison results](NATIVE-COMPARISON.json) · [Six-protein benchmark](SPIKEIN.md) · [24 original missingness controls](FIXED-CONTROLS.tsv) · [Reproducible native comparison](../../../tools/literature/msstats/native_compare.py)

The original R adapter was checked on the complete package-supplied standard with each supported normalization and both supported condition representations. Factor mode preserves the historical feature group coding. The character option preserves the input condition names. [Packaged feature, run and comparison checks](SPIKEIN-PACKAGED.json) · [Original workflow and study replay instructions](ORIGINAL.md)
