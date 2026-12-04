# Variance partitioning and repeated-measures tests

The `variance-partition` command estimates the fraction of feature variance associated with a predictor, fits multivariable and mixed models, and tests differential abundance with repeated samples. It supports the model operations reported in the human prefrontal cortex lifespan atlas and the childhood nutrition trial. [Cortex methods](https://doi.org/10.1038/s41586-026-10271-7) · [Nutrition methods](https://doi.org/10.1038/s41586-023-06838-3)

| Method | Input | Result |
| --- | --- | --- |
| `single` | Normalized feature matrix and one numeric sample predictor | Native Java fit with intercept, predictor fraction and residual fraction |
| `fractions` | Normalized matrix, model formula, optional precision-weight matrix | Per-feature fractions from variancePartition 1.33.11 |
| `dream-counts` | Raw count matrix, repeated-measures formula and named coefficients | TMM factors, voom weights and coefficient statistics from variancePartition 1.24.0 |

## Running the models

Use tab-separated files. The matrix begins with `feature`, followed by unique sample IDs. The metadata begins with `sample`, followed by named covariates. Sample order may differ between files. Precision weights must be positive and finite and carry matching feature and sample names. The upstream models resolve formula variables from metadata, including interactions, random intercepts, scale, log and log2 transformations. Use `--factors` to identify categorical variables coded with numbers. Set treatment reference levels explicitly.

```sh
java -jar omicsmatic.jar variance-partition --method single \
  --matrix normalized.tsv --samples samples.tsv --predictor age \
  --transform log2p1 --out age-fractions

vp="$HOME/.local/opt/omicsmatic/variancepartition"
java -jar omicsmatic.jar variance-partition --method fractions \
  --matrix normalized.tsv --samples samples.tsv --formula '~ week + (1|participant)' \
  --factors participant --r-library "$vp/1.33.11" --out mixed-fractions

java -jar omicsmatic.jar variance-partition --method dream-counts \
  --matrix counts.tsv --samples samples.tsv \
  --formula '~ study_arm * study_week + (1|PID)' --factors PID \
  --reference study_arm=Y --coefficients 'study_armX,study_armX:study_week' \
  --span 0.8 --r-library "$vp/1.24.0" --out treatment-tests
```

For the single-predictor fit, the explained sum of squares is the squared slope multiplied by the centered predictor sum of squares. The command divides both modeled and residual sums of squares by their total. It omits missing predictor–response pairs for each feature and reports their usable sample count. The R fraction model uses upstream defaults, including maximum likelihood for mixed models. The dream workflow applies edgeR TMM normalization, voomWithDreamWeights, Satterthwaite tests and BH adjustment separately for each requested coefficient, following the trial analysis. [Upstream package](https://bioconductor.org/packages/variancePartition) · [Authors’ archived code](https://doi.org/10.5281/zenodo.8000098)

## Runtime and required actions

- The Java single-predictor fit requires only the packaged JAR. An undefined fraction is written as `NA` with a warning. Check sample counts and variation in the predictor and outcome.
- Both R versions are installed on the authorized Linux host under the prefix in the example. Elsewhere, create separate R libraries and install the dependencies in each release’s DESCRIPTION. The 1.33.11 library was validated with lme4 1.1-35.1. A migration warning from lme4 2.0-1 caused this historical fitter to abort. The 1.24.0 release worked with lme4 2.0-1 and its documented quiet option on R 4.6.2. The original elapsed-time message otherwise failed on that R version. [1.33.11 source](https://github.com/DiseaseNeuroGenomics/variancePartition/commit/697a51094134fc5d16c481bd6f5229c0a1b799d9) · [1.24.0 source archive](https://bioconductor.org/packages/3.14/bioc/src/contrib/Archive/variancePartition/variancePartition_1.24.0.tar.gz) · [Historical lme4](https://cran.r-project.org/src/contrib/Archive/lme4/lme4_1.1-35.1.tar.gz)
- **Exit 3** means the selected R runtime or package version was unavailable. Install the named dependency, select its parent library with `--r-library`, or skip the analysis. **Exit 2** means an input, formula or fit failed. Read `WARNINGS.md` and `R.log`, correct the problem and retry in a new output directory. Successful outputs include model-stage warnings and session versions when applicable.
- Use normalized continuous expression or residuals for fractions and raw counts for voom. Use the intended feature set before normalizing because subsetting features changes library sizes. In the native fit each row receives its own complete-case sample count. For the R workflows, explicitly align and subset samples with complete model covariates.

To install elsewhere, use separate writable library directories. With R, BiocManager, remotes and a working R build toolchain, run the following in an R session. Run each release block in a fresh session so already-loaded packages come from the intended library.

```r
# First session. Original longitudinal count workflow.
lib <- path.expand("~/R/variancePartition-1.24.0")
dir.create(lib, recursive=TRUE, showWarnings=FALSE)
.libPaths(c(lib, .libPaths()))
options(repos=BiocManager::repositories())
BiocManager::install("edgeR", lib=lib, ask=FALSE, update=FALSE)
remotes::install_url("https://bioconductor.org/packages/3.14/bioc/src/contrib/Archive/variancePartition/variancePartition_1.24.0.tar.gz",
                     lib=lib, dependencies=NA, upgrade="never")
```

```r
# Second session. Original variance decomposition.
lib <- path.expand("~/R/variancePartition-1.33.11")
dir.create(lib, recursive=TRUE, showWarnings=FALSE)
.libPaths(c(lib, .libPaths()))
options(repos=BiocManager::repositories())
remotes::install_version("lme4", "1.1-35.1", lib=lib, upgrade="never")
remotes::install_github("DiseaseNeuroGenomics/variancePartition@697a51094134fc5d16c481bd6f5229c0a1b799d9",
                        lib=lib, dependencies=NA, upgrade="never")
```

## What the studies establish

**Cortical age effects.** We inspected every one of the 1,295,294 published gene-by-subclass and age-group variance rows. Giving all 26 subclasses equal weight, age accounted for 4.07% of variation in development and 2.04% in late adulthood. The original per-donor pseudobulk object requires PsychAD access. The authors’ expression code calls dreamlet. Their separate composition code fits crumblr, residualizes covariates, then fits a single log-age predictor to those residuals. Supplementary Table 3 contains crumblr effect estimates. [Original expression code](https://github.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/blob/cf7eb72b1391ce8ad53cc0da62203d14df56d629/VariancePartition/VariancePartition_age.R) · [Composition code](https://github.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/blob/cf7eb72b1391ce8ad53cc0da62203d14df56d629/nuclei_composition/nc_lifespan_trends.R)

**Longitudinal nutrition study.** Both sets of 837 adjusted MAG p-values in Supplementary Table 4 agreed with direct BH recalculation to within 4 × 10⁻¹⁵. None was below 0.05. The study archive supplies transformed MAG abundances and filtered raw transcript counts. Its analysis script refers to a separate raw MAG matrix. On 350 deposited samples from 117 participants, the Java age model matched the original package across all 837 transformed MAGs. On a 96-transcript subset, 192 fitted coefficients and their associated statistics agreed with direct dream within 5 × 10⁻¹⁴. All 33,600 voom precision weights agreed within 5 × 10⁻¹⁶. These tests use the deposited study data at their available measurement level. [Qualification](literature/variancepartition/QUALIFICATION.json) · [Study role inventory](literature/variancepartition/SOURCE-ROLES.json)

The reference manifest includes the exact GCS generations and restore commands. To recreate the benchmark inputs, run `Rscript qualify.R prepare` beside the restored references. Run `direct-fractions LIBRARY` and `direct-dream LIBRARY` with the same script to generate independent fits. For the packaged comparisons, use the sample sheet in `benchmark`, `vst.tsv` with the predictor `age_at_sampling`, and `vst96.tsv` with `~study_week+(1|PID)`. Use `weights.tsv` and `~log2(age_at_sampling+1)` for the weighted fit. Use `counts.tsv` and the treatment example above for dream. Name the result directories `benchmark/native`, `benchmark/fractions`, `benchmark/weighted` and `benchmark/dream`. Run `R_LIBS_USER="$vp/1.33.11" Rscript qualify.R compare` to compare every output and check the published tables. [Restore manifest](literature/variancepartition/REFERENCE-GCS.json) · [Reproduction script](../tools/literature/variancepartition/qualify.R)
