# Original RE2C meta-analysis

The `re2c original` command fits the Lee, Eskin and Han model to aligned, signed GWAS effect estimates from 2 through 50 studies. It runs the authors’ unmodified R analysis driver and empirical calibration tables. The source banner identifies version 1.06, dated March 1, 2021. The authors’ repository has no release tags. The adapter pins the source and table bytes at commit `67d2999bbb775e6a69748788ac01b7dfa60243be`. The repository carries the GNU General Public License v3. [Original source](https://github.com/cuelee/RE2C/tree/67d2999bbb775e6a69748788ac01b7dfa60243be) · [Methods paper](https://doi.org/10.1093/bioinformatics/btx242)

## Run

Install R and the `mvtnorm` package. The default source directory is `$HOME/.local/opt/omicsmatic/re2c/1.06`. A different location can be supplied with `--source`. Use `--threads 1` with R for Windows. The original driver uses fork-based parallelism for larger thread counts on Linux. Five original file hashes, including the RData containing fitted functions and 49 rows of simulation calibrations, are checked before R runs. [Runtime](ORIGINAL-RUNTIME.json) · [Generation-specific restoration](ORIGINAL-REFERENCES.json)

```sh
java -jar omicsmatic.jar re2c original \
  --input aligned-effects.tsv --correlation study-correlation.tsv \
  --source /path/to/RE2C --threads 2 --out meta-results
```

The input has one variant ID and pairs of beta and standard error in study order. Spaces, tabs and gzip are supported. The original format is headerless. An optional header may use `rsID beta1 se1 beta2 se2`. Supply comparable effect scales and align all studies to the same effect allele. Association inputs contain no allele fields, so the caller relies on the input harmonization.

The optional correlation file is a headerless, symmetric, positive-definite matrix in the same study order. Each diagonal entry is 1. The default is an identity matrix. RE2C constructs each variant’s covariance matrix as `diag(SE) × correlation × diag(SE)`. The authors’ calibration tables interpolate over the average off-diagonal correlation, which must fall within [0, 1) for each tested subset.

Use `NA NA` for a missing study. The original driver’s missing-study branch writes its numerical columns without separators. The adapter groups rows by their observed studies, runs each with that subset’s correlation matrix and restores the original order and marker IDs. This calls the original complete-data numerical path for each subset. `row-map.tsv` records the included, one-based study indices and maps the internal R row tokens to the input. Rows with fewer than two observed studies are listed in `unreported.tsv`.

## Read the results

`results.tsv` includes `LSs`, the GLS fixed-effect estimate rounded to two decimals, and `LSp`, its original p-value. **The column labeled `LSse` contains the variance rounded to two decimals.** Small variances can print as zero. To recover a standard error, compute the square root of the unrounded GLS variance from the input covariance. Independent-study fits also report the original I², Q and Q p-value. The structured output uses `NA` for these three fields when the fitted subset has nonzero correlation.

`RE2Cs1` and `RE2Cs2` are the mean and heterogeneity components. The output follows the driver’s actual header. `RE2Cp*` is the chi-square-mixture p-value for the joint statistic. `RE2Cp` uses the empirical threshold and can equal 1. The code does not select a test or apply an additional multiplicity correction. `original/` contains the original raw results, correlation submatrices, compact input and R logs for each batch. [Tagged R implementation](https://github.com/cuelee/RE2C/blob/67d2999bbb775e6a69748788ac01b7dfa60243be/R/runAnalysis.R)

**Warnings and recovery.** A missing source, altered calibration, inaccessible input or unavailable R package returns SKIP3. Restore the named file or install `mvtnorm` in the selected `--r-library` directory. A malformed input, invalid matrix, timeout or failed process returns FAIL2 with the corrective action in `WARNINGS.md`. The upstream driver can finish successfully while omitting individual fits after R errors. The adapter lists those rows in `unreported.tsv`, preserves the associated R console output and warns how many fits were affected. Examine the standard errors and covariance scaling before interpreting a partial result or rerunning in a new directory.

## Human and release validation

The original example contains 25 two-study rows and an example correlation of 0.178547759691942. The reference comparison fits it with the supplied correlation, with independence, and on two workers. An independent data set uses GIANT sex- and age-stratified BMI GWAS estimates. Across four public releases, 338 common, allele-aligned markers passed matching, including 13 prespecified BMI markers. The two-study panel compares older men and older women. The four-study panel includes both age strata in both sexes. The nonzero correlation matrices and intentionally masked observations are numerical sensitivity controls. [GIANT data](https://giant-consortium.web.broadinstitute.org/index.php/GIANT_consortium_data_files) · [Source publication](https://doi.org/10.1371/journal.pgen.1005378) · [Input provenance](ORIGINAL-INPUTS.json)

Direct calls through `RE2C.bash` provide the reference results. Nine packaged comparisons reproduced 16,863 printed numeric fields across 1,845 variant fits, including independent refits for each observed-study subset. All 23 diagnostics passed. Positive-semidefinite singular matrices, negative mean correlation, source omission under extreme scale differences, missing dependencies, and the 7-, 8- and 50-study calibrations have separate checks. Aggregate results and reference restoration information are public. Per-marker measurements are retained in the private scientific archive. [Comparison](ORIGINAL-COMPARISON.json) · [Diagnostics](ORIGINAL-DIAGNOSTICS.json) · [Custody](ORIGINAL-RETENTION.json)
