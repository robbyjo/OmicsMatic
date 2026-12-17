# PUMICE quantitative expression prediction

[P221, the TOPMed MESA multi-ancestry transcriptome study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13078710/) compared PUMICE against other gene expression predictors. This command covers PUMICE with prepared candidate regions and binary epigenomic overlap. It excludes PUMICE-FM, PUMICE+, original coordinate mapping, genotype QC, annotation generation, TWAS and training on MESA participants.

## Prepare and run

Use tab-separated tables with headers and consistent effect alleles, genome build and sample order. Apply your own study eligibility criteria and covariate adjustment first. Use letters, numbers, dots, colons, plus signs, underscores or hyphens in gene, region, type and SNP identifiers. Reserve `NA` for missing values.

- `X.tsv` starts with `snp` and `overlap`, followed by unique sample names. Supply unique SNP rows with binary epigenomic overlap (0 or 1) and allele dosages in [0, 2] or literal `NA`.
- `Y.tsv` starts with `gene_id` followed by the same samples. Give one row of finite, nonconstant adjusted expression. Use at least four observations per fold and preserve variation across folds.
- `regions.tsv` contains `type`, `region`, `snp_list`. Each row is one candidate with a unique type and region pair, such as `loop`, `regionA`, `v1;v2;v3`. Enter at least two distinct SNPs and include at least one with overlap 0 so that the zero-penalty candidate has a penalized SNP. Preserve the source region order for ties.
- For standalone selection, concatenate upstream `result_cv_*.txt` tables in source filename order with one header. Include `gene_id`, `type`, `region`, `penalty` (1 to 7) and `cvm_v` (validation MSE).

```sh
java -jar omicsmatic.jar pumice select --cv combined.tsv --out selected
java -jar omicsmatic.jar pumice fit --dosages X.tsv --expression Y.tsv --sets regions.tsv \
  --rscript /path/to/Rscript --source /path/to/Model_training --out fit
java -jar omicsmatic.jar pumice predict --dosages aligned.tsv --weights fit/weights.tsv --out predicted
```

Only fit needs R. Supply the two raw [nested CV](https://raw.githubusercontent.com/ckhunsr1/PUMICE/a9cf13b46093d9cb93d50e95e380ed76ab9893d4/Model_training/PUMICE.nested_cv.R) and [weight estimation](https://raw.githubusercontent.com/ckhunsr1/PUMICE/a9cf13b46093d9cb93d50e95e380ed76ab9893d4/Model_training/PUMICE.compute_weights.R) scripts in the same directory with original names and line endings. OmicsMatic checks their SHA-256 digests and reads selected unmodified code blocks. The scripts and data remain external. Use a private R library with caret, dplyr, tibble and glmnet. The comparison used R 4.6.1 with caret 7.1-0, dplyr 1.2.1, tibble 3.3.1 and glmnet 5.2. R reported three packages built under 4.6.2. Restore compatible builds if loading fails.

Training uses seed 123 and five folds by default (`--folds`, minimum 3). The authors' nested validation evaluates seven penalty levels from 0 through 1 in sixths for annotated SNPs and 1 for the others. The Gaussian elastic net uses alpha 0.5. The first minimum validation error determines the region and penalty, then the original final-stage routine chooses lambda using held-out error. See `cv.tsv`, `selected.tsv` and `lambda.tsv`. The Java selector omits missing penalty or error entries with a warning.

The fitted `weights.tsv` includes the training means, sample standard deviations, standardized coefficients and baseline (mean expression plus fitted intercept). Java computes each prediction by adding the weighted standardized dosages to this baseline. A missing dosage contributes zero after centering. Entire missing model SNPs fail. Verify allele alignment externally. The authors' sparse coefficient table alone lacks the required centering and scaling. The fit's `predictions.tsv` contains in-sample fitted values. Use the validation table to evaluate out-of-sample performance.

**SKIP3** means a required file, Rscript or package is unavailable. Restore it before retrying in a fresh output directory. **FAIL2** means the input, source digest or model fit failed. Check the console, `analysis-status.json` and `WARNINGS.md`. On success inspect `fit.log` and any `warnings.txt` for upstream model warnings and mean-prediction fallbacks. A constant predictor has no discriminatory information.

## Offline verification

In addition to the scripts, put the authors' [nested validation example](https://raw.githubusercontent.com/ckhunsr1/PUMICE/a9cf13b46093d9cb93d50e95e380ed76ab9893d4/examples/example_output_nestedcv.zip) and [weight example](https://raw.githubusercontent.com/ckhunsr1/PUMICE/a9cf13b46093d9cb93d50e95e380ed76ab9893d4/examples/example_output_weights.zip) in the verifier source directory as `nestedcv.zip` and `weights.zip`. The verifier checks all four file hashes before running.

```sh
python docs/literature/pumice/verify.py --java /path/to/java --jar omicsmatic.jar \
  --source /path/to/inputs --rscript /path/to/Rscript --work NEW --receipt receipt.json
```

Java and the original R selector agreed on 622 of 622 genes across 29,372 validation records from 60 upstream files. **Historical discrepancy**. Only 618 selections matched the separately archived `total_cv.txt`. The four archived choices with higher validation error were ENSG00000079974, ENSG00000099995, ENSG00000100033 and ENSG00000100036. The verifier records these differences and checks the source-based winners separately.

On 60 synthetic samples, two regions and 14 models, a separate R run evaluated each region independently. The checked validation statistics, lambda errors and coefficients matched, and maximum absolute prediction error was below 9e-15. The verifier also checks standalone prediction, missing-source skip and malformed-dosage failure. These tests establish a bounded model comparison and leave the historical archive differences unresolved.
