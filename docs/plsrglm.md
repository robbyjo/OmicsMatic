# Model a binary outcome with correlated polygenic scores

[Study R037](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) used partial least squares for hospital-use contrasts. Build the desired case and control groups first. For example, model high versus low visit counts separately from length of stay. Document the percentile cutoffs and handling of participants without hospitalizations. This command expects a prepared binary outcome. It does not construct matched groups.

## Run

Use R with [plsRglm](https://cran.r-project.org/package=plsRglm) **1.7.1** and its dependencies. Where installation is allowed, use an isolated R library, install that release from CRAN or its archive and check `packageVersion("plsRglm")` in the same library. The comparison used R 4.6.1. Supply the Rscript executable. Omit `--library` when the default R library already contains that version.

```sh
java -jar omicsmatic-0.4.1.jar plsrglm \
  --input scores.tsv --covariates covariates.tsv --max-components 6 \
  --rscript /path/to/Rscript --library /path/to/R-library --out hospital-use
```

- The first two score columns are `id` and `outcome` (0 or 1). Include both groups and follow with complete numeric score columns.
- The covariate file starts with `id` followed by complete numeric adjustment columns. Use indicator variables for categories and omit the intercept. Keep score and covariate names distinct.
- Both files are tab-separated and have the same unique IDs. Rows are aligned by ID in score-file order. Choose a positive component limit within the rank of the score matrix and leave residual degrees of freedom. The default timeout is 900 seconds.

## Interpret the output

The adapter fits a scaled logistic partial least squares model (`pls-glm-logistic`) on the scores. The first minimum of the package AIC path in `aic.tsv` selects zero through the requested maximum components. `components.tsv` contains the full path of sample scores. Only the selected prefix enters the adjusted model. `versions.txt` records the runtime.

In `results.tsv`, the null model contains the adjustment variables. The full model adds the selected components. The likelihood ratio LR is twice the log-likelihood difference. Partial Cox–Snell R² is `1 − exp(−LR / n)`. With zero components, both models coincide and LR and R² are zero, with P set to one.

**Use these summaries descriptively.** The same outcomes guide component extraction and selection. The nominal chi-square P value does not account for that selection. Evaluate predictive performance on independent samples. The [authors’ related performance code](https://github.com/TPMI-Taiwan/tpmi/blob/4095899922ba9a49e1bf6727b55b6558a6ebac51/5.3-Performance/calc_r2.R) provides context. The adjustment comparison and R² above are explicit choices here. The exact hospital-use script was unavailable.

**SKIP3** means the executable, library or package is unavailable. Restore the named dependency where permitted. Otherwise keep the run skipped. **FAIL2** means the inputs or model failed validation. Check ID sets, constant columns, rank, separation and convergence. Resolve the reported cause before retrying in a new directory.

## Verify against R

```sh
python -B docs/literature/plsrglm/check.py build/cli/omicsmatic-0.4.1.jar /path/to/Rscript /path/to/R-library
```

Use Python 3.10 or newer and Java on PATH. The [checker](literature/plsrglm/check.py) runs [independent R fits](literature/plsrglm/verify.R) at each component count on four synthetic panels of 420 observations with shuffled covariates. It compares the full AIC paths, component scores, adjusted likelihoods, nominal P values and R². It also tests zero selected components, duplicate IDs, a constant score and a missing library. See the [comparison](literature/plsrglm/comparison.json). No participant data are needed.
