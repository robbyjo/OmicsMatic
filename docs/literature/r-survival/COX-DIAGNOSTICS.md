# Cox proportional-hazards diagnostics and named contrasts

The R018 authors tested proportional hazards with `survival::cox.zph(cox_fit)` and used one two-sided `multcomp::glht` hypothesis per model. Their examples include a mutation-class coefficient against zero and the difference between the PMK and BK coefficients. The original adapter keeps the factor in the formula, so the PH test can assess all levels of that factor together. P216 reported time interactions for age and smoking, a separately available Cox model specification. [Survival study catalog](PUBLIC-STUDY-USES.md)

## Run the original functions

```sh
java -jar omicsmatic.jar r-survival coxph-original \
  --input patients.tsv --time time --event event --covariates class,age,TMB,type,FGA \
  --factors class,type --reference-levels class=WT --ties efron \
  --ph-test true --contrasts hypotheses.tsv --multcomp-version 1.4-26 \
  --rscript /path/to/Rscript --expected-version 3.7-0 --out cox-results
```

Use the exact coefficient names from `coefficients.tsv` when writing a contrast. For a model in which `classPMK` and `classBK` are both fitted, the following tab-separated weights test their difference.

```text
contrast	term	weight
PMK_vs_BK	classPMK	1
PMK_vs_BK	classBK	-1
```

Each name groups one separate hypothesis. The estimate is the weighted sum of the log-hazard coefficients. `contrasts.tsv` reports that estimate, hazard ratio, log-scale standard error, test statistic, two-sided P value and confidence bounds on the hazard-ratio scale. To test a coefficient against the reference class, supply one row with weight 1. The `multcomp` requirement applies only when contrasts are requested. [Original glht documentation](https://search.r-project.org/CRAN/refmans/multcomp/html/glht.html)

With `--ph-test true`, `ph-test.tsv` gives the chi-square statistic, degrees of freedom and P value for each formula term and the GLOBAL test. `ph-residuals.tsv` gives the event index, observed event time, transformed time, stratum, term and scaled Schoenfeld residual. A four-level factor yields a joint three-degree test, while three separately supplied dummy columns yield three separate tests. The adapter calls the upstream defaults for Kaplan–Meier-transformed time, grouped terms and the global test. [Original cox.zph documentation](https://search.r-project.org/CRAN/refmans/survival/html/cox.zph.html)

## Prerequisites and warnings

**Exit 3 means the analysis was skipped.** Select an `Rscript` that has `survival`, `jsonlite` and, for named contrasts, the requested `multcomp` edition. Check the installed editions with `Rscript -e 'packageDescription("survival")$Version; packageDescription("multcomp")$Version'`. A version mismatch gives an actionable warning.

**Exit 2 means the analysis failed.** Check the coefficient names and weights, and use distinct nonzero hypotheses. `cox.zph` does not support a model containing `tt()` time interactions. Run the PH diagnostic on its corresponding time-fixed model when that model answers the intended question. A failed or skipped call publishes no scientific tables. Choose a fresh output directory for each attempt.

## Independent comparison

The portable check fits the model independently with `coxph`, calls `cox.zph`, and calls `glht`, `summary` and `confint` for each hypothesis. It checks every PH statistic, event-time coordinate, stratum, residual, contrast estimate, standard error, test statistic, P value and confidence limit. The public Veterans’ Administration lung trial is included in the survival package. [Comparison script](../../../tools/literature/check_cox_diagnostics.R) · [Trial data dictionary](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/veteran.html)

```sh
R=/path/to/versioned/Rscript
"$R" --vanilla tools/literature/check_cox_diagnostics.R VETERAN - omicsmatic.jar "$R" new-va-check
```


Under survival 3.2-3, 3.3-1, 3.4-0, 3.5-7 and 3.7-0 with multcomp 1.4-26, each executable matched the original VA results for 137 participants and 128 deaths. The three formula terms produced 384 event-by-term residuals. Cell type yielded a three-degree test (χ² 11.75644, P = 0.00826583). The overall five-degree test gave χ² 26.60596 and P = 0.0000680568. The contrasts compared adenocarcinoma with small-cell disease, a 10-point difference in performance score and a five-year age difference.

For P117, two previously reconstructed study panels supplied a second check of the one-factor model. The TCGA adrenocortical carcinoma panel had 79 participants and 28 deaths. The neuroblastoma SOX10 quartile tails included 82 of the 163 eligible patients and 22 events. These Cox fits are sensitivity analyses of the measured expression groups. The study workflow used Kaplan–Meier and log-rank methods. Both executables agreed with direct R under the paper’s survival 3.4-0 and under 3.7-0. The largest absolute discrepancy across all 18 comparisons was below 5 × 10⁻¹⁴. [Aggregate comparison results](COX-DIAGNOSTICS-VALIDATION.json) · [Study methods and data](PUBLIC-STUDY-USES.md)
