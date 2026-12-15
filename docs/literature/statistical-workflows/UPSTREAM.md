# Upstream comparisons for six R workflows

The comparison program runs the packaged command and a separate program that calls the original R functions. It checks keyed numerical tables, missing values, identifiers and, for heatmaps, displayed row and column order. A different R executable or library can be selected for each release.

| Workflow | Original releases | Input and comparison |
| --- | --- | --- |
| metafor | 3.4-0, 4.6-0 | Fit fixed-effect, DerSimonian–Laird and restricted maximum-likelihood models with `rma.uni`. Compare pooled coefficients, uncertainty, heterogeneity and all 15 weights for the P019 BIN1 estimates. |
| qvalue | 2.30.0, 2.34.0, 2.46.0 | Run the default smoother and a fixed lambda of 0.85 on 11,967 epithelial gene-level p-values from R043. Compare pi0, pi1, q-values, local FDR and calls at 5%. |
| pheatmap | 1.0.12 | Draw P167's 19-by-7 B-cell lymphoma neighborhood table. Compare 133 displayed values and colors, both clustered axes, and the presence of the graphic. |
| ComplexHeatmap | 2.2.0, 2.6.2, 2.18.0 | Draw a panel of 128 uniformly spaced peaks from P044's 17,006-peak fetal liver matrix, retaining all six replicates, the prescribed axes, custom colors and the condition annotation. Check 768 displayed values and both ordered axes. |
| MAST | 1.21.3 | Fit a two-group hurdle model with `zlm` and a likelihood-ratio test to 75 measured genes across 14,084 germ cells from three normal human testes. Compare 225 continuous, discrete and hurdle tests plus 300 coefficient and standard-error records. |
| lme4 and lmerTest | 1.1-35.5 and 3.2-1 | Fit Gaussian, binomial, Poisson and negative-binomial mixed models to public human data supplied by R packages. Compare fixed and random effects, variance components and individual fitted values/residuals. Additional comparisons cover Satterthwaite tests, single-model sequential ANOVA and count-model Wald tests and dispersion. |

**Interpretation.** P019 reports metafor 4.6-0. Its 14 cell-type estimates and one bulk estimate can be correlated. Fitting them together exercises the software and does not establish an independent-cohort pooled effect. R043's released epithelial results agree with the fixed-lambda discovery calculation. The paper reports qvalue 2.34.0 in its replication methods. Other tested editions provide cross-release comparisons. [P019 study](https://doi.org/10.1038/s41586-026-10836-6) · [R043 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13441992/) · [R043 released statistical families](https://www.ebi.ac.uk/biostudies/studies/S-BSST2922)

The P167 check uses the released neighborhood table and the original pheatmap defaults. The P044 check tests a fixed display order, an annotation and sampled peak values. It does not establish pixel identity of the published figures or benchmark all clustering and color interpolation choices. The MAST input is a prepared expression assay for a defined spermatid-versus-other-germ-cell comparison. This fixed-effects test covers a subset of the published study. [P167 study](https://doi.org/10.1038/s41588-025-02353-5) · [P044 study](https://doi.org/10.1038/s41586-024-08307-x) · [R031 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179423/) · [GSE153947](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153947)

The Gaussian model uses 180 repeated measurements from 18 participants in `lme4::sleepstudy`. The binomial model uses 4,526 observations reconstructed from the six departments of `datasets::UCBAdmissions`. The count models use 295 observations from 59 people in `MASS::epil`. Each participant contributes an eight-week baseline and four two-week measurements. Both count models fit an exposure offset and participant intercept. The reported comparisons test software behavior and do not provide clinical estimates for either study. P117 instead offsets its smoothed single-cell counts by the logarithm of the total sample cell count plus its number of clusters. P104 models expression with a pseudotime-by-genotype term and donor random intercept. P036 does not identify the ANOVA variant. The Gaussian test here uses the sequential table from `stats::anova(lme4::lmer(...))`. [Original lme4 documentation](https://lme4.github.io/lme4/reference/lmer.html) · [MASS seizure-trial table](https://stat.ethz.ch/R-manual/R-devel/library/MASS/html/epil.html)

## Measured agreement

The public stock package and the cumulative package passed all 11 release comparisons, producing the same per-field agreement statistics.

- P019's REML sensitivity fit yielded a pooled value of 0.0093991440 and a standard error of 0.0030052489. The native and direct R estimates differed by less than 7 × 10⁻¹⁸.
- For R043, the fixed-lambda calculation reproduced the 11,967 deposited q-values and called 1,008 discoveries. The default smoother called 1,014. Under 2.34.0, the native default local FDR differed from direct R by at most 2 × 10⁻¹³.
- Both heatmap commands retained every tested display value and axis position. All 133 P167 tile colors matched the direct pheatmap result.
- Across 225 MAST likelihood-ratio rows, the largest absolute chi-squared difference was 5.01 × 10⁻¹². Across 300 coefficient rows, the largest absolute estimate difference was 4.89 × 10⁻¹⁵.
- The original-library Poisson and negative-binomial fixed-effect and Wald tables matched direct R at printed precision. The negative-binomial dispersion was 6.78283767865 and differed by less than 9 × 10⁻¹⁶. Both rows of the Gaussian sequential ANOVA table matched exactly. The native Gaussian Satterthwaite degrees of freedom differed by at most 7.04 × 10⁻⁶. For the grouped binomial example, the largest native standard-error and Wald-statistic differences were 0.000504 and 0.00168 respectively.

Per-release outputs and measured differences appear in [the comparison results](UPSTREAM-VALIDATION.json).

## Reproduce the comparisons

Install the release(s) of interest in separate R environments. In [the example configuration](../../../tools/literature/statistical_workflows/runtime-example.json), retain one entry per installed release. Set `rscript` to the executable for that environment and optionally set `library` to its R package library directory. Use a fresh output directory for each command.

```sh
CHECK=tools/literature/statistical_workflows
python3 "$CHECK/prepare_inputs.py" --demo --out demo-input
python3 "$CHECK/compare.py" --jar /path/to/omicsmatic.jar \
  --inputs demo-input --runtimes /path/to/runtimes.json --jobs 2 --out comparison
```

The demo generates a small seeded input for each of the first five families. The mixed-model control reads three datasets distributed with R packages. The measured panels require separately held research archives, which are excluded from the public source tree. If they are unavailable, use the demo and record the measured comparison as skipped. To compare the research panels, pass `--archives /path/to/reference-archives` instead of `--demo` to the input preparation program. Its restore function lists the archive names, member paths and expected source checksums. For a single release pass, for example, `--only qvalue-2.34.0`. The driver normally computes the original R reference for each selected release. To compare two JARs against the same reference, `--oracle` accepts previously generated direct results for the same inputs and versions, organized by configuration key. The output `comparison.json` includes the JAR and input SHA-256s, per-field absolute differences, matched missingness and failures. A failing comparison returns exit 2. The application commands separately report missing runtime prerequisites as a skipped analysis.

The comparison drivers are [prepare_inputs.py](../../../tools/literature/statistical_workflows/prepare_inputs.py), [direct.R](../../../tools/literature/statistical_workflows/direct.R) and [compare.py](../../../tools/literature/statistical_workflows/compare.py).
