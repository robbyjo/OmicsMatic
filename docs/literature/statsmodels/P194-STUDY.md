# P194. Sex-stratified regression of polygenic score on rare-variant burden

The authors used statsmodels 0.14.6 to fit gene-burden regressions for dichotomous traits in UK Biobank. They analyzed female and male participants separately. The continuous response was the covariate-residualized polygenic risk score (PRS). The predictor was rare predicted loss-of-function allele burden in canonical or GEL PanelApp green genes, with MAF below 0.1%. They tested for a negative slope in cases and a positive slope in controls. Before residualizing, the authors stratified by sex. The remaining covariates were age, age squared, the first 21 genetic principal components and assessment center. They describe using the same model as their REGENIE analysis, which included sequencing tranche after residualization. [Article and Table 2](https://doi.org/10.1016/j.ajhg.2026.05.013)

## Published coefficient checks

Table S8 contains 107 rows per sex. Of 214 entries, 178 have a one-sided p-value. For every one of those 178, the corresponding end of the two-sided 90% interval correctly identifies whether the reported one-sided p-value is below 0.05. Sixteen rows meet that threshold. The sign of the reported slope agrees with the directed p-value in all 177 entries whose rounded p-value differs from 0.5. Female T2D cases for IER3IP1 have a reported p-value of 0.500. The other 36 entries show `0 [0, 0]` and an empty p-value. They remain unavailable for inference. [Table S8](https://pmc-oa-opendata.s3.amazonaws.com/PMC13504349.1/mmc2.xlsx) · [Audit counts](P194-AUDIT.json)

The article reports two exact numerical examples for ANGPTL3 in CAD controls. The male estimate was 0.145 (90% CI 0.0500 to 0.239, one-sided p = 0.00597). The female estimate was −0.00319 (−0.0852 to 0.0788, p = 0.526). All eight printed numbers match Table S8. A separate normal approximation obtained from the rounded interval width differs from the one-sided p-values by at most 0.001411. The original standard errors and residual degrees of freedom are unavailable in this table. [Article](https://doi.org/10.1016/j.ajhg.2026.05.013) · [Original Table S8 export, cells 106–111](https://github.com/lindgrengroup/ukb_misaligned/blob/095e954376f401e47ade8b07a4c82213840fdbc5/python/ukb_misaligned/bmrc-plot_misaligned_enrichment.ipynb)

## Secondary Java regression on the published estimates

We paired complete male and female estimates for individual genes, excluding pooled gene-set rows, and collapsed identical entries repeated in the canonical and GEL sets. Nineteen single-gene keys had an estimable slope in only one sex. For each remaining trait and disease-status stratum, we fitted an intercept-only OLS model to the male slope minus the female slope. Its coefficient is the unweighted mean difference between the published, rounded gene slopes. It serves as an implementation comparison. The underlying cohort is shared across genes and the published slopes have unequal precision. These secondary p-values do not establish sex interactions. [Regression comparison](P194-SECONDARY-OLS.json)

| Stratum | Complete gene pairs | Secondary fit |
| --- | ---: | --- |
| CAD cases | 6 | Compared |
| CAD controls | 3 | Compared |
| Osteoporosis cases | 23 | Compared |
| T2D cases | 34 | Compared |
| T2D controls | 1 | Skipped, zero residual degrees of freedom |

The authors’ notebook reads two prepared sex-stratified results files from their project storage. The public Zenodo record supplies exome-wide results and empirical-null files. Neither source supplies the individual PRS, genotype burden, covariates or sufficient cross-products for the original sex-specific regressions. **Original participant-level fits were skipped.** Repeating them requires approved UK Biobank data and the authors’ preprocessing. [Code repository](https://github.com/lindgrengroup/ukb_misaligned/tree/095e954376f401e47ade8b07a4c82213840fdbc5) · [Zenodo deposit](https://doi.org/10.5281/zenodo.20110184)

## Repeat the public checks

Restore the study workbook from its pinned public reference. The reference receipt lists the exact GCS generation, byte size, SHA-256 and upstream URL for each member. The owner verified a full generation readback and each extracted file. [Reference receipt](P194-P246-REFERENCE.json)

```sh
python3 tools/literature/statsmodels/p194_summaries.py --workbook P194-mmc2.xlsx --out p194
/path/to/statsmodels-0.14.6/bin/python tools/literature/statsmodels/p194_compare_ols.py \
  --jar /path/to/omicsmatic.jar --input p194/paired-model-input.tsv --out p194-comparison
```

Output directories must be new. The comparison records slopes, uncertainty, p-values and fit statistics from the original statsmodels runtime alongside maximum absolute native differences. It requires Java 21 or newer on the executable search path.
