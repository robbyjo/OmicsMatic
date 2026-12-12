# P246. Logistic directions in the CASR phenome-wide study

The authors used statsmodels 0.14.1 logistic regression to estimate the direction of association between each UK Biobank diagnosis phenotype and total alternate alleles carried across 13 selected CASR variants. They adjusted for age, sex and the first ten genetic principal components in the White British cohort. They used SKAT-O in R for the variant-set association test. Figure S6 plots the SKAT-O p-values. Its dashed thresholds are 10⁻⁵ and 5 × 10⁻⁸. The adjusted logistic slopes and p-values are separately available in Table S16. [Article](https://doi.org/10.1016/j.ajhg.2025.06.013) · [Supplemental methods, pp. 24–25 and Figure S6, p. 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC12414667.1/mmc1.pdf)

## Public result comparison

The paper describes screening 1,518 phenotypes. Tables S15 and S16 both contain 1,020 unique phecodes. All 1,020 join by phecode and phenotype label. The difference of 498 is retained as a reporting gap. The supplementary results do not explain each absent phenotype. Of the reported logistic slopes, 333 are positive and 687 negative. Three logistic p-values are below 0.05. All 22 phecodes with SKAT-O p < 10⁻⁵ have positive logistic slopes, including the 14 below 5 × 10⁻⁸. [Published supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12414667.1/mmc2.xlsx) · [Audit counts and unrounded results](P246-AUDIT.json)

| Example from the article | Reported logistic slope | Logistic p | SKAT-O p |
| --- | ---: | ---: | ---: |
| Abnormal reflex | 0.228 | 0.972 | 3.94 × 10⁻²⁷ |
| Other cardiac conduction disorders | 0.636 | 0.845 | 1.48 × 10⁻¹⁸ |
| Rickets or osteomalacia | 0.0887 | 0.979 | 7.34 × 10⁻¹⁰ |
| Hereditary disturbances in tooth structure | 0.184 | 0.972 | 6.26 × 10⁻¹⁷ |

The four SKAT-O p-values reproduce the article’s printed values to three significant figures. The logistic slopes identify the direction for those same four phecodes. Table S16 supplies neither the participant-level carrier and covariate matrix nor the underlying diagnosis vectors. **Original adjusted logistic fits were skipped.** Repeating them requires access to the approved UK Biobank cohort, phenotype definitions, sample exclusions, selected variants and covariates. The public checks use only the two aggregate results worksheets. [Article](https://doi.org/10.1016/j.ajhg.2025.06.013) · [Original supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12414667.1/mmc2.xlsx)

## Repeat the public comparison

The reference receipt records the workbook’s direct source, complete SHA-256 and verified GCS generation. The script writes an aggregate-only audit and a per-phecode comparison into a new directory. [Reference receipt](P194-P246-REFERENCE.json)

```sh
python3 tools/literature/statsmodels/p246_summaries.py --workbook P246-mmc2.xlsx --out p246
```
