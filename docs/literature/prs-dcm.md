# Test dilated cardiomyopathy polygenic scores

Use `prs-validation dcm` to evaluate two raw score sums in an authorized cohort. The native Java workflow follows the validation design in [P088, Nature Genetics](https://doi.org/10.1038/s41588-024-01975-5). PRS-CS infers weights and [PLINK 2 scoring](plink-score2.md) applies weights upstream. Start here with the resulting sums.

**Check discovery overlap and allele alignment first.** The column names declare which models you used. The program cannot authenticate the weights, reference build or participants. Keep individual records and small-cell results private. These examples use simulated data. No All of Us or Amsterdam participant records are distributed.

## Prepare one tab-separated cohort

Use case-sensitive headers. Supply unique `FID` and `IID` pairs (FID may be 0), genetic `sex` (F or M), `ancestry` (EUR, AFR, AMR, OTHER or NA), and ten numeric columns `PC1` through `PC10`. Use 1 for cases and 0 for controls in `outcome`. Encode rare variant `carrier` status as 1 for positive and 0 for negative. Use NA for unknown outcome or unknown carrier status. Establish eligibility, phenotype and carrier definitions before running.

| Cohort | Required raw GWAS sum | Required raw MTAG sum | Study design |
| --- | --- | --- | --- |
| aou | PGS004946 | PGS004947 | All of Us, nonischemic dilated cardiomyopathy. Include numeric age in years. Exclude Mass General Brigham from discovery. |
| aumc | PGS004950 | PGS004951 | Amsterdam UMC, dilated cardiomyopathy. Exclude Amsterdam from discovery. Age is unused. |

Put both named score columns in the cohort file, or omit both and supply separate `--gwas` and `--mtag` tables. Each table needs literal `FID`, `IID` and exactly one of `SCORE1_SUM` or `BETA_SUM`. If there is a `status` column, every row must say SCORED. Adapt #FID or IID-only exports using the verified cohort mapping first. Each table must contain exactly the cohort's keys once each, in any order.

## Reproduce the software checks

Use Python 3.11 or later with openpyxl, a JAR built from this revision, Java 17 or later and Rscript with base R. The verifier downloads and checks the [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/) and [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631763.1/41588_2024_1975_MOESM4_ESM.xlsx). For offline use add `--refs DIR` containing P088.xml and P088.xlsx matching the [pinned sources and registry records](../../tools/literature/prs-dcm/references.json). Only the comparison requires Python and R. Use fresh output paths.

```sh
python -B tools/literature/prs-dcm/verify.py --jar omicsmatic.jar --examples data --out comparison.json
java -jar omicsmatic.jar prs-validation dcm --cohort aou --input data/aou.tsv --standardize sample --tertiles pooled --tertile-score mtag --carrier-adjustment covariates --out pooled
java -jar omicsmatic.jar prs-validation dcm --cohort aou --input data/cohort.tsv --gwas data/gwas.tsv --mtag data/mtag.tsv --standardize population --tertiles within --tertile-score gwas --carrier-adjustment none --out within
java -jar omicsmatic.jar prs-validation dcm --cohort aumc --input data/aumc.tsv --standardize sample --out amsterdam
```

## Read the outputs

**Read WARNINGS.md and exclusions.tsv even on success.** Exit 3 (SKIP3) means restore missing files or supply eligible cases and controls. For exit 2 (FAIL2), check headers, key coverage, model settings, constant scores and whether any subgroup is estimable. Correct the cause and retry with a new output directory. If only some fits fail, the other fits remain available. Never count an omitted fit as a null association.

1. The program regresses each sum on an intercept and ten PCs in the full input cohort, including rows with missing outcomes. It centers the residuals and divides by the sample (n−1) or population (n) standard deviation before selecting groups. Make this choice explicit. Rows with missing outcomes stop here.
2. **associations.tsv** gives unpenalized logistic estimates per residual score SD, two-sided Wald P values and odds ratios with limits computed using ±1.96 SE. Adjust for PC1–10 and sex, omitting sex in sex-specific analyses. All of Us adds age and age squared. Its eight primary tests cover both scores in the full, EUR, AFR and AMR groups (cutoff 0.05/8). Amsterdam uses ten primary tests in the full, EUR, non-European, male and female groups (0.05/10). The twelve additional Amsterdam fits cover European sex groups and carrier-defined case subsets overall and in Europeans. Both case subsets use all corresponding controls. The additional fits have no primary decision.
3. **discrimination.tsv** evaluates the standardized score and the fitted logistic probabilities in the same participants. Higher values predict cases. AUC counts ties as half and uses a DeLong interval. Precision–recall calculations group tied scores, start at recall 0 and precision 1, and report both trapezoidal area and average precision. Apparent fitted performance can be optimistic. The paper does not resolve all interpolation choices.
4. **carrier.tsv** is optional for All of Us. Supply all three tertile options together. Type 7 quantiles use participants with known outcome and carrier status, either pooled or recalculated in each group (all and EUR). Values equal to a cut enter the lower interval. Choose the GWAS or MTAG score and whether to adjust for the usual covariates. Each contrast uses noncarriers in tertile 1 or 2 as the reference. **case-only.tsv** regresses the Amsterdam MTAG score on carrier status, sex and PC1–10 among cases with known status, overall and in Europeans.

## Evidence and unresolved discrepancies

[Supplementary Tables 31 and 32](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/#associated-data) support 28 checks of exp(beta) and Wald P values and 40 Amsterdam odds limits within reported rounding. The verifier range-checks reported discrimination measures. It also compares 1,232 numerical values from synthetic examples against independent R fits. These checks do not recover the original predictions, estimation choices or joint rare-variant estimates.

**Keep the Amsterdam model attribution open.** ST32 cell A17 names GWAS while E19–E28 name MTAG. Using the block headings, the European odds ratios 1.703804 and 1.919171 differ from 1.71 and 1.93 in the [PGS Catalog](https://www.pgscatalog.org/publication/PGP000672/), despite matching sample counts. Both All of Us European estimates agree to two decimals. The Amsterdam Methods specify a non-European analysis that lacks a separate ST32 row. Extended Data Fig. 8 points to ST32 for All of Us, whose results appear in ST31. Keep the source labels and values when comparing analyses.
