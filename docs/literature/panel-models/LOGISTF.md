# Firth logistic regression with logistf

Use `logistf fit` for a native Java fit. Use `logistf fit-original` for covariance and tests from [R logistf 1.26.1](https://cran.r-project.org/package=logistf). Both commands fit an independent binary response with an intercept and test a selected coefficient. The constrained fit keeps the full design in the Jeffreys penalty.

**Scope.** Five catalog papers used this method. Three released workbooks support numerical checks. The regression comparisons use two additional studies with public genotype counts and a case–control table distributed with R. The five studies’ complete adjusted analyses and earlier logistf versions were outside these comparisons.

## Fit your own data

Supply a tab-separated file, optionally gzip compressed. Each row represents an independent observation. Include both response values, 0 and 1. Use finite numeric columns forming a full-rank design. Encode factors, interactions and score scaling before fitting. Omit the intercept column. Select predictors explicitly to exclude identifiers. For a known offset, use `--offset COLUMN` with a separate column whose coefficient is fixed at one. Expand counts before fitting. A frequency column would otherwise act as a predictor.

```sh
java -jar omicsmatic.jar logistf fit --input design.tsv --response outcome --predictors dosage,age --test dosage --null 0 --confidence 0.95 --out native
java -jar omicsmatic.jar logistf fit-original --input design.tsv --response outcome --predictors dosage,age --test dosage --null 0 --confidence 0.95 --expected-version 1.26.1 --out original
```

Use a new output directory each time. Read `coefficients.tsv` on the log-odds scale, `test.tsv` for full and constrained penalized log likelihoods, likelihood ratio, P and log P, and `profile.tsv` for the requested interval. The original command also writes `covariance.tsv` and `runtime.tsv`.

**Check status before using results.** A missing R runtime or unavailable package skips the original analysis with exit 3 (`SKIP3`). Install logistf 1.26.1 and its dependencies where permitted, or select an accessible R installation using `--rscript`. Otherwise leave that analysis skipped. Exit 2 (`FAIL2`) calls for checking the design, options and diagnostics. Read `analysis-status.json` and any `WARNINGS.md` in the output directory. Resolve the issue before retrying. A native fit can run independently of R.

## How the catalog studies used the method

| Paper | What was fitted | What can be checked publicly |
| --- | --- | --- |
| [P211, 16p11.2 copy number](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568757/) | For each binary trait the authors tested four CNV encodings with logistf 1.26.0, adjusting for age, array, 40 principal components and sex where applicable. They retained the encoding with the smallest P. | Recompute selection from Table S1, check the model labels in S3 and compare the primary disease list to S6. Refitting requires individual UK Biobank data and the original fit settings. |
| [R033, type 2 diabetes](https://pmc.ncbi.nlm.nih.gov/articles/PMC10937372/) | Within each of eight clusters, distinguish index from nearby null variants. Test the cell-type peak indicator conditional on exon and both UTR indicators. The paper gives no package version. | Audit the reported effects and P values in Tables 13–14. Refitting requires the authors’ variant roster, LD exclusions and annotation overlaps. |
| [R038, heritability](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851931/) | Fit clumped variants jointly per chromosome with marginal covariates and the leave-one-chromosome-out predictor. The [reporting summary, p. 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM2_ESM.pdf) specifies 1.26.1. | The joint binary fits require genotypes, outcomes, covariates and predictors for the same people. The live XML changed after cataloging. Its methods paragraph 63 has the same normalized text digest as the archived version. |
| [R039, autism diagnosis](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) | Fit both standardized age-stratified polygenic scores, sex, age and ten principal components to each of three binary outcomes in the Millennium Cohort Study using 1.26.0. | Recalculate the multiplicity adjustment in Table 17. The [authors’ models](https://github.com/vwarrier/autism_agediagnosis/blob/63dd3a760bf5dac48132f16d3e276446f066ed88/MCS/MCS_devmilestones_autism.R#L99-L104) require individual scores, outcomes and covariates. |
| [R040, gene–environment interactions](https://pmc.ncbi.nlm.nih.gov/articles/PMC12999510/) | Refit binary-trait hits at P < 5 × 10⁻⁸ with Firth regression. The [reporting summary, p. 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM2_ESM.pdf) lists 1.24. | [Select interactions in Java](../logistf/SELECTION.md) with backward elimination and conditional likelihood-ratio tests. The [workbook check](../logistf/R040-RESULTS.json) covers 100 ranked discovery sets. Repeating the original screen and fits requires authorized study data. |

## Reproduce the comparisons

Use Python 3.11 or newer with assertions enabled, Java 21 and `Rscript` on PATH with `logistf` 1.26.1 and `jsonlite` available to `Rscript --vanilla`. Save these five files in a directory called `sources` using the filenames shown. The runner verifies their SHA-256 digests before analysis.

| Save as | Source |
| --- | --- |
| `P211.xlsx` | [AJHG Tables S1, S3 and S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568757.1/mmc2.xlsx) |
| `R033.xlsx` | [Nature Tables 13 and 14](https://pmc-oa-opendata.s3.amazonaws.com/PMC10937372.1/41586_2024_7019_MOESM3_ESM.xlsx) |
| `R039.xlsx` | [Nature Table 17](https://pmc-oa-opendata.s3.amazonaws.com/PMC12571882.1/41586_2025_9542_MOESM3_ESM.xlsx) |
| `PMC3472993.1.xml` | [India, Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC3472993.1/PMC3472993.1.xml) |
| `PMC3866940.1.xml` | [Spain, Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC3866940.1/PMC3866940.1.xml) |

From the repository root, run the [comparison script](../../../tools/literature/panel_models/logistf_check.py) with a fresh output path.

```sh
python3 -B tools/literature/panel_models/logistf_check.py --jar omicsmatic.jar --sources sources --out checked
```

A successful run writes `checked/comparison.json` with the JAR digest, design hashes, workbook counts, maximum absolute differences and direct R checks. A missing prerequisite exits 3. A changed source digest, invalid fit or failed comparison exits 2.

### Workbook results

- **P211.** Table S1 reports four models for each of 60 binary traits, yielding 240 estimates. The minimum P selected 8 mirror, 10 U-shaped, 35 deletion-only and 7 duplication-only models. The 16 traits passing 0.05/117 match the S6 roster. At 0.05/468, 14 remained. The two lost were `T1D` and `depression`. All 58 exact trait-name matches agreed with S3. The check leaves S1’s `bilirubin_disease` and `mineral` and S3’s `bilirubin_disorder` and `mineral_disorder` unmatched.
- **R033.** Of 1,776 complete pairs in Table 13, 33 passed P < 0.00023. Of 824 complete pairs in Table 14, 30 passed P < 0.00047. Another 24 Table 14 cells lacked P values and were excluded.
- **R039.** Benjamini–Yekutieli adjustment across the six published P values agreed within 3.46 × 10⁻⁷ of the reported adjusted values.

### Regression controls

The runner expands published FTO genotype counts into binary rows. It tests rs9939609 in India (2,995 observations) and Spain (531) using additive dosage and two genotype indicators relative to TT. A separate Spanish rs12445162 comparison (534) contrasts AA with GG/GA. These seven contrasts are unadjusted. The tables cannot recover age and sex. The Spanish rs9939609 allele frequencies computed from counts differ from the printed frequencies, so the fit uses the integer counts.

Each design is fitted directly in R and checked independently by maximizing the grouped binomial likelihood with the Jeffreys penalty. The runner compares both CLI operations with the reference fits at absolute tolerance 10⁻⁵. The largest observed native coefficient difference was below 4.47 × 10⁻⁹. For the original adapter, a separate check covered 112 fields including all 48 covariance entries at tolerance 10⁻⁸.

**Standard errors differ by design.** In the sparse rs12445162 comparison, two controls and zero cases carried AA. The fitted log odds ratio was −1.80518. Java uses inverse ordinary Fisher information at the penalized estimate (SE 1.89937). The original package uses its fitted covariance (SE 1.55164), which agreed with the independent leverage-augmented calculation. Compare each standard error with its own estimator.

The [R case–control data](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/esoph.html) supply 975 observations for three additional original-adapter checks, including a fixed offset with a nonzero null and an intercept test. Two original P values rounded to zero. Their log upper tails remained finite in `test.tsv`.
