# PEACOK for telomere and copy-number association studies

Use `java -jar omicsmatic.jar peacok --help` to list the seven operations. The Java commands read prepared data or published summaries. Two commands run the authors’ [PEACOK 1.0.7 R package](https://doi.org/10.5281/zenodo.7097303). Keep all participant-level inputs and results in an authorized environment.

**Check the version before running.** The [telomere study, R003](https://doi.org/10.1038/s41588-024-01884-7) reports 1.0.7 for its PheWAS and ExWAS framework and 1.1.3 for gene collapsing. There is no verified 1.1.3 runtime here. The [copy-number study, R041](https://doi.org/10.1038/s41586-025-10087-x) uses PEACOK for phenotype processing and association testing. Its [reporting summary, first page](https://pmc-oa-opendata.s3.amazonaws.com/PMC13083251.1/41586_2025_10087_MOESM2_ESM.pdf#page=1) names 1.0.7.

**SKIP3** means an input or the requested runtime is unavailable. Restore the named file or install the package if permitted. Leave the analysis skipped when installation is prohibited. **FAIL2** indicates invalid data or an execution failure. Inspect `WARNINGS.md` and the diagnostic, fix the reported issue and retry in a fresh directory. Check model-specific statuses even after a successful exit.

## R003 association tests and gene selection

The study tested variants under genotypic, dominant and recessive models. It also tested 18,930 genes in ten rare-variant burden models, separately by ancestry. Prepare one row per unique `sample` with numeric covariates and columns for the desired genetic model. The example uses telomere PC1 as the outcome. Apply the intended sample exclusions and encode site indicators and gene-model qualifications upstream.

```sh
java -jar omicsmatic.jar peacok quantitative --input cohort.tsv.gz --phenotype telomere_pc1 \
  --genotypes geneA_PTV,geneB_PTV --covariates age,sex_male,age2,pc1,pc2,pc3,pc4,site2 \
  --stratum ancestry --out quantitative
java -jar omicsmatic.jar peacok select-burdens --input "ST10 Collapsing.tsv" --coverage hits-only --out models
```

- `quantitative` fits one linear regression per genotype, retaining the supplied dosage and counting positive exposures as carriers. Use `n_fit` for the complete regression denominator. Carrier and median reports precede exclusion of missing covariates. Empty fields, `NA` and `.` indicate missing values. Inspect alias and residual-degree statuses before using the coefficient, SE, Student-t interval and P value. Use the optional `--min-carriers` filter only for an appropriate analysis stage.
- `select-burdens` reads [Table 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11387196.1/41588_2024_1884_MOESM4_ESM.xlsx). The Methods select non-somatic PC1 hits at P ≤ 10⁻⁸ with PC2 P > 10⁻⁸. The hits-only file contains 121 PC1 and two PC2 records. Eleven PC1 records are somatic and one has significant matched PC2. The other 109 lack a measured PC2 P in this file. Treat their eligibility as provisional. `--coverage complete` fails on the incomplete table. `models.tsv` retains the decisions and `best.tsv` includes tied minima.
- `released-best.tsv` and `figure2-reconstruction.tsv` implement the [released selection and plotting rules](https://zenodo.org/records/12783938). Rechecking the authors’ R expressions gave the same 26 gene–phenotype combinations and 21 plotted genes. The article text reports 20. The [Figure 2b PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11387196.1/PMC11387196.1.pdf#page=4) has all 21 labels in that order, but only 15 effects agree within 0.005. For STN1 we read approximately 0.418 from the plot and 0.265 from the selected workbook row. The historical plot input is missing. Independently filtering Table 7 recovered 62 PC1 germline variants in 19 genes.

## R041 phenotype definitions and binary associations

```sh
java -jar omicsmatic.jar peacok annotate-codes --input datacode-19.tsv --out codes
java -jar omicsmatic.jar peacok phenotype-index --input S1_phenotypes.tsv \
  --counts S14_binary_CNV_gene_level.tsv --out indexed
java -jar omicsmatic.jar peacok fisher --counts carrier-counts.tsv --out tests
```

`annotate-codes` preserves dictionary order and identifies each tree node’s level, root ID and meaning. Verify the original encoding. For the 41065 release, dictionary 497 requires `--encoding ISO-8859-1`. Correct missing parents and cycles in your input before retrying.

`phenotype-index` reads [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13083251.1/41586_2025_10087_MOESM3_ESM.xlsx). It preserves 13,336 binary and 1,911 quantitative definitions in `phenotypes.tsv`, flagging eight literal 100/100 entries. All 6,637 rows across S4, S14 and S18 joined to a phenotype. All 33,185 recomputed margins matched the program. Every pair of case/control margins differed from the dictionary counts. Use the row-specific `contingencies.tsv` margins. The published tables do not identify which controls were selected by the sex-matching step.

For `fisher`, prepare integer columns in this orientation. The two-sided probability-ordering test fixes both margins and uses the numerical tolerance in R's Fisher test.

| Input field | Workbook column |
| --- | --- |
| `case_carrier` | TT |
| `case_noncarrier` | TF |
| `control_carrier` | FT |
| `control_noncarrier` | FF |

Separate the conditional odds and central exact interval from the sample odds ratio TT × FF / (TF × FT) and log-Wald interval. No pseudocount is added. The Wald interval requires all four counts to be positive. All 6,637 reported odds ratios agreed with the cross-product at published precision, as did all 2,274 S18 Wald intervals. Direct P rounding matched 183 of 189 S4, 4,174 of 4,174 S14 and 2,165 of 2,274 S18 entries. Every P differed by at most 0.55 units of the last reported significant digit.

## Original R parser and regressions

Install the [pinned source archive](https://zenodo.org/records/7097303/files/PEACOK_1.0.7.tar.gz?download=1) in an allowed R environment. Its SHA-256 is `5e330ee1679c237c3df85aebd97b01c9ca76c873365cfca315c4df846c368990`. Supply MASS, optparse, tidyr, dplyr, nnet, data.table, lmtest, R.utils, Matrix and jsonlite. Use `--rscript` if Rscript is outside PATH.

```sh
R CMD INSTALL --library="$LIBRARY" PEACOK_1.0.7.tar.gz
java -jar omicsmatic.jar peacok parse-original --input observed.tsv --field 41202 \
  --indicator ALL --codes character --dictionary datacode-19.tsv --min-group 20 \
  --min-total 500 --r-library "$LIBRARY" --out phenotypes
java -jar omicsmatic.jar peacok associate-original --input cohort.tsv.gz \
  --genotype dosage --outcome measurement --family continuous \
  --covariates age,age_squared,sex,pc1,pc2,pc3,pc4,site2 --r-library "$LIBRARY" --out model
```

Use the [original parser](https://github.com/astrazeneca-cgr-publications/PEACOK/blob/ca6e2fcc56f278e9d0eada45c697d7da19d8a4bf/PEACOK/R/testCatMultiple.r) with one prepared multiple-categorical field. The first column is a unique `userID` or `sample_id`, followed by one column per repeated observation. Empty cells and `NA` indicate missingness. Use character codes to preserve leading zeros. `ALL` keeps participants with no observation as possible controls. `NO_NAN` excludes them. Read `counts.tsv` alongside the participant matrix in `phenotypes.tsv`.

The [original association functions](https://github.com/astrazeneca-cgr-publications/PEACOK/blob/ca6e2fcc56f278e9d0eada45c697d7da19d8a4bf/PEACOK/R/stattests.r) accept one numeric exposure per fit. Select `--family binary` for logistic regression with a 0/1 outcome. With `--sex female_indicator` the original routine can match controls by sex before complete-case selection. Supply 1 for female and list the indicator separately in `--covariates` if it should enter the model. In `association.tsv`, the source's `nCases` and `nControls` count genotype-positive and genotype-zero participants. Inspect `runtime.tsv` for the number analyzed. Use `fisher` for the study's exact count test.

## Reproduce the comparisons

The [checker](../../../tools/literature/trait_evidence/peacok_check.py) uses Python 3.11 or newer with PyMuPDF 1.26.5, Java 17 or newer, R with data.table, dplyr, magrittr and readxl, and the Linux `sha256sum` utility. Keep Python assertions enabled. The study-only comparison needs five original files in one directory. Use their published filenames. The checker verifies SHA-256 before exporting the tables or evaluating the authors’ selection code.

- [R003 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11387196.1/41588_2024_1884_MOESM4_ESM.xlsx), [R003 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11387196.1/PMC11387196.1.pdf), [collapsing_analysis.Rmd](https://zenodo.org/api/records/12783938/files/collapsing_analysis.Rmd/content) and [figure2.R](https://zenodo.org/api/records/12783938/files/figure2.R/content)
- [R041 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13083251.1/41586_2025_10087_MOESM3_ESM.xlsx)

```sh
python3 tools/literature/trait_evidence/peacok_check.py --jar omicsmatic.jar \
  --refs "$REFS" --studies-only --out study-check
```

The full comparison also requires the R package above, Biobase, foreign and the following public files alongside the five study files. Extract the R data objects from their original package source archives.

- [Bioconductor ALL 1.56.0](https://bioconductor.org/packages/ALL/) supplies `ALL.rda`. The 128-person clinical and expression control yielded 12 estimable and six aliased quantitative regressions and nine remission tables. The same run compares the 6,637 study tables against R's `fisher.test`.
- [gap.datasets 0.0.6](https://cran.r-project.org/package=gap.datasets) supplies `apoeapoc.rda`. Seven association controls on 353 participants check the original R routines, including sex matching, missing covariates and three genotype codings.
- [CDC NHANES 2017–2018](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/RXQ_RX_J.htm) supplies [RXQ_RX_J.xpt](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/RXQ_RX_J.xpt). An independent tree traversal verifies all 1,795,276 medication-reason indicators for 9,254 participants and 194 categories.
- [PEACOK release 41065 files](https://github.com/astrazeneca-cgr-publications/PEACOK/tree/ca6e2fcc56f278e9d0eada45c697d7da19d8a4bf/variable-info) supply `outcome-info.tsv` and the 416 `datacode-*.tsv` dictionaries under `data-codes`. Copy them into the same directory as the study files. Among 620,946 fields in the 415 UTF-8 dictionaries, 49 text representations differed due to Boolean spelling, padded codes or trailing spaces. Explicit Latin-1 decoding matched all 7,960 fields in dictionary 497.

```sh
python3 tools/literature/trait_evidence/peacok_check.py --jar omicsmatic.jar \
  --refs "$REFS" --library "$LIBRARY" --out full-check
```

Read `comparison.json` after successful completion. Some negative controls deliberately produce FAIL2 and SKIP3 diagnostics. Keep the output directory private. These checks reproduce published calculations and exercise the software on independent data. Full participant-level fits for either study still require approved access to the original cohort and study-specific preprocessing.
