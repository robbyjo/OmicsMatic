# SEAK in the DeepRVAT study and two independent human datasets

## What Supplementary Table 6 establishes

The DeepRVAT authors used SEAK 0.4.3 to test each gene’s impairment score against 34 quantitative traits in 161,822 unrelated UK Biobank participants of European ancestry. For conditional testing, they included selected common variants as fixed covariates. They also used SEAK for burden and SKAT comparisons with rare loss-of-function and missense variants weighted by Beta(MAF; 1, 25), and for the annotation-weighted Monti kernel comparison. Table 6 reports significant single-gene impairment score tests. The separate 470,000-participant analysis in Table 9 and the genome-wide CSV uses REGENIE. The article separately evaluates 63 binary traits and reports excess false positives for standard DeepRVAT with strongly imbalanced outcomes. [Article and methods](https://www.nature.com/articles/s41588-024-01919-z) · [Author analysis code](https://zenodo.org/records/12742896)

We read all 352 reported gene–trait rows from Table 6. The 21 traits used to train the model account for 272 associations and the 13 additional traits account for 80. The authors mark 303 as previously known and 49 lack that designation. Conditional P values are present for 349 rows. All three omissions concern waist-to-hip ratio, for which the authors’ conditional-analysis notebook excludes the trait because the required GWAS was unavailable. The first published row, apolipoprotein A and NR1H3, has nominal P = 6.7311 × 10⁻⁹ and conditional P = 2.9428 × 10⁻⁹. The notebook applies its correction to the original complete test results. The deposited code omits those full inputs, and the released positive rows cannot establish that denominator. Repeating the participant-level tests requires approved access to the original genotypes, phenotypes and covariates. [Supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525182.1/41588_2024_1919_MOESM4_ESM.xlsx) · [Verified table readback](STUDIES-P154.json)

## Independent observed human comparisons

The quantitative control uses the same **91 GEUVADIS CEU donors at three loci**. The GeuvadisTranscriptExpr 1.34.0 release provides measured chromosome 19 transcript counts and paired genotypes. From the 50 human gene IDs in the original package we took the first three eligible protein-coding genes in Ensembl-ID order using GENCODE v12. We required at least two measured transcripts, positive gene totals in every donor, and a varying fraction of gene counts assigned to the transcript with highest total expression. Within each gene we used complete minor-allele dosages with minor allele count ≥2 and frequency ≤5%. This yielded 24, 28 and 24 variants. The common conditioning genotype at each locus had the highest minor allele count, with variant ID breaking ties. These rules use no association P values. [GEUVADIS study](https://www.nature.com/articles/nature12531) · [Source package](https://bioconductor.org/packages/GeuvadisTranscriptExpr/) · [GENCODE release 12](https://www.gencodegenes.org/human/release_12.html)

Each locus supplied six tests. We used a multicolumn linear kernel and an unweighted sum of dosages, each with an intercept only, a common genotype appended to the covariates, or the original quantitative conditional-feature argument `G2`. Appending a fixed covariate exercises the conditional approach used in P154. The `G2` checks exercise a separate SEAK interface. We used unit weights to compare software behavior on these observed data.

The binary control uses observed asthma status and three markers from the SNPassoc 2.3.1 vignette. Of 1,578 subjects, 1,550 had complete genotypes and covariates, including 336 cases and 1,214 controls. We ran linear-kernel and summed-dosage tests adjusted for centered age and recorded sex. These three vignette markers provide a logistic score-test check without a rarity filter. [SNPassoc vignette](https://cran.r-project.org/web/packages/SNPassoc/vignettes/SNPassoc.html) · [Data documentation](https://cran.r-project.org/web/packages/SNPassoc/refman/SNPassoc.html)

**Convergence warning.** Adding all country indicators produced a maximum-likelihood convergence warning in each original asthma test. Two countries contributed only cases. We retained both diagnostic runs and withheld inference from their P values. Examine country-by-outcome counts and the fitted null-model warnings before interpreting an adjusted model. The 20 completed numerical comparisons below use the age- and sex-adjusted asthma specification.

| Compared against unchanged SEAK 0.4.3 | Values per engine | Packaged upstream maximum absolute difference | Native Java maximum absolute difference |
|---|---:|---:|---:|
| P value | 20 | 0 | 9.10 × 10⁻¹⁵ |
| Score statistic | 20 | 0 | 2.97 × 10⁻⁹ |
| Single-feature quantitative coefficient | 6 | 0 | 2.21 × 10⁻¹⁷ |
| Coefficient variance | 6 | 0 | 1.49 × 10⁻¹⁹ |

All 18 GEUVADIS tests and both evaluable asthma tests reported results. The per-test record contains sample counts, tested feature counts, calculation methods and separate numerical errors for both engines. These comparisons validate score-test behavior on these cohorts. [Comparison for every test](STUDIES-COMPARISON.json) · [Original SEAK source](https://github.com/HealthML/seak/tree/2d49c3977b22ed26587c864967726ab3bb6ba70e)

## Input recovery and reproduction

The public reference manifest supplies source URLs, byte sizes, SHA-256 checksums, GCS generations and restoration commands. Restore each file with its recorded command. Also restore the P154 workbook and analysis ZIP pinned in the DeepRVAT study manifest for the table readback. A separate small author deposit has identical reduced count and genotype data frames and matching ordered genomic coordinates. Its gene-ID list contains 46 FlyBase IDs. The human benchmark uses the 50 Ensembl IDs from the original Bioconductor package. [Verified public references](STUDIES-REFERENCES.json) · [P154 workbook and code restoration](../deeprvat/STUDIES-REFERENCES.json) · [Secondary author deposit](https://zenodo.org/records/23612905)

From the repository root, set `src=tools/literature/seak`, `jar` to the published build, and `seak_python` to the interpreter with original SEAK 0.4.3. Use a private working directory for all extracted sample data and results. The preparation helper uses Python 3.11 or later, NumPy and base R. The secondary release comparison also needs Bioconductor GenomicRanges. Each output directory must be new.

```bash
python3 "$src/study_p154.py" originals P154.json
Rscript --vanilla "$src/study_subset.R" originals
python3 "$src/study_prepare.py" originals prepared
python3 "$src/study_prepare.py" originals country-prepared --country-diagnostic
"$seak_python" "$src/study_run.py" prepared direct --engine direct
"$seak_python" "$src/study_run.py" country-prepared country-direct --engine direct > country.log 2>&1
python3 "$src/study_run.py" prepared packaged --engine original --jar "$jar" --python "$seak_python"
python3 "$src/study_run.py" prepared native --engine native --jar "$jar"
python3 "$src/study_compare.py" prepared direct packaged native "$jar" country.log country-prepared comparison.json
```
