# APEX and Apex2R comparisons with individual expression measurements

This benchmark splits one public GEUVADIS lymphoblastoid cell-line expression study into two disjoint groups of 223 and 222 donors. It uses observed genotypes, expression, five genotype PCs, 20 inferred covariates and sex. The published skeletal-muscle study independently defined the eight test genes. Among expressed chromosome 18 genes in both datasets, we selected the eight with the most reported muscle signals, breaking ties by Ensembl ID. Within one megabase of each transcription start site we retained available published common leads and a common variant nearest each of 64 equally spaced bin midpoints. The combined input contains 468 variants and 797 variant–gene associations. This is a software comparison on a second tissue. [Input receipt](GEUVADIS-INPUTS.json) · [Public reference generations](../predictdb/REFERENCE-GCS.json) · [Muscle lead table](https://zenodo.org/records/16647432)

## Marginal and stepwise meta-analysis

The reference fits used the 445 individual donor observations. Each study had its own intercept and covariate effects. For IVW1, we combined the separate fitted effects using their estimated inverse variances. For IVW0 and the homogeneous joint model, we fitted the common genotype effects using cohort weights equal to the inverse null-model residual mean square. P-values use the source’s finite residual degrees of freedom. The original cohort long tables report effects per unit of input expression. The stored gene tables carry residual standard deviations for expression standardized within each cohort. Consequently, the original meta-analysis agreed with the individual-level reference when expression was standardized within each cohort before fitting.

| Check | Result |
| --- | --- |
| Original cohort marginal regressions | All 797 variant–gene pairs in each cohort |
| Original marginal meta-analysis | 789 estimates in both weighting modes in each revision. Each gene’s last genomic variant was present in both cohort tables and absent from the marginal meta output |
| Individual vs original marginal estimates | All 789 present pairs passed for both modes and revisions. Maximum absolute differences were 0.0000846 in beta, 0.0000194 in SE and 0.00631 in log10(P) |
| Original forward and backward stepwise analysis | Both reported 13 signals across eight genes at a nominal selection threshold of 0.00001 and maximum multiple R² of 0.7 |
| Physical SNP identity | All 13 ranks matched individual-level selection in the 2023 source. The 2021 binary matched 12 and selected the other member of a perfectly tied pair for the first SPIRE1 signal |
| Individual vs original joint estimates | 11 of 13 passed the declared tolerance. Two LINC00667 signals exceeded it. Maximum differences were 0.00133 in beta and 0.0991 in log10(P) |

The two SPIRE1 variants are GRCh38 18:12,580,513 G→A and 18:12,610,946 G→T. Their ALT dosages were identical for every one of the 445 donors. The physical variant selected matters when matching an annotation or a subsequent study. The receipts retain both identifiers and the two LINC00667 estimates that fell outside the tolerance. [2021 executable comparison](GEUVADIS-ORIGINAL-2021.json) · [2023 source comparison](GEUVADIS-ORIGINAL-2023.json)

## All-but-one conditional analysis

The three multi-signal genes produced eight held-out signals. For each one, we fitted the target while adjusting for the remaining independent lead variants for that gene. We tested homogeneous and study-specific conditioning effects. Each model produced 680 target–candidate rows, including one SNP perfectly correlated with a conditioning variant. The original helper reports zero beta, zero standard error, zero degrees of freedom and P=1 for that high-LD row. It cannot support inference on the conditional effect.

Using exactly the stored per-cohort sufficient statistics, an independent solution of the full joint regression equations reproduced all 680 rows of each model to within 1e−8. The largest absolute effect discrepancy was 1.89e−15. With full-precision individual observations, the largest difference from the original effects was 0.00194 for the homogeneous model and 0.00231 for the heterogeneous model. Replacing only the full-precision genotype covariances with their stored counterparts reduced these maxima to 1.36e−6 and 1.30e−6, respectively. This comparison identifies the numerical consequence of reading an APEX store at these loci. [Comparison by gene, model and input](GEUVADIS-AB1-COMPARISON.tsv) · [Moment differences](GEUVADIS-STORED-MOMENTS.tsv)

## Reproducing the independent fits

Restore the five `GEUVADIS.445_samples.*` files from the cited reference manifest into one input directory. Save the Zenodo GRCh38 lead table as `P212-leads.txt` there. The input builder checks its SHA-256. The validation host used PLINK 2, bcftools, bgzip, tabix, Python 3.11 or later and base R. The following commands use scripts under `tools/literature/apex/` and new output directories.

```sh
python3 geuvadis_inputs.py inputs partitions GEUVADIS-INPUTS.json
Rscript geuvadis_regression.R partitions raw raw
Rscript geuvadis_regression.R partitions standardized standardized
```

For an original installation, run cis, store and marginal/stepwise meta-analysis on the two partitions. The comparison script expects the two cohort prefixes under `A/cohort` and `B/cohort`, marginal tables under `ivw0/` and `ivw1/`, and the forward and backward tables under `step/` and `step-back/`. Supply the particular executable used. To construct the AB1 individual-level reference, pass the corresponding original stepwise lead table as the optional fourth argument to the R script.

```sh
python3 geuvadis_upstream.py partitions raw standardized original-runs /path/to/apex
Rscript geuvadis_regression.R partitions ab1-reference standardized original-runs/step/meta.cis_meta.stepwise.tsv
```

## Native execution on the same donors

Java reproduced all 797 individual-level marginal estimates in each weighting mode and selected the same 13 variants in the same order, with the same residual degrees of freedom. This held for raw expression and expression standardized within each cohort, with and without backward elimination. The largest absolute differences across the fits were 4.22e−15 in beta, 5.97e−16 in standard error and 2.56e−13 in log10(P). Reversing the effect allele for one cohort changed one score and 67 covariance signs. After harmonization, marginal and joint result files were byte-identical to the original orientation. [Raw expression](GEUVADIS-NATIVE-RAW.json) · [Standardized expression](GEUVADIS-NATIVE-STANDARDIZED.json) · [Allele reversal](GEUVADIS-NATIVE-FLIP.json)

Importing the original two cohort stores yielded 1,594 scores and 84,246 off-diagonal covariances. With these inputs, Java reproduced all 789 marginal rows present in the 2023 C++ output in each weighting mode and all 13 selected variants and ranks with and without backward elimination. Absolute differences in beta, standard error and log10(P) were each below 5e−7. Java also reported the last genomic variant for each of the eight genes. [Encoded-store comparison](GEUVADIS-IMPORT.json)

**Covariance warning.** Seven of the 16 original gene–cohort covariance matrices failed the whole-matrix check. Across these blocks, 23 pair entries had an implied correlation greater than one, reaching 1.00131. The fits used the stored values and checked conditional variance and residual degrees of freedom for each fitted submodel. The tables identify affected genes, cohorts and variants. Supply full-precision cross-products when the analysis requires a consistent whole matrix. [Matrix checks](GEUVADIS-COVARIANCE-QC.tsv) · [Affected pairs](GEUVADIS-COVARIANCE-DISCREPANCIES.tsv)

Run the following after preparing the individual-level fits above. For the original-store comparison, supply a tab-separated `two-studies.tsv` with columns `study` and `prefix` and rows for A and B pointing to their absolute cohort-store prefixes. Supply the eight Ensembl identifiers in a single-column `all-genes.tsv` headed `gene`. Use the pinned Apex2R source directory and the 2023 C++ comparison output directory. The direct R benchmark takes the same two-study table, a gene/variant lead table and a fresh output directory. Run it from the source directory containing `Apex2R.r`. [Original reader and installation](APEX2R.md) · [Direct R comparison script](../../../tools/literature/apex/study_apex2r_reference.R)

```sh
python3 geuvadis_native.py /path/to/omicsmatic.jar raw native-raw
python3 geuvadis_native.py /path/to/omicsmatic.jar standardized native-standardized
python3 geuvadis_native.py /path/to/omicsmatic.jar standardized native-flip --flip
python3 geuvadis_import.py /path/to/omicsmatic.jar two-studies.tsv all-genes.tsv /path/to/apex2r-source original-2023-runs partitions encoded-validation
```
