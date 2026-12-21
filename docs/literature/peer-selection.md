# Selecting PEER factors for eQTL analysis

Use `peer-tools select` to compare discovery yields separately for each study or population. The command can score published counts, adjust a complete series of association tests, or scan the same gene–variant pairs with progressively more latent covariates. The existing [original PEER workflow](PEER_WORKFLOWS.md) still fits a single model.

**Choose the study rule and the discovery unit before looking at the result.** Optimizing in the analysis cohort can overfit that cohort. Keep a separate validation cohort when evaluating generalization. The best setting depends on the phenotype, filters, cohort and association model.

## Three working examples

Use your installed JAR in place of `omicsmatic.jar`. The [verification program](../../tools/literature/peer_grid/verify.py) generates these files with `--examples data`. Each output directory must be new.

```sh
java -jar omicsmatic.jar peer-tools select --profile p104 --counts data/p104.tsv --out p104
java -jar omicsmatic.jar peer-tools select --profile p203 --tests data/p203.tsv --out p203
java -jar omicsmatic.jar peer-tools select --profile max --grid 0,5,10,15,20 --alpha 1e-5 --adjust none --unit genes --expression data/measured/expression.tsv --genotypes data/measured/genotypes.tsv --pairs data/measured/pairs.tsv --covariates data/measured/covariates.tsv --factors data/measured/factors.tsv --out measured
```

The first example uses reconstructed figure counts. The second uses synthetic adjusted results with a tied maximum. The third uses public GEUVADIS measurements and the [P212 panel](apex/GEUVADIS.md). Its factor columns are the published `InferredCov` values in order. Their estimation method is unverified.

## Rules and reported results

| Profile | Tested settings | Selection and evidence |
| --- | --- | --- |
| [p019](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600940/) | Supply `--grid` from 5 to 50 | Minimize the absolute distance to 95% of the maximum discovery count. Leave ties unresolved. On supplied two-sided P values use BH ≤ 0.05 and count significant tests. Run separately for each subcohort, then repeat on combined processed data if following the study. |
| [p104](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649572/) | 10 through 98 by 4 | Maximize discovery count. Take the smaller tied count as circled in Supplementary Fig. 23. On supplied tests use final adjusted values with explicit `--alpha` and `--unit genes\|pairs`, strictly below the threshold. This preserves the authors' upstream mmQTL and two-stage correction choices. |
| [p183](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824624/) | Supply `--samples N` only | Use 15 below 150 samples, 30 for 150–249, 45 for 250–349 and 60 from 350. This is a design recommendation. Check residual degrees of freedom with the full covariate set. |
| [p203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568756/) | 5 through 50 by 5 | Take the smallest count maximizing discoveries. For a complete supplied table use reported q values strictly below 0.05, counting significant tests. The study used 20 factors for cis-eQTLs. Check which upstream pass and testing unit were used to choose the count. |
| [p212](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) | 0 through 100 by 10 | Count distinct genes with any P ≤ 0.00001. Choose the count immediately before the first relative gain below 1%, including declines. A gain from zero is undefined. No qualifying step leaves the choice open. This first-crossing interpretation makes the stopping rule explicit. |
| [p219](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393713/) | Supply the seven tested values including 30 or the 15 Fig. S4 settings | Count genes after BH ≤ 0.05. The paper describes review for overfitting and retained 30. Report peak candidates and leave automatic choice open. The primary QTLtools permutation pass and Storey correction were separate. |
| max | Supply a strictly increasing `--grid` | Select the smallest count at the maximum. For supplied tests and scans specify `--alpha`, `--unit genes\|pairs` and `--adjust none\|bh`. Thresholds are inclusive. |

All-zero curves do not support selection. For P019 and P219 the BH family is all input rows at one setting. Verify this choice against the upstream testing unit or use counts from the original analysis. The study descriptions do not uniquely resolve every filtering or multiple-testing detail.

## Inputs and output

Use tab-separated files with headers, optionally gzip-compressed. Keep identifiers anonymous. For each group fix the tested genes, variants, sample order and covariates across the grid.

- **Counts** use `--counts` with `group factors discoveries`. Supply one complete grid per group. Missing, duplicate or unexpected settings stop the run. Pair selection and correction cannot be verified from counts alone.
- **Test results** use `--tests` with `factors gene_id variant_id p`. Provide one group, in ascending blocks of factor count, with the same unique pairs in the same order in every block. Include nonsignificant results. For P104 and P203 enter the final adjusted values. Otherwise enter raw P values. This import can compare separately fitted models.
- **Native OLS** supports P212 and max. Supply prepared, finite continuous `--expression` with `feature_id` then sample columns, diploid `--genotypes` with `variant_id` then matching dosage columns in [0,2], and a prespecified `--pairs` table with `gene_id variant_id`. Apply study QC, normalization and cis eligibility before analysis. P212 used autosomal biallelic variants with MAF ≥ 0.01 within 1 Mb of the transcription start site. The optional `--covariates` matrix begins with `sample_id`, one row per sample in expression order, with no intercept. The scan adds one and tests a single variant at a time with a two-sided Student t test. It uses one aligned dense dataset in memory and one association family at a time. No identifiers are remapped and missing values are refused.

Choose exactly one source of ordered factors for the native scan.

1. `--capture` verifies a complete original PEER bundle, then reads its latent-only export. Known covariates still need to be specified separately for the association model.
2. `--factors` reads a prepared sample-row matrix starting with `sample_id`. Supply factors in their intended order.
3. `--peer-matrix` runs the project's Java FP64 PEER once at the largest requested count on a prepared matrix in expression format. It fits without additional known covariates. Supply residuals or other appropriate prepared values. Defaults are `--seed 1 --iterations 1000`. For the original PMBio FP32 model, use the separate original adapter and `--capture`.

Each scan uses leading columns of the same fit. The linear model does not run APEX, FastQTL, QTLtools or mmQTL. Inspect `tests.tsv` for test statuses, `curve.tsv` for changes, and `selection.tsv` for the rule and alternatives. For a scan with a valid choice, `selected-covariates.tsv` contains the fixed covariates followed by the selected factors. The intercept stays implicit. A zero-factor choice without fixed covariates produces sample IDs alone. Keep input, factors and per-sample exports private.

**Warnings and required actions.** Read stderr, `WARNINGS.md` and `analysis-status.json`. A missing input gives SKIP3. Restore it or skip the analysis. A malformed grid, sample mismatch, failed convergence or rank-deficient design gives FAIL2. Correct the problem and retry with a new output directory. An untestable pair withholds the selection across the entire scan. Investigate the row status before using partial counts. A numerical P-value underflow is marked and counted as zero.

## What was verified

- [P104 Supplementary Fig. 23](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649572.1/41588_2026_2733_MOESM1_ESM.pdf) has seven complete 23-point series. The selector recovers all seven circled maxima, including ties for Astro and Oligo. Endo repeats 34 and omits 38. The verifier preserves both points and expects the command to refuse the incomplete curve.
- [P019 Supplementary Fig. 30](https://pmc-oa-opendata.s3.amazonaws.com/PMC13600940.1/41586_2026_10836_MOESM4_ESM.zip) extends beyond the Methods range. On the plotted settings from 5 through 50, the nearest-to-95% rule gives 30 for rePEER, 35 for PEER plus three PCs and 40 for PEER. These are derived estimates from the FACS-MG comparison. The authors did not mark them as decisions.
- [P219 Fig. S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11393713.1/mmc1.pdf) shows 15 points despite the seven runs in the text. Graphical yields continue increasing past 30. The raster estimates are approximate. Keep the overfitting decision under review.
- P212 reports 20 factors for FUSION and 40 for GTEx. Its final Table 1 totals are 10,258 and 9,309 eGenes. The complete yield curves were unavailable. The 11-setting rule was tested on a separate synthetic control. The P203 tie comparison is also synthetic.
- Independent R `lm` checks cover 4,835 regressions across the original PEER factor export, a native Java fit, the 11-setting grid and the separate GEUVADIS benchmark. Six of eight benchmark genes pass at zero factors and eight pass with 5, 10, 15 or 20 supplied factors. This tests the selection logic on measured data from a different tissue.

For verification use Python 3.11+, base R and the pinned [PLINK 2 executable](../../tools/literature/plink-runtime-lock.json) on Windows. The verifier checks the supplied executable hash and recovers public data into a private scratch directory. Retained [GEUVADIS](predictdb/REFERENCE-GCS.json) and [P212](apex/STUDY-REFERENCES.json) references have generation-specific restore records. The Java selector itself needs no software download.

```sh
python tools/literature/peer_grid/verify.py --jar omicsmatic.jar --plink plink2.exe --refs scratch --examples data --out comparison.json
```
