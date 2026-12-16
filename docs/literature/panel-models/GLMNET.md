# glmnet for expression, metastasis and cell composition

Use `glmnet fit` for native Java Gaussian or binomial elastic nets on an explicit penalty grid. Use `fit-original` for the installed R package’s automatic path, or `stability-original` to reproduce the repeated selection design of the metastasis study. [Upstream cross-validation documentation](https://glmnet.stanford.edu/reference/cv.glmnet.html)

**SKIP3 means that no analysis ran.** If Rscript cannot start or glmnet cannot load, install R and its glmnet dependencies where permitted, set `R_LIBS_USER` to the compatible library and pass `--rscript /absolute/path/to/Rscript`. If installation is unavailable, leave the original run skipped. The native fixed-grid command can run independently.

**FAIL2 means that the request failed.** Check sample IDs, fold numbers, matrix dimensions, outcome coding and penalty order. Use a fresh output directory after fixing the reported error. Both packages returned exit 3 for an absent Rscript and exit 2 for requesting an automatic native grid. Neither produced a coefficient table in these checks.

## Run a model

For a fixed fold assignment, supply a UTF-8 TSV, optionally gzip-compressed. Start the header with `sample_id`, `fold`, `response` and then at least two uniquely named numeric predictors. Supply complete observations and consecutive, nonempty folds starting at 1. Use three or more folds. Code binary outcomes as 0 and 1. The binomial output is the probability of 1. The default fit includes an intercept and estimates scaling from the training data in each fold.

Set `JAR` to the executable package and `DATA` to the prepared data directory. The commands below use the study preparation described later.

```sh
java -jar "$JAR" glmnet fit --data "$DATA/binomial.tsv" --family binomial \
  --alpha 0.5 --lambdas 0.3,0.1,0.03,0.01 --out native
java -jar "$JAR" glmnet fit-original --data "$DATA/binomial.tsv" --family binomial \
  --alpha 0.5 --lambdas auto --out original
java -jar "$JAR" glmnet stability-original --data "$DATA/stability-binomial.tsv.gz" \
  --family binomial --seed 42 --prior-cv-calls 810 --repeats 10 \
  --alphas 0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9 --out repeated
```

The mixing parameter α runs from 0 (ridge) to 1 (lasso). For a direct numerical comparison supply the **same decreasing lambda grid** to both fixed-fold commands. Read `path.tsv` for cross-validated mean loss, standard error and nonzero count. Loss is squared error for Gaussian responses and deviance for binary responses. Use `selection.tsv` for `lambda.min` and `lambda.1se`, `coefficients.tsv` for the full-data fit and `predictions.tsv` for held-out predictions. Check `runtime.tsv` and any `original-warnings.txt` from the R adapter. With fewer than three observations per fold on average, glmnet switches to observation-level uncertainty. The leave-one-out control produced this warning.

For repeated selection, omit `fold` and use nonnegative predictors. The filter retains column sums of at least min(5, 0.002 × sample count). The R adapter draws fresh tenfold splits per α and repetition. Inspect `features.tsv`, `alpha-search.tsv` and `tuning.tsv` before reading `repeated-coefficients.tsv` and `stability.tsv`. The stability table counts nonzero repeats and averages coefficients including zeroes. The default `--prior-cv-calls 0` starts a fresh sequence. A positive offset assumes earlier tenfold calls used the same sample count and R random-number settings with no other intervening draws.

## How the nine studies used glmnet

| Paper | Operation and evidence boundary |
| --- | --- |
| [P076 · BridgePRS](https://doi.org/10.1038/s41588-023-01583-9) | Weighted candidate polygenic scores using ridge regression with leave-one-out tuning. The authors list glmnet 4.0-2. We tested the ridge settings on measured control data using 4.1-8. Ancestry-specific scores and validation were outside this check. |
| [P170 · Perturbation scores](https://doi.org/10.1038/s41588-025-02344-6) | Logistic lasso on the first 20 corrected expression PCs, choosing `lambda.1se` to score perturbation state. A 20-predictor control checks the penalty and selection. The article’s log odds would require the linear predictor or logit of the probability. |
| [P191 · Social determinants and genetic risk](https://doi.org/10.1016/j.ajhg.2026.05.014) | Within an 80/20 split, the authors optimized fivefold logistic ROC AUC across 11 α values and a requested path of 40 penalties. **Unimplemented** for this objective. The CLI’s binomial loss is deviance. |
| [P244 · GLEANR](https://doi.org/10.1016/j.ajhg.2025.07.003) | Sparse glmnet routines in alternating, covariance-adjusted L1 regressions update two factor matrices with a special unpenalized component. **Unimplemented** for this factorization. The cited 4.2.3 is the R version. |
| [R008 · Immunotherapy signatures](https://doi.org/10.1038/s41588-025-02351-7) | Repeated tenfold Cox lasso in glmnet 4.1-9 constrained resistance coefficients to be nonnegative and response coefficients to be nonpositive. **Unimplemented** for sign-constrained survival models. |
| [R015 · Brain expression](https://doi.org/10.1038/s41588-026-02646-3) | Fourfold Gaussian elastic net, α = 0.5, for region-specific cis expression weights and gene-network predictors. The released model products were checked. The matched donor-level genotypes and expression would be needed for training. |
| [R017 · Metastatic spread](https://doi.org/10.1038/s41588-026-02661-4) | Treatment-inclusive logistic and Gaussian elastic nets for presence and number of metastases. Replayed the source-defined search on both published designs and compared all published coefficient blocks. |
| [R020 · Neural organoids](https://doi.org/10.1038/s41586-024-08172-8) | Gaussian lasso quantified protocol effects on regional and cell-type composition. Re-estimated the models using the released atlas. The historical design and fold assignments remain unavailable. |
| [R040 · Gene–environment interactions](https://doi.org/10.1038/s41586-025-10054-6) | Tenfold elastic nets compared phenotype prediction with and without interaction polygenic scores. The [supplement, p. 41](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM1_ESM.pdf) gives 4.1.8, while the [reporting summary, p. 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM2_ESM.pdf) gives 3.1-1. Paired measured controls use a single α, leaving the study’s full grid search from 0 to 1 in steps of 0.1 untested. No participant-level polygenic prediction was attempted. |

## Results and limits

**R017 recovered all 3,240 published coefficients in the treatment-inclusive models.** [Supplementary Table 9](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-026-02661-4/MediaObjects/41588_2026_2661_MOESM4_ESM.xlsx) has 12,925 samples and 600 predictor columns. The tumor-type count in the workbook is 25, whereas the methods list 27. The count filter retained 498 predictors. The [released caller](https://github.com/CSOgroup/SelectSim_analysis/blob/168408533045a13ca96155f0a524bbccb1a06a63/analysis/primary_met_elastic_net/2_run_EN.R) set seed 42 once. The binary and Gaussian models came after 9 and 11 other analyses, respectively. Each used ten repeats of nine candidate α values. Replaying 810 and 990 preceding tenfold draws accounts for this order.

The [export code](https://github.com/CSOgroup/SelectSim_analysis/blob/168408533045a13ca96155f0a524bbccb1a06a63/analysis/primary_met_elastic_net/3_merge_results.R) recycles repetition labels across a column-major coefficient array. The verifier uses ten contiguous blocks after checking that their predictor orders agree. The original folds and package version were unreported, so this reconstruction is conditional on that ordering and the glmnet 4.1-8 random-number behavior.

| R017 endpoint | Selected in all ten fits | Published values | Largest absolute difference from publication | Largest absolute difference from independent R over all 4,980 values |
| --- | ---: | ---: | ---: | ---: |
| Metastasis present | 135 | 1,350 | 8.33 × 10⁻¹⁵ | 4.88 × 10⁻¹⁵ |
| Metastasis count | 189 | 1,890 | 4.88 × 10⁻¹⁵ | 4.88 × 10⁻¹⁵ |

**R020 differs substantially from the paper.** The [author script](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig2_map_to_primary/protocol_composition/protocol_compositional_analysis_lasso.R) fits a lasso per label. The reconstructed tables include 1,529,526 cells summarized into 280 biosamples, 15 protocol indicators and 17 labels. Responses are `log1p(100 × eligible cell fraction)`, with zero for absent labels. We used shared shuffled folds with 28 samples each. At `lambda.min`, only 36 of 45 published nonzero estimates had the same nonzero sign, three reversed and six became zero. Another 152 published zeros became nonzero. The correlation over 255 coefficients was 0.309. A separate `lambda.1se` sensitivity reached 0.569. The changed annotations, protocol mapping and folds prevent attribution to any individual cause.

The primary numerical comparison used the frozen input matrices. Rebuilding the 17 matrices from the public observation columns using NumPy 2.2.6 reproduced all sample IDs, folds and protocol indicators. The largest absolute change in the transformed response was 8.88 × 10⁻¹⁶. The supplementary table of published coefficients was byte-identical. Repeating all 17 fits on both packages with those rebuilt inputs gave the same sign counts and both correlations to three decimal places.

**R015 covered the deposited products.** Rechecking the [public release](https://doi.org/10.5281/zenodo.18936827) yielded 503,073 CIS weights for 36,651 gene–region models and 14,262 distinct genes. All CIS weights recorded α = 0.5 and fell within the gene body extended by 1 Mb. Six INGENE validation tables yielded 68,858 gene–region rows. The deposited `pred.perf.R2` field does not identify the adjusted R² transformation used in Figure 2. Comparing the released CIS and EpiXcan values directly did not recover that figure. Training would require authorized paired inputs and, for EpiXcan, predictor-specific penalties.

## Numerical validation

The [aggregate checks](GLMNET-RESULTS.json) cover the public and cumulative executable packages separately. Each ran the two R017 stability searches above and 24 matched designs on Linux with Java 21, R 4.6.2, Matrix 1.7-5 and glmnet 4.1-8. Each design was evaluated three ways.

| Route | Lambda points | Coefficients | Held-out predictions | Designs matching both penalty choices | Largest absolute prediction difference from direct R |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original automatic | 1,907 | 32,320 | 684,456 | 24/24 | 4.97 × 10⁻¹⁴ |
| Original fixed | 96 | 1,672 | 37,552 | 24/24 | 4.97 × 10⁻¹⁴ |
| Java fixed | 96 | 1,672 | 37,552 | 24/24 | 0.07458 |

Both original modes matched direct `cv.glmnet` within 10⁻¹⁰ across coefficients, predictions, losses and standard errors. The fixed grid was 0.3, 0.1, 0.03 and 0.01. **Native discrepancies matter for variable selection.** Nonzero counts matched at 94 of 96 fixed points. Both mismatches involved R020. With only R’s convergence threshold tightened from 10⁻⁷ to 10⁻¹³, all 96 counts matched and the largest held-out prediction difference fell to 0.0000507. These maxima span several outcome scales.

The 24 designs include all 17 atlas labels and two smaller R017 controls using 1,500 stratified rows, 50 high-prevalence predictors, five folds and α = 0.5. The remaining five are **software controls**. The P170 setting uses the first 20 of those 50 predictors. Four Gaussian controls use the 32 measured cars from `datasets::mtcars` for the R015 fourfold fit, P076 leave-one-out ridge, and two nested R040 tenfold fits with α = 0.5. These checks carry no evidence about the corresponding studies’ effect sizes.

## Reproduce the checks

Keep matrices, predictors, sample labels, individual predictions and model logs in a private directory. Only aggregate checks belong in the shared record. Use Linux, Java 21, Python 3.12, NumPy, h5py for H5AD input, R, Matrix and glmnet 4.1-8. Install jsonlite for the INGENE audit. Keep the six preparation scripts in [tools/literature](../../../tools/literature/) and the three [comparison scripts](../../../tools/literature/panel_models/) in their repository layout. Set `REPO` and `JAR` to absolute paths and `SHA` to the expected JAR SHA-256. Work from a new private directory.

### R017

Download the [workbook](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-026-02661-4/MediaObjects/41588_2026_2661_MOESM4_ESM.xlsx) as `R017.xlsx` and the pinned [authors’ helper](https://raw.githubusercontent.com/CSOgroup/SelectSim_analysis/168408533045a13ca96155f0a524bbccb1a06a63/analysis/primary_met_elastic_net/EN_functions.R) as `R017-EN_functions.R`. The preparation script verifies the workbook digest.

```sh
set -eu
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
S="$REPO/tools/literature"
P="$S/panel_models"
echo 'd6e9bb23c2caa11ca470f7ec8047b56f26dd9f09fddb1323d1b093a75fd9547b  R017-EN_functions.R' | sha256sum -c -
python3 "$S/glmnet_study_prepare.py" R017.xlsx data
Rscript --vanilla "$S/glmnet_study_R017.R" . binomial 10 historical-rng-binomial 9
Rscript --vanilla "$S/glmnet_study_R017.R" . gaussian 10 historical-rng-gaussian 11
python3 "$P/glmnet_stability.py" "$JAR" . repeated-run --sha256 "$SHA" --rscript "$(command -v Rscript)" > stability.json
Rscript --vanilla "$P/glmnet_controls.R" data controls
python3 "$P/glmnet_fit.py" "$JAR" controls-run --controls controls --sha256 "$SHA" --rscript "$(command -v Rscript)" > controls.json
```

### R020

Obtain [hnoca_cleanedmeta.h5ad](https://zenodo.org/records/14161275) and the [supplementary tables ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578878.1/41586_2024_8172_MOESM3_ESM.zip) saved as `R020.zip`. The preparation script also accepts `--observations DIR` for the four extracted H5AD categorical columns as matching JSON labels and NPY codes. These are `annot_region_rev2`, `annot_level_1`, `assay_differentiation` and `bio_sample`.

```sh
echo 'aa3df0cb58b44437ec54bda7020ba4b97d6650d33b9f71f0550b01c1c03def36  R020.zip' | sha256sum -c -
mkdir atlas
python3 "$S/glmnet/r020_atlas_inputs.py" --atlas hnoca_cleanedmeta.h5ad --source-zip R020.zip --out atlas/models
Rscript --vanilla "$S/glmnet/r020_reference.R" atlas/models atlas/stock
Rscript --vanilla "$S/glmnet/r020_reference.R" atlas/models atlas/stock-tight fixed-tight
python3 "$P/glmnet_fit.py" "$JAR" atlas-run --atlas atlas --sha256 "$SHA" --rscript "$(command -v Rscript)" > atlas.json
```

### R015

Place the six `CIS_*.db` and five `EpiXcan_*.db` files from the [versioned models](https://doi.org/10.5281/zenodo.18936827) in `models`. Place the six `INGENE_*_performance_in_GTEx.RData` files and `INGENE_crossdatasets_replicable_by_region.Rds` in `ingene`. The SQLite audit opens each database read-only.

```sh
python3 "$S/glmnet_study_R015.py" models > cis.json
Rscript --vanilla "$S/glmnet_study_R015_INGENE.R" ingene > ingene.json
```
