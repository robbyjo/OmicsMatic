# Using kernelshap to explain the P191 disease models

P191 used kernelshap to explain six fitted All of Us disease models. The authors released their code, model coefficients and aggregate figures. Participant-level training data, held-out design matrices and individual SHAP values require controlled-tier access. Those inputs determine the backgrounds and explanations in the published figures. [Article](https://doi.org/10.1016/j.ajhg.2026.05.014) · [Author notebook at the verified commit](https://github.com/asgarilab/SDoH-GeneticRisk-Biobank-MCA/blob/1067e192b0fb6182ec2f8f58bf1eb282e0090cfb/h_analysis_of_survey_data_and_regressions.ipynb) · [Table S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13384252.2/mmc2.xlsx)

Run `kernelshap explain` with public coefficients, or `kernelshap explain-original` with a fitted R model. Use `kernelshap summarize` to calculate signed group importance. [Native commands and input formats](NATIVE.md) · [Original R setup and recovery](ORIGINAL.md) · [Grouped and stratified summaries](SUMMARY.md)

**Check convergence and prediction scale before interpreting rankings.** The original R adapter records a missing runtime or model dependency as SKIP3. Restore the dependency named in the warning. A singular sampled design produces FAIL2. See the run's `WARNINGS.md` before retrying in a new output directory.

## How the authors calculated importance

Cell 118 split the cohort 80/20 by sex with seed 42. The paper gives 171,614 as the whole-genome cohort size. Disease-specific complete-case and eligibility filters determine the samples available to each model. The authors fitted binomial elastic-net models using fivefold cross-validation for AUC across 11 mixing parameters and 40 requested lambda values. The six full models included age, sex where applicable, the outcome-matched polygenic score, 15 genetic PCs and 20 social-determinant MCA axes. Breast and prostate cancer models omitted sex. The public workbook numbers the axes 1–20; the notebook variable names start at 0. The notebook records R 4.5.0, glmnet 4.1-8, dplyr 1.2.0 and kernelshap 0.9.1.

Cell 146 called `predict(..., s="lambda.min", type="link")`. The SHAP values are contributions to **predicted log odds**. The baseline is the mean predicted log odds on the selected background. An analysis using output probabilities or the observed prevalence has a different scale or baseline.

The global analysis targeted 500 held-out participants to explain and 250 training participants for background. The notebook selected complete cases and sampled the same fraction without replacement within each inferred-ancestry-by-outcome stratum, using seed 123 for the foreground and 42 for the background. R rounds each stratum count down. Subgroup figures used the same fitted model, with a foreground and background sampled afresh within that ancestry and stratified by outcome. Grouping existing explanations by ancestry retains their original background.

For each participant the notebook added signed contributions across all PCs and, separately, across all MCA axes. It then averaged the absolute participant totals for each group. Figure 3A separately averaged the absolute contribution of each MCA axis. The values describe a fitted prediction function for a specified background. Causal effects of changing a person's social circumstances or genes require a different study design.

## Published results

The 28 rounded group labels in Figure 2C–H agree with the public notebook render. Bar widths were also checked against the labels in both images. Prostate cancer has the largest plotted age contribution (1.149); the corresponding PGS contribution is 0.487. The saved Figure 3A output identifies axis 18 as the largest mean absolute MCA contribution for asthma (0.180), CKD (0.249) and CHD (0.207), axis 8 for high cholesterol (0.098) and axis 1 for both breast (0.108) and prostate cancer (0.106). These are author-reported aggregates. [Figure checks and all 28 values](STUDY-SOURCE.json)

Table S4 contains 954 coefficients across the candidate model specifications, including the 232 rows of the six full models used for SHAP. We applied all six released full-model coefficient sets to three constructed rows and a nine-row constructed background. A shared 38-feature design sets the sex coefficient to zero for the two models that omit sex. The native implementation agreed with direct R on all 684 attributions. This test exercises the published coefficients without imputing All of Us records. [Panel definitions](STUDY-PANELS.json)

## Independent measured-data comparison

The 2017–2018 NHANES benchmark uses physician-diagnosed asthma as recalled by the participant (MCQ010). It selects adults aged 20 or older with complete age, sex, BMI, waist circumference, smoking-history and income-to-poverty-ratio data. The self-reported race/Hispanic-origin field supplies sampling strata in this control. The regression and background sample use no survey weights. The measurements qualify software behavior; estimating US population effects requires a survey-design analysis. [NHANES data and documentation](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2017)

Of 4,304 eligible adults, 3,443 entered training and 861 entered testing. Applying the paper’s sampling targets gave 496 foreground and 245 background rows. We checked the source-style link scale and a separate inverse-logit probability control. For each scale, all 2,976 attributions matched an independent reference calculation. We used the additive formula on log odds and exhaustive enumeration of all 64 feature coalitions on probabilities. The genuine R model-object adapter reproduced the direct glmnet/kernelshap result on both scales. Each engine's 914 global and stratified summary rows across the three panels were checked against independently calculated R summaries, including the signed within-person group operation. Derived respondent rows remain private. [Numerical results](STUDY-QUALIFICATION.json)

We repeated all eight packaged model paths with the paper’s R 4.5.0, glmnet 4.1-8 and kernelshap 0.9.1. Refitting the NHANES model on the identical matrix changed the coefficients by at most 1.78 × 10⁻¹⁵ relative to glmnet 5.0. All 6,636 attributions again met the numerical tolerance, including the two actual cv.glmnet RDS checks. The dated run uses the recorded software versions and these public validation inputs. [Historical replay](STUDY-HISTORICAL.json)

The full reference census identifies one direct application, P191. P065 used DeepExplainer from a different SHAP implementation. P148 discussed SHAP without identifying this R package. [Frozen source roles](STUDY-SOURCE-ROLES.json)

## Reproducing the checks

Use a private work directory. Restore the original files under `references/` with the generation-specific commands in the reference record. Fetch the author notebook at its recorded commit and the recursive Git tree at `https://api.github.com/repos/asgarilab/SDoH-GeneticRisk-Biobank-MCA/git/trees/1067e192b0fb6182ec2f8f58bf1eb282e0090cfb?recursive=1`. [Source files, object generations and checksums](STUDY-REFERENCES.json)

```bash
set -euo pipefail
: "${SCRIPTS:?tools/literature/kernelshap}" "${JAR:?qualified OmicsMatic JAR}" "${R_LIBRARY:?kernelshap 0.9.1 library}"
export R_LIBS_USER="$R_LIBRARY" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
Rscript --vanilla "$SCRIPTS/study_prepare.R" references panels
mkdir direct
for spec in nhanes:identity nhanes:logit published:identity; do
  panel=${spec%:*}; link=${spec#*:}
  Rscript --vanilla "$SCRIPTS/study_direct.R" "panels/$panel" "$link" "direct/$panel-$link"
done
bash "$SCRIPTS/study_package.sh" "$JAR" "$R_LIBRARY" panels packaged "$(command -v Rscript)"
python3 -B "$SCRIPTS/study_verify.py" --jar "$JAR" --panels panels --direct direct --package packaged --out comparison.json
python3 -B "$SCRIPTS/study_source.py" --notebook author.ipynb --tree tree.json --pdf references/PMC13384252.2.pdf --panels panels/STUDY-PANELS.json --out source.json
```

Panel preparation uses foreign, readxl, dplyr, glmnet and jsonlite. The original prediction checks require kernelshap and glmnet. Chart geometry uses PyMuPDF and Pillow. Each output directory must be new.

For the dated replay, run `Rscript --vanilla "$SCRIPTS/study_historical.R" panels historical-panels` under R 4.5.0 with glmnet 4.1-8 and kernelshap 0.9.1. Repeat the direct, packaged and verification commands above with `historical-panels` and fresh output directories. The initial preparation supplies a private `training.tsv` for this step. Source-level and public chart results can be reproduced separately from the NHANES check.

## Storage after validation

Cleanup of the build and four Linux validation directories recovered 1,726,394,368 bytes (1.61 GiB). The source archive and reference manifests give exact versions and restore locations. The study inputs and published comparisons can be recovered using the instructions above. [Build](CLEANUP-BUILD.json) · [Native comparison](CLEANUP-NATIVE.json) · [Original runtimes](CLEANUP-ORIGINAL.json) · [Summary checks](CLEANUP-SUMMARY.json) · [Study-data checks](STUDY-CLEANUP.json)
