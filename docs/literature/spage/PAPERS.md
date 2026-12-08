# SpaGE in P009

Sun et al. used SpaGE to predict missing genes before applying mouse brain ageing clocks to other datasets. They also used SpaGE within TISSUE to evaluate expression imputation in the subventricular zone (SVZ). A normalized-text scan of all 250 primary articles located both uses in P009. The Methods and the method citation R104 are indexed in the source audit. [Paper](https://doi.org/10.1038/s41586-024-08334-8) · [Source roles](SOURCE-ROLES.json)

## Transferring a clock to a different gene panel

Each of the 14 deposited cell-type clocks has 300 coefficients. Comparing the fitted models with Supplementary Table 10 recovered all 4,200 coefficients to within 9.77 × 10⁻¹⁵. Three author notebooks independently expose 156 rows from Supplementary Table 12. All 468 printed effect sizes and interval endpoints agree with the workbook. Of 56 contrasts shared by the main and mean-imputation worksheets, 53 have the same direction and the median absolute change is 0.125 months. Some datasets in the main worksheet measured the complete clock panel. [Fitted clock release](https://github.com/sunericd/SpatialAgingClock/tree/2b832f43da5c9426f246178a557d0b688e4b0546/spatialclock/clocks) · [Supplement and notebook comparison](STUDY-PUBLISHED.json) · [Mean-imputation notebook](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/4C_mean_imputation_alternative.ipynb)

The released clock code smooths expression within a mouse and cell type. It generates 100 pooled profiles per training mouse by drawing 20 cells with replacement. The caller passes 15 principal vectors and the missing clock genes to SpaGE. The upstream code retains vectors with cosine similarity above 0.3 and predicts with up to 50 neighboring expression profiles. The clock reorders the measured and imputed columns together, then sets negative entries in the **entire** clock input to zero. The Allen analysis consumes the external scaled measurements and calls the fitted regression without applying its training scaler. The deposited script and the packaged original both support checking the RNG state left by the last pseudocell draw. [Clock code](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/clock_prediction.py) · [Original study SpaGE implementation](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/SpaGE) · [Intervention notebook](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/4A_application_to_interventions.ipynb)

### Independent reanalysis of the deposited mouse data

The complete T-cell and oligodendrocyte precursor cell (OPC) populations were extracted from the P009 coronal dataset and from both Allen et al. aging and LPS deposits. For each cell type, all 300 reconstructed training gene means agree with the original release within 4.45 × 10⁻¹⁶. Each query measured 75 clock genes, leaving 225 to predict, matching the authors' executed notebook. The direct replay used the study's SpaGE code and reported numerical dependency versions, including scikit-learn 1.2.2. The packaged original used the source-identical predictor core with scikit-learn 0.24.2. Both and native Java received identical expression matrices and the saved NumPy MT19937 state. [P009 matrices](https://zenodo.org/records/13883177) · [Allen et al.](https://doi.org/10.1016/j.cell.2022.12.010) · [External mouse data](https://cellxgene.cziscience.com/collections/31937775-0602-4e52-a799-b6acdd2bac2e) · [Numerical comparisons](STUDY-PACKAGE.json)

| Mouse cell type | P009 cells from 20 mice | Training pseudocells | Allen aging cells | Allen LPS cells | Missing-gene predictions | Largest Java vs direct difference |
|---|---:|---:|---:|---:|---:|---:|
| T cell | 1,042 | 2,000 | 210 | 207 | 93,825 | 2.22 × 10⁻¹⁵ |
| OPC | 35,452 | 2,000 | 9,637 | 8,274 | 4,029,975 | 2.66 × 10⁻¹⁵ |

Every assembled cell-by-gene value agrees with direct reordering and flooring of that implementation's own predictions. On the same input, the largest Java versus direct age difference across both cell types is 7.11 × 10⁻¹⁵ months. Predictive accuracy has a different denominator. With each of three measured genes withheld in turn, Spearman correlations between predicted and measured expression were 0.376, 0.00146 and 0.345 for Acta2, Il10 and Vtn in T cells, and −0.0476, 0.131 and 0.110 in OPCs. The 225 absent query genes have no measured expression in the query panel for this check. [Held-out and assembly results](STUDY-PACKAGE.json)

**Old OPCs showed a reconstructed LPS–control age difference of +4.37 months** across 2,427 LPS cells from three mice and 3,454 control cells from five mice. Resampling whole mice within condition 1,000 times gave a 95% interval of 3.16–5.10 months. The original table reports +4.56 months (3.69–5.15). The 0.190-month difference compares two cohort reconstructions. The authors' exact combined preprocessed input and bootstrap random state were unavailable. For this replay, the two deposited cohorts were smoothed separately within donor, and the interval used seed 719. The authors did not report the T-cell comparison in that old-LPS panel. [Published estimates](STUDY-PUBLISHED.json) · [Reconstructed estimates](STUDY-PACKAGE.json)

The complete OPC query contained 985,502 negative measured values after smoothing. The imputed values were all nonnegative. Flooring only imputed values gave +4.71 months. Using the authors' alternative training-mean branch, which does not floor the assembled matrix, gave +4.35 months. This sensitivity quantifies how handling the measured columns changes the reconstructed contrast. [Sensitivity results](STUDY-SENSITIVITY.json)

## SpaGE within TISSUE

The SVZ code runs SpaGE alongside other predictors and uses 10-fold calibration. Its SpaGE settings depend on the cell and gene counts. The archived quality-control notebook supplies a histogram containing 206 finite gene correlations and prints two proportions from Bonferroni-adjusted near-versus-far variability comparisons. Digitizing the original histogram and resolving both proportions yields 52 of 206 genes for neural stem cell neighborhoods and 16 of 206 for T-cell neighborhoods. These are counts from the deposited notebook. A per-gene refit requires the SCPI expression and calibration file referenced by the notebook, which the audited data and code releases do not supply. [Quality-control notebook](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/6B_cellular_proximity_imputation_QC.ipynb) · [TISSUE source used by P009](https://github.com/sunericd/spatial_aging_clocks/tree/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/scripts/imputation) · [Histogram and denominator audit](STUDY-TISSUE.json)

## Recovering the study checks

The reference receipt lists all eleven immutable objects with their GCS generation, size, SHA-256 and original source. It includes six HDF5 expression slices and the unchanged original supplementary archive. The two Git tree manifests pin the fitted clocks and original notebooks. The private archive on the authorized Linux host retains study inputs, source files and full fitted outputs. [Reference generations](STUDY-REFERENCES.json) · [Private recovery and inventory checksum](STUDY-PRIVATE-RETENTION.json)

For a fresh replay, restore the published study inputs, prepare and fit each cell type, then run the package comparator. Point `STUDY` to a new directory and `JAR` to the qualified Java artifact. Use the recorded numerical Python dependencies and the installed original SpaGE runtime. The historical clock environment lists Python 3.10.0, NumPy 1.22.4, pandas 1.5.3, SciPy 1.10.1 and scikit-learn 1.2.2. The bootstrap state captured during preparation is an input to both predictor implementations.

```bash
python tools/literature/spage/study_restore.py "$STUDY" docs/literature/spage/STUDY-REFERENCES.json
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for cell in T-cell OPC; do
  python tools/literature/spage/study_clock.py "$STUDY" prepare "$cell"
  python tools/literature/spage/study_clock.py "$STUDY" direct "$cell"
  python tools/literature/spage/study_package.py "$STUDY" "$cell" "$JAR"
done
python tools/literature/spage/study_summary.py "$STUDY"
python tools/literature/spage/study_published.py "$STUDY"
python tools/literature/spage/study_sensitivity.py "$STUDY"
python tools/literature/spage/study_tissue.py "$STUDY"
```
