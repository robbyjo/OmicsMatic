# PsychAD immune-cell prediction with partial least squares

Lee and colleagues used ten-component scikit-learn PLS regression to jointly predict Braak neuropathology stage and dementia from immune-cell expression. Their 20 test folds held out entire donors. The paper presents the comparison with a neural network in Supplementary Figure 15. The authors’ project README lists scikit-learn 1.3.0, NumPy 1.24.4 and SciPy 1.10.1 among the versions tested for compatibility. The trajectory training environment does not pin the PLS runtime. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/) · [Study code](https://github.com/DiseaseNeuroGenomics/PsychADxD/tree/168c2435f9ed026b2fd38ad34681bca41853d884/7_trajectory)

## Published predictions

The authors released 148,049 immune-cell predictions from 695 donors for each model. We retained their outcome-specific missingness and their minimum of five immune cells. Braak scoring uses Pearson correlation for 685 donors. Dementia scoring uses the mean of sensitivity and specificity for 655 donors, with a threshold of 0.5. Panel b uses all 695 donors to correlate the two predicted outcomes. [Source implementation and model files](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/7_trajectory/pls.py) · [Published-prediction checks](P024-PUBLISHED-PREDICTIONS.json)

| Measure | Neural network | PLS |
| --- | ---: | ---: |
| Braak correlation | 0.55334 | 0.56463 |
| Dementia balanced accuracy | 0.65119 | 0.57778 |
| Correlation between predicted Braak and predicted dementia | 0.62621 | 0.90774 |

The final row reproduces both printed correlations to three decimal places. Panel a plots bootstrap means. The four point estimates are within 0.00130 of the heights of the printed vector bars. The public verification also records the means and standard deviations of 500 bootstrap replicates with seed 42. The original plotting code draws new resamples for each endpoint and model and does not set a seed in that routine. [Figure archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC13600946.1/41586_2025_9573_MOESM1_ESM.zip)

For Supplementary Figure 15c, we recalculated each early-stage pathway score as the deposited estimate divided by its standard error. We selected pathways with FDR below 0.05 in at least one of the four tables. For the four sign groups defined by the neural-network Braak and resilience results, all four mean model differences and all four paired Wilcoxon p-values agreed with the figure to the displayed precision. Ranking the signed differences also recovered all ten pathways in panel d. [Released pathway tables](https://media.githubusercontent.com/media/DiseaseNeuroGenomics/PsychADxD/168c2435f9ed026b2fd38ad34681bca41853d884/7_trajectory/processed_data/zenith_output_early_late.zip) · [Aggregate checks](P024-PUBLISHED-PREDICTIONS.json)

**The two public neural-prediction releases differ.** Supplementary Data 1 and the code archive agree on the observed outcomes and cell counts for all 695 donors. Their donor-level predicted Braak values correlate at 0.93443 and their predicted dementia values at 0.91470. To check Figure 15, use the separate neural and PLS H5AD model outputs used by the authors’ figure code. Supplementary Data 1 contains no parallel set of PLS predictions. [Supplementary Data 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13600946.1/41586_2025_9573_MOESM4_ESM.zip)

## Independent fits with released donor expression

Both H5AD files contain the same 695 × 17,265 matrix of donor-level mean immune-cell expression. The analysis uses all 653 donors with both observed outcomes and five or more immune cells. Each of 20 fixed folds holds out each eligible donor once. The same two-target PLS model, with ten components and training-fold centering and scaling, is fit in Java and scikit-learn 1.3.0. Columns carry their source index and symbol to distinguish three repeated gene names. [Released PLS model](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/7_trajectory/processed_data/model_output/ImmunePLS.h5ad)

The full profile uses all 17,265 columns. A second profile selects the 10,000 largest mean abundances among the training donors in each fold, with source order breaking ties. Cell-level detection percentages used in the paper are absent from these model output matrices. Both profiles use held-out donors for evaluation only. The table gives the original 1.3.0 estimates.

| Donor-level fit | Held-out Braak correlation | Dementia balanced accuracy | Correlation between predicted outcomes |
| --- | ---: | ---: | ---: |
| All 17,265 available columns | 0.60822 | 0.64782 | 0.81199 |
| 10,000 columns chosen within each training fold | 0.61381 | 0.68869 | 0.80497 |

Across all 40 fitted models, the 2,612 Java held-out predictions agreed with scikit-learn 1.3.0 to within 6.89 × 10⁻¹⁴ for all columns and 6.24 × 10⁻¹³ for the fold-selected columns. [Native comparison by fold and outcome](P024-PLS-NATIVE.json)

These results quantify the independent donor-level analyses. The different observation unit, eligibility, feature selection and fold assignments prevent direct substitution for the published cell-trained results.

**Original cell-level refit skipped.** The public H5AD files store a one-column zero placeholder in `X`. The authors’ notebook references a curated cell-count memmap, metadata with gene-detection percentages and a saved 20-fold split. Its example actually uses 5,000 genes. The paper specifies 10,000. The distributed split-generator example defaults to 10 folds. The model-defining memmap, metadata and fold file were not in the inspected study-code tree. The public RADC and MSSM CELLxGENE datasets contain 4,834,135 published barcode keys. None directly matches the 148,049 companion-table barcodes, and the public donor keys did not directly match the 695 model keys. The expression files do not include the model outcome or split columns.

**An independent public cell-level analysis is possible.** All 152 RADC and 1,042 MSSM public `donor_id` values match `DonorID` in Supplementary Table 1. The table provides the `Tier2_AD` cohort flag, Braak stage and dementia status. Among Tier 2 donors meeting the same two-outcome and five-cell criteria, RADC contributed 105 donors and 22,137 immune cells, and MSSM contributed 548 donors and 118,863 immune cells. Together these yield 653 donors and 141,000 immune cells. Counting all Tier 2 immune cells before these filters gives 148,074, compared with 148,049 cells in the archived fitted outputs. For a public refit, join on the published donor key, restrict to the documented cohort, choose and record an expression layer and training-only gene-selection procedure, and create donor-exclusive folds. This public join does not identify the authors’ original split membership. [Public input audit](P024-PUBLIC-INPUTS.json) To rerun the original cell-level fit, obtain the authorized harmonized expression, phenotype, feature-selection metadata and original split file through the study access process, and verify their source identifiers. [Public expression collection](https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f) · [Study data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/) · [Reference versions and checksums](P024-PLS-REFERENCES.json)

## Repeating the checks

Use the public source URLs and checksums in the reference record. For the commands below, place `ImmunePLS.h5ad`, `Immune.h5ad`, `zenith_output_early_late.zip` and the original publisher archives `41586_2025_9573_MOESM1_ESM.zip` and `41586_2025_9573_MOESM4_ESM.zip` in the source directory. You may use the byte-identical extracted members `published-S15.pdf` and `Immune_model_predictions.csv` in place of those publisher archives. Output destinations must be new directories. The published figure check requires h5py, NumPy, SciPy, PyMuPDF and scikit-learn. For the two refits, use the pinned numerical versions in the reference record.

```sh
python tools/literature/scikit-learn/p024_pls_study.py published --source references --out figure-check
python tools/literature/scikit-learn/p024_pls_study.py refit --source references --features all --jar omicsmatic.jar --out all-donor-features
python tools/literature/scikit-learn/p024_pls_study.py refit --source references --features top10000 --jar omicsmatic.jar --out selected-donor-features
```

The public identifier audit needs `h5py`, `requests`, NumPy, `ImmunePLS.h5ad`, the supplementary immune prediction CSV, and `PsychAD_SupplementaryTable1.csv` from publisher archive `41586_2025_9573_MOESM3_ESM.zip`. Either extracted CSV or its original publisher ZIP is accepted. The audit reads the required public HDF5 byte ranges over HTTPS.

```sh
python tools/literature/scikit-learn/p024_pls_public_inputs.py --source references --out public-input-audit.json
```
