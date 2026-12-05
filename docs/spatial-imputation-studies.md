# Spatial gene imputation and cell-type mapping

| Study | Software | Analysis in the paper |
| --- | --- | --- |
| Mouse brain ageing clocks (P009) | Tangram 1.0.3 and SpaGE | Predicted unmeasured expression from dissociated single-cell references for the MERFISH cells. The analysis required a significant TISSUE test and agreement in effect direction across both predictors for differential genes. |
| Mouse brain ageing clocks (P009) | TISSUE 0.0.2 | Calibrated prediction uncertainty and tested differential expression and gene signatures. The authors specify 10 folds, four gene groups, one cell group and 100 multiple imputations for testing. |
| Mouse brain ageing clocks (P009) | SpaGE | Also filled missing clock genes in external spatial datasets using the training expression reference and 15 principal vectors. For this operation, negative predictions were set to zero. The authors give a source access date of September 1, 2022. |
| Human facial development atlas (P094) | Tangram | Calculated cell-type scores for Visium spots using a section-matched single-cell reference from the same sample when available. Three author notebooks select markers, map clusters over 500 epochs and project the cleaned cell-type labels. The authors used CellTypist for Stereo-seq cell annotations. |

For P009, the study distinguishes the T-cell reference (8,170 genes) from the reference used for the other cell types (12,719 genes). Its external-clock and uncertainty-aware analyses make different choices about the training expression and the output under test. Exact replay requires those choices, the imputation folds and the selected spatial and reference cells. [Mouse study methods](https://www.nature.com/articles/s41586-024-08334-8) · [Authors’ imputation QC notebook](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/6B_cellular_proximity_imputation_QC.ipynb)

For P094, recover the section-specific spots, marker selections, single-cell annotations and reference matrices for comparison with the deposited notebook outputs. The A1, B1 and D1 notebooks each call Tangram's cluster-mapping and annotation-projection functions. The paper gives no Tangram version for these scores. [Facial atlas methods](https://doi.org/10.1038/s41588-026-02748-y) · [Authors’ three Visium notebooks](https://github.com/TBouderlique/human_face_development/tree/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/visium)

**Implementation remains open for all three tools.** These records document study usage. Their original software runs still need comparison against the project commands and study outputs. [Article passages and hashes](literature/spatial-imputation/SOURCE-ROLES.json)
