# How two human studies used inferCNV

## Slide-tags melanoma, Nature

The authors ran inferCNV 1.3.3 separately on single-nucleus RNA sequencing and the RNA assay from a multiome experiment. They used CellBender-corrected counts and all annotated non-tumour cell types as reference groups. They set the expression cutoff to 0.1, clustered by group, enabled denoising and the HMM, and reported 60 threads. Figure 4d and Extended Data Figure 8f show the chromosome 6 profiles of two spatially separated tumour clusters. The article identifies GRCh38 and omits the exact gene-order file. [Paper and figures](https://doi.org/10.1038/s41586-023-06837-4) · [Conventional RNA study](https://singlecell.broadinstitute.org/single_cell/study/SCP2171) · [Multiome study](https://singlecell.broadinstitute.org/single_cell/study/SCP2176)

## Duplication 15q cortex, AJHG

The Methods name inferCNV 1.14.2 and describe default parameters. The Results report a six-state hidden Markov model and enrichment of high-dosage states in dup15q versus non-dup15q autism samples (chi-square *P* < 0.001). The original package defaults to `HMM=FALSE`. Reconstructing the reported operation requires enabling the HMM. The paper does not supply its cell-by-state table or enough settings to reproduce that test from the supplement. Original participant data require authorized access. [Paper and supplementary materials](https://doi.org/10.1016/j.ajhg.2024.07.002) · [Primary source census](literature/infercnv/SOURCE-ROLES.json)

Supplementary Figure S5A shows a continuous relative-expression heatmap. Its caption identifies control nuclei above the divider and dup15q nuclei below it. Reading the original colour scale, 2.65% of the displayed control pixels and 20.84% of the displayed dup15q pixels were nearest a warm swatch. These percentages describe displayed pixels. The paper used different groups and a discrete endpoint for its HMM test. The authors also named NGCHM 0.13.0 and infercnvNGCHM 0.1.1 for visualization. [Figure extraction and sensitivity checks](literature/infercnv/P225-PUBLISHED-ENDPOINTS.json) · [Reproducible extraction](../tools/literature/infercnv/verify_dup15q.py)
