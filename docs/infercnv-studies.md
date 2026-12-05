# How two human studies used inferCNV

## Slide-tags melanoma, Nature

The authors ran inferCNV 1.3.3 separately on single-nucleus RNA sequencing and the RNA assay from a multiome experiment. They used CellBender-corrected counts and all annotated non-tumour cell types as reference groups. They set the expression cutoff to 0.1, clustered by group, enabled denoising and the HMM, and reported 60 threads. Figure 4d and Extended Data Figure 8f show the chromosome 6 profiles of two spatially separated tumour clusters. The article identifies GRCh38 and omits the exact gene-order file. [Paper and figures](https://doi.org/10.1038/s41586-023-06837-4) · [Conventional RNA study](https://singlecell.broadinstitute.org/single_cell/study/SCP2171) · [Multiome study](https://singlecell.broadinstitute.org/single_cell/study/SCP2176)

Public reprocessed data retain 4,804 conventional RNA nuclei and 2,535 multiome nuclei. The paper reports 4,804 and 2,529 respectively. The integer count layers have median library sizes of 2,253 and 5,235 UMIs, compared with 2,110 and 5,228 in the paper. For the reconstruction, the gene positions use GRCh38 GENCODE v32. Independently reading the original heatmaps shows a lower chromosome 6 signal in tumour cluster 1 in both assays. The primary figures provide the direction of the contrast. They do not provide the fitted gene-by-cell values. [Cohort and count reconciliation](literature/infercnv/P039-INPUTS.json) · [Original figure measurements](literature/infercnv/P039-FIGURES.json) · [Versioned reference files](literature/infercnv/P039-REFERENCES-GCS.json)

The continuous signal immediately before HMM decoding was lower on chromosome 6 in tumour cluster 1 in both full reprocessed assays. Mean cluster 1 minus cluster 2 differences were −0.02552 across 358 genes for conventional RNA and −0.03264 across 571 genes for multiome RNA. This intermediate result comes from inferCNV 1.3.3 on R 4.2.3. The historical R 4.0.5 posterior comparisons are separate. [Intermediate measurements and scope](literature/infercnv/P039-PRE-HMM.json)

### Whole-assay reconstruction with the historical runtime

Both assays completed with the original inferCNV 1.3.3 package on R 4.0.5, using four workers per fit, seed 3241 and the default Bayesian normal-probability cutoff of 0.5. Each direct R fit had an independent packaged CLI counterpart. The comparisons checked cell identifiers, gene order and reference and tumour group assignments before testing every fitted value. Each pair also produced byte-identical exported HMM tables before and after Bayesian filtering. [Conventional RNA comparison](literature/infercnv/P039-CONVENTIONAL-AGGREGATE.json) · [Multiome RNA comparison](literature/infercnv/P039-MULTIOME-AGGREGATE.json)

| Assay | Genes × nuclei | Exact fitted values | Regions before → after Bayesian filtering | Gene calls after filtering | Mean chromosome 6 signal, tumour 1 minus tumour 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Conventional RNA | 6,733 × 4,804 | 32,345,332 | 56 → 51 | 4,526 | −0.0185 across 358 genes |
| Multiome RNA | 10,160 × 2,535 | 25,755,600 | 104 → 101 | 8,611 | −0.0287 across 571 genes |

**Independent posterior draws varied.** The largest absolute difference in a cell-state probability was 0.0273 for conventional RNA and 0.0258 for multiome RNA. The most probable state changed for 2 of 28,587 conventional and 10 of 44,996 multiome cell–region pairs. The probability of the normal state crossed 0.5 for four multiome pairs and zero conventional pairs. All 160 regional removal decisions agreed. Use the aggregate errors when judging numerical reproducibility of an individual posterior probability. [Posterior comparison code](../tools/literature/infercnv/p039_posterior.R)

Both fitted contrasts reproduced the lower chromosome 6 signal in tumour cluster 1 seen in their respective figures. Agreement with the paper can be assessed at this directional level. Individual fitted matrices, posterior draws and genome intervals remain in the private study archive. [Study figures](literature/infercnv/P039-FIGURES.json) · [Private archive recovery](literature/infercnv/P039-RESULTS-RETENTION.json)

**Earlier runtime failure.** The four R 4.2.3 attempts stopped when the historical package assigned character region identifiers to an S4 factor slot. Use the tested R 4.0.5 runtime to obtain the historical Bayesian fit. The earlier runs retain their pre-Bayesian results separately. [Runtime installation and CLI](infercnv.md)

## Duplication 15q cortex, AJHG

The Methods name inferCNV 1.14.2 and describe default parameters. The Results report a six-state hidden Markov model and enrichment of high-dosage states in dup15q versus non-dup15q autism samples (chi-square *P* < 0.001). The original package defaults to `HMM=FALSE`. Reconstructing the reported operation requires enabling the HMM. The paper does not supply its cell-by-state table or enough settings to reproduce that test from the supplement. Original participant data require authorized access. [Paper and supplementary materials](https://doi.org/10.1016/j.ajhg.2024.07.002) · [Primary source census](literature/infercnv/SOURCE-ROLES.json)

Supplementary Figure S5A shows a continuous relative-expression heatmap. Its caption identifies control nuclei above the divider and dup15q nuclei below it. Reading the original colour scale, 2.65% of the displayed control pixels and 20.84% of the displayed dup15q pixels were nearest a warm swatch. These percentages describe displayed pixels. The paper used different groups and a discrete endpoint for its HMM test. The authors also named NGCHM 0.13.0 and infercnvNGCHM 0.1.1 for visualization. [Figure extraction and sensitivity checks](literature/infercnv/P225-PUBLISHED-ENDPOINTS.json) · [Reproducible extraction](../tools/literature/infercnv/verify_dup15q.py)
