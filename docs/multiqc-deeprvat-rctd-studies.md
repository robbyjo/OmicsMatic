# Six paper-specific tool uses

| Tool | Study | What the authors did |
| --- | --- | --- |
| MultiQC | P032 | The bulk RNA-seq workflow used MultiQC 1.9 alongside FastQC and RSeQC for per-sample quality metrics. [Nature paper](https://doi.org/10.1038/s41586-024-08314-y) |
| MultiQC | P050 | The authors attributed raw read-quality assessment to FastQC and MultiQC. [Nature paper](https://doi.org/10.1038/s41586-023-06821-y) |
| DeepRVAT | P154 | The developers used six models per fold across five folds to derive per-gene impairment scores. They produced scores for 307,560 additional UK Biobank participants and tested associations using SEAK or REGENIE. [Nature Genetics paper](https://doi.org/10.1038/s41588-024-01919-z) |
| DeepRVAT | P141 | The RareEffect comparison used the published 30-model ensemble. The supplement reports 133,125 participants for estimating DeepRVAT gene weights, 314,198 for training the other methods and a shared test set of 33,125. The tested phenotypes had been included in pretraining. [Nature Genetics paper](https://doi.org/10.1038/s41588-026-02705-9) · [Pinned supplement](literature/deeprvat/P141-REFERENCE-GCS.json) |
| RCTD | P055 | The mouse brain atlas used regional references, a modified OSQP solver, revised candidate filtering and an atlas-specific assignment score to map 1,937 nuclear clusters across more than 1.7 million Slide-seq beads. [Nature paper](https://doi.org/10.1038/s41586-023-06818-7) |
| RCTD | P117 | The adrenal atlas used spacexr 2.2.1 in full mode for low-resolution Visium spots and doublet mode for high-resolution segmented cells. The number 69 following the version in the typeset Methods refers to a citation. [Nature Genetics paper](https://doi.org/10.1038/s41588-026-02737-1) |

The catalog counts direct applications. P204 mentions DeepRVAT’s seed-gene idea as a future direction. The paper has no DeepRVAT run to count. In P141, the main Results describe five phenotypes overall, while Supplementary Note 2 specifies the protocol for three cholesterol phenotypes. [DeepRVAT sources](literature/deeprvat/SOURCE-ROLES.json) · [MultiQC sources](literature/multiqc/SOURCE-ROLES.json) · [RCTD sources](literature/rctd/SOURCE-ROLES.json)
