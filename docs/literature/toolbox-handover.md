# Omics toolbox handover, 15 December 2026

The three-year catalog includes 250 papers from Nature (66), Nature Genetics (104) and AJHG (80). It records 3,859 uses across 3,625 paper–tool pairs and 937 labels. Observation rows link the described operation to an article, supplement or released analysis code. [Papers and tool use](catalog-20261215/README.md)

## Implementation and publication

The integrated toolbox has qualified operations for 535 labels, including 275 native Java and 260 upstream-adapter labels. Another 19 entries are aliases of qualified families. The status table lists 106 missing labels and 205 awaiting project review. [Catalog status](catalog-20261215/implementation-status.tsv)

Public main contains 449 of the 535 recorded implementation paths in this snapshot. The remaining 86 labels have an implementation in the integrated project. The linked queue lists their source paths and paper counts. Publish their code, dependencies and regression tests together and verify the normal command from a clean public checkout. Path availability here measures source publication. Each operation’s guide specifies its validated scope. [Public-source backlog](public-source-backlog-20261215.tsv)

GeneOverlap now implements pairwise and matrix comparisons plus an adapter to the original Bioconductor package. The three papers report different levels of detail about version and background. [Command and warnings](../geneoverlap.md) · [Comparison with upstream](geneoverlap/QUALIFICATION.md)

R stats now has a public command for the 40-paper catalog label. The native group comparison fits Gaussian common-mean and group-specific models with optional prior weights. Specify the ANOVA test and dispersion when comparing historical results. [R stats commands](../r-stats.md) · [Diabetes GWAS](https://doi.org/10.1038/s41586-024-07019-6)

## Priorities for new integrations

A full-text screen covered all 311 missing or unreviewed labels. Methods review identified the operations below. Paper counts exclude ordinary word matches and unrelated software with the same name.

| Tool | Papers | Operation to qualify |
| --- | ---: | --- |
| GRNBoost2 | 4 | Compare the Arboreto network-inference step with existing pySCENIC and SCENIC+ coverage. [P100](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695644/) · [P145](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553309/) · [R016](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364720/) · [R021](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) |
| GLnexus | 3 | Verify joint genotypes and the DeepVariant preset against version 1.4.1. [P152](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549045/) · [R029](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179413/) · [R032](https://pmc.ncbi.nlm.nih.gov/articles/PMC12987547/) |
| Pegasus | 3 | Verify QC, count normalization and PCA against 1.7.0 and the separately reported 1.8.1 QC implementation. [P021](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600939/) · [P024](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/) · [P104](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649572/) |
| CytoTRACE | 2 | Verify differentiation-score orientation, filtering and smoothing. [P094](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649600/) · [R021](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) |

**Runtime prerequisites.** Cell Ranger was excluded by request. MaxQuant and MSFragger execution remains pending a licensed installation. CIBERSORTx users supply their own license and private runtime configuration. Preserve the original tool and edition in the catalog when a run is skipped. Inspect the command’s warning file for the required installation, input or reference.
