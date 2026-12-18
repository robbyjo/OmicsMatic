# Omics and GWAS methods in 250 papers

The December 15, 2026 edition contains 66 papers from *Nature*, 104 from *Nature Genetics* and 80 from the *American Journal of Human Genetics*. First publication had to fall between December 15, 2023 and December 15, 2026, inclusive. The selected articles span December 18, 2023 through October 2, 2026. [Bibliography](papers.tsv)

The methods table describes 4,174 observations across 997 software, method and resource labels and 3,823 distinct paper–label pairs. Join the files by paper_id or tool_id. A paper can contribute several observations for a tool when the source documents different uses or editions. Each observation links to its article, supplementary document or released analysis code. [Paper methods](tool-uses.tsv)

A blank version field means the primary observation does not establish a release. The edition table supplies 125 separate citations. P013 reference 92 cites seqPattern 1.16.0. The Methods paragraph leaves the version unspecified, so the citation is stored separately from the primary observation. Its observation_row counts methods-table data rows from one, excluding the header. The source type pdf-visual identifies text read directly from a PDF page whose letters are rendered as outlines. [Additional version evidence](version-evidence.tsv)

The implementation index records 480 labels with validated native operations, 390 with validated upstream adapters and 23 validated names for operations shared with another label. Counts describe the cumulative project checkout. Check the documented command and prerequisites for the operation you need. Users supply their own licenses and permitted runtimes for restricted software. [Implementation index](implementation-status.tsv)

R046 adds a human single-cell study of intestinal health and inflammatory disease. P030’s December 14, 2023 publication remains in the preceding edition. [R046 article](https://pubmed.ncbi.nlm.nih.gov/39567783/) · [December 14 catalog](../catalog-20261214/README.md)

## GWAS models and sample checks

The [cell atlas guide](../../omics-integration.md) connects P040 and R046 to phenotype and graph summaries, QC, trajectory preparation, gene annotation, deconvolution, batch metrics and plots. It distinguishes the paper’s scIB version from the package used by the released notebook.

The [family and genetic model guide](../../gwas-models-family.md) covers sibling IBD, cohort assignment, gene and SNP heritability, and the training and testing of expression predictors. It describes required inputs and the limits of each comparison.

The [GWAS reference guide](../../gwas-reference.md) documents R010’s LDscore and LDstore naming difference, reference panel filtering, signed dosage correlations, GWAS Catalog queries, family heritability and PICS fine-mapping.

The [trait prediction guide](../../trait-prediction.md) covers BrainXcan, GEM, PRSmix+, plsRglm and ConsensusClusterPlus. It separates the published analyses from the tested prediction, interaction and clustering steps.

The [cis association guide](../../cis-associations.md) links the public colocalization comparison, two cis-MR adapters, MegaPRS weights and the existing binary GCTA route. It also summarizes ten population and genomic analysis commands.

The [quantitative workflows](../../quant-methods.md) compare growth models, multiple imputation, robust eQTL fits, high-precision tails and multinomial associations. The two lcmm releases and the disagreement between the robustbase citation and the released MASS code are recorded separately.

The [trait evidence guide](../../trait-evidence.md) covers ten additional public paths. The expression study reports car, while its released scripts call anova on fitted linear models. See the guide for separate F and likelihood-ratio tests. The SelectSim simulation step remains under review.

The [GWAS guide](../../gwas-models.md) covers native power calculations and lassosum2, the original winnerscurse bootstrap, CC-GWAS, EMMAX, IRanges and both VerifyBamID versions. Check the logistic optimizer and runtime warnings before interpreting results.

## Quantitative trait models

The [trait models guide](../../trait-models.md) covers GenABEL, Haploview, DAVID and the original MPH runtime alongside native methods for GREML-LDMS and one-step Haseman–Elston regression.

## Tissue and cohort workflows

See the [cohort methods guide](../../cohort-workflows.md) for human tissue region assignment, negative-binomial counts, Cellpose, AmpliconClassifier and FreeBayes. Check the data, versions and reported limitations for each operation.

## Human association studies

See the [human GWAS methods guide](../../human-panels.md) for the variance tests, paired fixed and random-effects analyses, MR-PCA, metabolite processing, colocalization and regional association plots.

## Panel models

The [regression and study comparison guide](../../panel-models.md) covers glmnet, logistf, GenomeStudio exports, entropy balancing, predictor importance and ancestry-specific forest plots. Read the verification notes before treating a study record as evidence of support for a particular analysis.

## Reference comparisons

The [reference commands](../../reference-workflows.md) cover cohort selection, effective genetic test counts, population linkage disequilibrium, cancer cohort queries and human chromatin peak comparisons. Read the study guides for [cBioPortal](../reference-workflows/CBIOPORTAL.md), [LDlink and LDlinkR](../reference-workflows/LDLINKR.md) and [the MACS family](../reference-workflows/MACS2.md). The MACS and MACS2 rows overlap. Count distinct articles when summarizing this family.

The [statistical methods](../../statistical-workflows.md) cover 17 labels across [43 papers](../statistical-workflows/PUBLIC-STUDY-USES.md). The [additional sources](../statistical-workflows/CATALOG-SOURCES.json) identify new article paragraphs, supplementary pages and released analysis code. The [published table checks](../statistical-workflows/NATIVE.md) explain the R022 column ambiguity and the separate comparison of sex-specific results.

AnnData has five public commands for working with H5AD matrices. The study crosswalk describes the 29 cataloged uses and the evidence for each one. [AnnData commands](../anndata/README.md) · [Methods in 16 papers](../anndata/PUBLIC-STUDY-USES.md)

For the 870 validated native or upstream-adapter labels, the implementation index also reports source publication. Its 864 source links open the recorded command, guide or implementation file on GitHub main. The other 6 labels are listed in the [publication backlog](../public-source-backlog-20261215.tsv). A dash marks an unavailable link. An empty publication status identifies a label outside those two validation categories.
