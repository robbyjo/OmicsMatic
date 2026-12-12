# SysVI single-cell integration

250 papers · 620 distinct names · 452 validated families (191 native, 261 upstream) · 3,152 documented observations · 132 missing article-text labels.

Using GSE292137, the combined 100-epoch model used 3,072 nuclei for training and validation and embedded 77,342 nuclei. The 5- and 30-epoch models each embedded 12,682 nuclei selected by a glutamatergic marker screen. Java and independent original-runtime fits had a maximum absolute difference of approximately 0.0000114 across 1,540,590 full-cohort latent coordinates. The authors’ fitted checkpoint and latent coordinates were unavailable for direct comparison. In a separate mouse–human pancreas tutorial, the Java encoder agreed with the original model within 0.000004 across all 150,000 latent coordinates. The adapter trains the original scvi-tools SysVI model, saves its checkpoint and computes posterior-mean embeddings for reference and query cells. The native Java encoder applies exported weights and the training batch and covariate mappings to normalized H5AD inputs.

**Warnings and required actions**

Supply normalized expression for every training gene and the registered batch and covariate columns. Use a matching upstream Python environment for fit or embed, and a fitted encoder for Java inference. For SKIP3 supply the missing file, runtime or device. For FAIL2 correct the reported identifiers, category, model configuration or numerical inputs, then retry in a fresh directory.

[Command and comparison results](../../literature/sysvi/ORIGINAL.md)

---

# CLUMPP alignment of ancestry estimates

250 papers · 620 distinct names · 451 validated families (191 native, 260 upstream) · 3,152 documented observations · 133 missing article-text labels.

Five fresh ADMIXTURE fits per K were aligned for 36 Armenian participants at K=2 through K=5. Native and original CLUMPP agreed on all 504 consensus coefficients for the fixed input order and for a search of all 120 orders. The public genotypes yielded 199,597 pruned variants, compared with 199,955 reported in the article. The authors’ original Q matrices were absent from the examined files. All aligned labels matched the original program on 59 public 1000 Genomes Q matrices with 2,426 rows each. The Java command aligns replicate Q matrices and averages their aligned coefficients. It supports FullSearch, Greedy and LargeKGreedy, G and G-prime, run-order selection and population-size weighting. An adapter also runs the original executable. P180 does not specify the search, objective or run order.

**Warnings and required actions**

Supply replicate Q matrices from one K and the same individuals. Include sample identifiers to reconcile different row orders. Inspect the pairwise scores for runs with distinct solutions, and check the reported warnings for renormalized Q rows. For an undefined similarity, select a supported whole-matrix G-prime analysis. For SKIP3 supply the missing files or configured upstream executable. For FAIL2 correct the indicated matrix, sample IDs or search setting and use a fresh output directory.

[Command and comparison results](../../literature/clumpp/NATIVE.md)

---

# SPRINTER clone proliferation in human tumors

250 papers · 620 distinct names · 450 validated families (190 native, 260 upstream) · 3,152 documented observations · 134 missing article-text labels.

All 11,504 observed counts, fractions and ratios matched an independent calculation across seven analyses. The released lung cancer table contains 14,994 cells. Its 9,713 assigned cells include 5,977 G1, 2,184 S and 1,552 G2 cells. Another 5,281 cells have no assigned clone. For breast and ovarian cancer, the authors’ 475 reported G2/S entries agree with the medians of their released bootstrap ratios. The Java command reports the ratio of observed cell counts. Java counts G1, S and G2 cells within each annotated sample and clone. It reports the observed S, G2 and S + G2 fractions and G2/S ratio. Inferring copy numbers, clones and phases from genomic read counts remains pending.

**Warnings and required actions**

Supply one annotation row per cell and preserve each sample's clone identifiers. Inspect the counts of unassigned cells and unresolved phases before interpreting the fractions. Read G2/S as undefined when both counts are zero and infinite when only S is zero. For SKIP3 supply the missing file or licensed runtime named in the warning. For FAIL2 correct the reported schema, duplicate cell ID or upstream error and retry in a fresh output directory.

[Command and comparison results](../../literature/sprinter/NATIVE.md)

---

# Spyrrow communication in human lymphoma

250 papers · 620 distinct names · 450 validated families (190 native, 260 upstream) · 3,152 documented observations · 134 missing article-text labels.

With the six original assay panels, Java reproduced all 113,990 released lymphoma demo cell pairs and all 259,897,200 archived numeric values exactly. The P167 plotting functions remain pending. Figure 2g uses cell boundaries and cell-type or niche labels. Figures 3f and 5j also require the individual RNA locations, target genes and selected cell states. Match the public GSE289194 polygons and transcript coordinates by slide, field of view and cell.

**Warnings and required actions**

Run each spatial coordinate system separately and supply its units and distance threshold. Distinct cells at the same coordinates can pair. The source graph excludes self pairs and the distance boundary. For the deposited graph, use --graph p167 with the reported 200-pixel radius. Use exact expression and reference gene names and check skipped rows and nonfinite scores. To run the original function, supply the interpreter and dependencies in the guide. For SKIP3 restore the named input or runtime. The iTALK reference export requires base R. If Rscript is unavailable, install base R or supply its executable with --rscript. For FAIL2 correct the reported data or threshold and retry in a new directory.

[Command and comparison results](../../literature/spyrrow/README.md)

---

# Partial least squares regression

250 papers · 620 distinct names · 449 validated families (189 native, 260 upstream) · 3,152 documented observations · 136 missing article-text labels.

Java reproduced all 24 plotted P014 metabolite sample positions and all 20 published VIP scores. In P024, 2,612 held-out predictions on released donor-level expression agreed with scikit-learn 1.3.0 within 6.24 × 10⁻¹³.

**Warnings and required actions**

For PLS-DA, record the numeric coding of each class. Use training observations to fit the scaling and components before evaluating held-out observations. In 1.3.0 and 1.3.2 the coefficients act on standardized predictors when scaling is enabled. In 1.7.1 the coefficients act on centered predictors. Inspect iteration-limit warnings and undefined VIPs for constant responses. For SKIP3 restore the named matrix or select an interpreter containing the requested scikit-learn release. For FAIL2 correct the reported sample, feature or component setting and rerun in a fresh output directory.

[Command and comparison results](../../literature/scikit-learn/PLS.md)

---

# P003 chromatin structure t-SNE

250 papers · 620 distinct names · 449 validated families (189 native, 260 upstream) · 3,152 documented observations · 136 missing article-text labels.

Java t-SNE embedded all 15,453 distinct HFFc6 regions and shared 99.26–99.95% of the 30 nearest mapped neighbors with three matching scikit-learn refits. The original-runtime adapter reproduced all 92,718 reference coordinates. Figure 4f gene counts differed under the reconstructed thresholds.

**Warnings and required actions**

For P003 supply one row per genomic region with RAD, LAF, TransAB, RG, SpD and ICP, and standardize each feature once. Use perplexity 80, 300 iterations and seed 123. Report the selected scikit-learn release, initialization and learning rate because the paper omits them. Inspect neighborhood preservation and the recorded iteration status before interpreting clusters. For SKIP3 restore the named input or select an interpreter containing the requested release with --python. For FAIL2 correct the reported problem and retry in a fresh output directory.

[Command and comparison results](../../literature/scikit-learn/TSNE.md)

---

# NumPy allele frequency and signed LD

250 papers · 620 distinct names · 449 validated families (189 native, 260 upstream) · 3,152 documented observations · 136 missing article-text labels.

For P204, Java agreed with the authors' example for 300 allele frequencies and 90,000 signed LD entries. In an independent 2,504-person LDLR reference, all 1,457 allele counts and all reported frequencies agreed at publication precision. The 390,865-participant UK Biobank analysis remains access-controlled.

**Warnings and required actions**

Preserve variant order and allele coding when combining signed LD with effect estimates. Inspect the called-sample counts, undefined correlations and any identity completion. Check the missing-dosage policy before interpreting the matrix. For SKIP3 restore the named input or supply a NumPy 1.23.5 interpreter with --python. For FAIL2 correct the input or sample selection and use a fresh output directory. The 390,865-participant UK Biobank refit was skipped because the study genotypes and harmonized inputs require controlled access.

[Command and comparison results](../../literature/numpy/P204.md)

---

# Regression with statsmodels

250 papers · 620 distinct names · 449 validated families (189 native, 260 upstream) · 3,152 documented observations · 136 missing article-text labels.

Native Java recovered all 33,543 reported blood-trait p-values to publication precision under the documented OLS rank assumption. For the ATLAS enrollment study, all 183 published odds ratios and their 95% interval endpoints fit within the ranges allowed by the public tables. Two default-fit p-values remain outside the specified tolerance.

**Warnings and required actions**

Supply the observed design for refitting. For summary inference, check the reference distribution, degrees of freedom and publication rounding. Inspect rank, separation and convergence warnings. For SKIP3 restore the missing input or select a matching interpreter with --python. For FAIL2 check the named model and rerun into a fresh output directory.

[Command and comparison results](../../literature/statsmodels/README.md)

---

# HPRep concordance of human cortex PLAC-seq libraries

250 papers · 620 distinct tool names · 448 validated families (188 native, 260 upstream) · 3,138 article-text uses plus 14 released-code uses · 3,152 documented observations · 137 missing article-text labels.

Native Java and the original R workflow agreed on all 1,452 chromosome-level concordance scores for 66 pairs of developing human cortex libraries across 22 autosomes. The maximum absolute difference was 2.78e-15. Both selected a smoothing half-width of six bins. Reconstructed pair means agreed with 41 of 44 readable threshold classes in Extended Data Fig. 1f. The other 22 printed classes were indeterminate.

**Warnings and required actions**

Supply normalized contacts and one anchor list per library. Use hprep anchors to generate the list from a peak BED with matching autosomes and resolution. For trained Java or original scoring, record the chromosome 1 calibration pair and seed. Original normalization requires the specified HPRep R source and compatible statistical packages. If the positive-Poisson fit fails with VGAM 1.1-14, use the verified R 3.6.3 / VGAM 1.1-3 environment. For SKIP3 restore the named input or runtime. For FAIL2 inspect the model or chromosome diagnostic, correct the cause and retry in a fresh output directory.

[Command and comparison results](../../literature/hprep/README.md)

---

# NumPy age fits

250 papers · 620 distinct names · 447 validated families (187 native, 260 upstream) · 3,152 documented observations · 138 missing article-text labels.

Across two reconstructed event grids for four ape species and the human control (20,000 points), the ten Java line fits agreed with NumPy within 4.18 × 10⁻¹⁴ per coefficient. All 28 published ape age corrections agreed with the digitized figure within 0.024 years. Exact conversion inputs are missing, and the two grid reconstructions differed from the table by up to 12.005 and 0.992 years. For 360 plotted mouse medians across 18 cell types, the Java slopes and intercepts agreed with three original NumPy releases within 3.34 × 10⁻¹⁶ and 8.89 × 10⁻¹⁵ months, respectively. All 18 printed correlations agreed at figure precision. Replaying the authors’ held-out T-cell clock on 1,042 cells from 20 mice independently reproduced the displayed mouse medians within 0.000738 months. The separate coordinate-permutation role remains pending.

**Warnings and required actions**

Supply series, x and y in a tab-delimited file. Check predictor direction and units. Inspect rank warnings before interpreting slopes, and restore missing input after exit 3. To compare an ill-conditioned result with original NumPy, supply --python with the stated version. Read the named series diagnostic after exit 2.

[Command and comparison results](../../literature/numpy/README.md)

---

# SciPy correlations and group tests

250 papers · 620 distinct names · 446 validated families (186 native, 260 upstream) · 3,152 documented observations · 139 missing article-text labels.

Native Spearman tests matched every one of 5,647,666 distinct intrachromosomal gene pairs across 22 autosomes and all 1,512 intracluster pairs in the deposited expression. The shared tests used 670 whole-blood samples. Compared native Pearson r, two-sided p and the authors’ 95% Fisher intervals for all 18 whole-coronal cell types against their original SciPy 1.8.0 analysis. All 50 readable rounded annotations matched the saved notebook figure. Compared the original SciPy adapter against the supplementary table for all 100 metabolites, including ANOVA F and p and Kruskal–Wallis H and p. The paper omits the exact SciPy version.

**Warnings and required actions**

For correlations supply a labeled samples-by-features matrix and choose the historical release. SciPy 1.10.0 used the magnitude of the Pearson coefficient in one-sided tests. For corrected one-sided inference choose 1.10.1. For group tests supply feature, group, sample and value and an interpreter with the requested SciPy version. Restore missing inputs after exit 3. After exit 2 inspect the named pair, group or runtime diagnostic.

[Command and comparison results](../../literature/scipy/README.md)

---

# scikit-learn PCA in P234

250 papers · 620 distinct tool names · 445 validated families (185 native, 260 upstream) · 3,138 article-text uses plus 14 released-code uses · 3,152 documented observations · 140 missing article-text labels.

The native PCA command was compared with scikit-learn on 883 P234 human whole-blood gene clusters and 670 samples, covering 1,977 principal components and 1,324,590 score values. Released P234 score vectors have unit L2 norm after covariate projection. The published helper scales each vector to unit population standard deviation.

**Warnings and required actions**

Supply finite samples-by-features data with a sample header. Preserve the study's feature order, scaling and residualization choices. The Java operation runs full SVD. Version 1.7.1 can select covariance_eigh automatically for tall matrices. Treat null or tied axes as subspaces and inspect study-specific score scaling.

[Command and comparison results](../../literature/scikit-learn/PCA.md)

---

# Numerical and imaging packages in the source papers

250 papers · 620 distinct tool names · 444 validated families (184 native, 260 upstream) · 3,138 article-text uses plus 14 released-code uses · 3,152 documented observations · 141 missing article-text labels.

The frozen articles identify six additional packages in 59 paper–package observations across 39 papers. Forty-eight describe analysis, three describe executed comparators, and eight identify a library without assigning it a specific method.

**Warnings and required actions**

Each package still needs an independently validated implementation of its documented workflow. Use the paper-specific operation and release when preparing a comparison. A dependency list alone does not identify an estimator or justify a reproduction claim.

[Paper roles and evidence](../../literature/numerical-package-review/README.md)

---

# PyWGCNA expression-network analysis

250 papers · 615 distinct tool names · 444 validated families (184 native, 260 upstream) · 3,079 article-text uses plus 14 released-code uses · 3,093 documented observations · 135 missing article-text labels.

A balanced reconstruction from six P062 discovery mice retained 768 nuclei and 512 genes. Direct and packaged PyWGCNA 2.2.1 returned identical gene assignments and 1,536 eigengene values. Java matched the two 512-by-512 source adjacency and topological-overlap matrices. P157 reports PyWGCNA 1.20.3 for separate blood mRNA and plasma protein networks. Historical reconstruction of the published networks remains unverified.

**Warnings and required actions**

Supply an observations-by-genes expression matrix. For original module discovery, use a Python environment with PyWGCNA 2.2.1. Exit 3 identifies a missing or mismatched dependency. For exit 2, inspect the recorded source exception or input error, correct the input or disclosed settings and retry in a new directory.

[Command and comparison results](../../literature/pywgcna/README.md)

---

# pycisTarget motif enrichment in human developmental chromatin

250 papers · 615 distinct tool names · 443 validated families (184 native, 259 upstream) · 3,078 article-text uses plus 14 released-code uses · 3,092 documented observations · 136 missing article-text labels.

On reconstructed Topic1 regions from one human donor, the original cisTarget analysis selected 111 epithelial and 116 mesenchymal motifs with all regions, and 65 and 99 after promoter exclusion. Native and original DEM both selected 20 and four epithelial motifs, respectively, and zero mesenchymal motifs in each mode. The authors’ cross-donor topic models and DAR sets were unavailable.

**Warnings and required actions**

Supply named regions in the same genome build as the motif database. For native DEM, record the effective foreground and background. The original methods require an authorized academic runtime, a matching Feather database and motif annotations. For SKIP3 restore the named prerequisite. For FAIL2 inspect the recorded diagnostic, correct the input and retry in a new directory.

[Command and comparison results](../../literature/pycistarget/README.md)

---

# Mondrian single-cell alignment and breakpoint analysis

250 papers · 615 distinct tool names · 442 validated families (184 native, 258 upstream) · 3,078 article-text uses plus 14 released-code uses · 3,092 documented observations · 137 missing article-text labels.

The released Mondrian alignment workflow matched all 398 comparable metrics in its two-cell control. The joint breakpoint workflow recovered all 216 published somatic calls exactly and produced 350 indexed VCF records. Across four P011 BAM headers all 3,558 released run–cell entries were present, alongside 138 additional entries. The original four-population study configuration remains unavailable.

**Warnings and required actions**

For original alignment, supply the per-cell FASTQs, metadata and matching references. Joint calling requires the full BAMs, indexes, library metadata and a compatible reference. For SKIP3 restore the named prerequisite. For FAIL2 inspect WARNINGS.md and the engine logs, fix the cause and retry in a new directory.

[Command and comparison results](../../literature/mondrian/README.md)

---

# NS-Forest markers in the human temporal cortex

250 papers · 615 distinct tool names · 441 validated families (184 native, 257 upstream) · 3,078 article-text uses plus 14 released-code uses · 3,092 documented observations · 138 missing article-text labels.

The temporal cortex analysis reconstructed 28,026 nuclei per age group. Java and the original decision-tree procedure agreed on all 149 published panels. F-beta matched the workbook within 1e−12 for 74 of 74 pediatric panels and 75 of 75 adult panels. The all-gene 24-tree fit recovered both published markers for one pediatric astrocyte subtype. Other discovery runs are documented with their input cohorts, target clusters and tree counts.

**Warnings and required actions**

Supply labeled expression from the RNA assay and its data slot. Use the study engine for the released Script 15 defaults. The paper reports version 2.0 and 4,865 nuclei per sample, while Script 14 records 4,671. For SKIP3 restore the named input or install the listed runtime. For FAIL2 inspect WARNINGS.md, correct the reported error and use a new output directory.

[Command and comparison results](../../literature/ns-forest/README.md)

---

# MendelVar in the hypothyroidism GWAS

250 papers · 615 distinct tool names · 440 validated families (184 native, 256 upstream) · 3,078 article-text uses plus 14 released-code uses · 3,092 documented observations · 139 missing article-text labels.

The hypothyroidism workbook has 350 lead variants. Its combined-evidence worksheet flags 107 Mendelian genes across 84 loci. The paper reports 278 Mendelian genes across 168 loci before the combined-evidence selection. All 350 lead rsIDs were found in the public GWAS release excluding 23andMe. Seven of the 202 comparable GRCh37 positions differ from the published gene table.

**Warnings and required actions**

Choose the correct genome build for each input. Table 7 uses GRCh38 and Table 17 uses GRCh37. Table 17 retains genes supported by at least two methods. Rebuilding OMIM annotations requires your own authorized access. For SKIP3 restore the missing input, annotation or runtime. For FAIL2 inspect WARNINGS.md and the original log, correct the identified problem and rerun in a new output directory.

[Command and comparison results](../../literature/mendelvar/README.md)

---

# Human melanoma spatial imaging in P040

250 papers · 615 distinct tool names · 439 validated families (184 native, 255 upstream) · 3,078 article-text uses plus 14 linked released-code uses · 3,092 documented observations · 140 missing article-text labels.

The P040 melanoma analysis recovered all 5,022,876 directed Delaunay edges across 870,277 deposited cells and reproduced all four Figure 1I comparisons to published precision using Welch tests. A reconstruction of Figure 1F gave p = 0.911 for neighborhood 2. The workbook reports 0.000082. Native marker review covered 15,604 segmented cells across 40 channels. Eight additional scientific packages have line-linked roles in the authors’ released imaging code. Standalone commands run scuttle phenotype means and mclust expression mixtures. The other six released-code entries document how the authors used those packages. All 417 original image panels matched, including every Figure 1J region.

**Warnings and required actions**

The authors report imcRtools 0.1.8. The historical installation and manual phenotype gate thresholds are unavailable. Supply a caller-defined gate table to replay an explicit selection. The deposited cell object, masks and images contain 352 ROIs. The article describes 372. Preserve full-cohort annotations and cell order for the authors’ distance colors and outlines. For SKIP3 restore the named input or install the R packages in the selected environment. For FAIL2 inspect WARNINGS.md and the original process log, correct the identifiers or settings and choose a new output directory.

[Command and comparison results](../../literature/p040-spatial/README.md)

---

# DeStruct joint breakpoint calling and P011 study review

250 papers · 602 named article-text tools plus five release-only names · 607 distinct tools · 437 validated families (184 native, 253 upstream) · 3,078 reviewed article-text uses plus six linked P011 released-code observations · 3,084 documented observations · 0 pending article-text uses · 142 missing article-text labels.

Java reviewed 193,899 joint COLO320DM breakpoint predictions across four populations. It reproduced 1,017 regional events, 256 plotted locations, 36 whole-amplicon counts and three two-sided deletion-overlap tests from the authors’ code. On the two-library human-reference software benchmark the packaged original caller matched the direct run across 313 predictions, 314 library-support rows and 8,152 read ends. All 313 oriented breakpoint pairs matched the deposit. Three score columns and some read comments differ.

**Warnings and required actions**

The original four-BAM P011 joint call was skipped. Its four public BAMs total 331,802,212,414 bytes. For a study rerun, obtain the BAMs, compatible reference and joint caller configuration. The Figure 5 caption specifies one-sided tests. Its released code runs two-sided tests. For SKIP3 restore the named input, runtime or reference. For FAIL2 inspect WARNINGS.md, correct the input or settings and use a fresh output directory.

[Command and comparison results](../../literature/destruct/README.md) · [Six released-code tools](https://github.com/robbyjo/OmicsMatic/blob/3ec4ac10e4685ffb13205d392ca66edb16b8b9cc/docs/literature/destruct/COMPANION-TOOLS.md)

---

# Bionano human optical mapping in two studies

250 papers · 602 named tools · 436 validated families (184 native, 252 upstream) · 3,078 reviewed observations · 0 pending · 143 missing labels.

Java normalizes molecule depth against a supplied control panel and summarizes original copy-number calls and label evidence. It matched independent calculations for 571,843 human label sites and 557 original calls, including 391 from Solve 3.7. The original converter adapter matched all 8,091 directly generated VCF records. The deposited VCF has 8,093 records and 8,063 exact matches. Java reviews annotated structural variants, control frequencies and optional mask evidence. The zero-control selection reproduced the original 105-row HG008 file byte for byte from 1,778 high-confidence calls. Historical manual curation remains unverified.

**Warnings and required actions**

Original study assembly, rare-variant calling and manual curation were skipped. Replaying them requires the original BNX maps, genome build, mask, controls and study-version software. For SKIP3 supply the named input or runtime. For FAIL2 check WARNINGS.md and correct the reference, coordinates or file pairing. Review original.log before using converted VCF records.

[Command and comparison results](../../literature/bionano-optical-mapping/README.md)

---

# Revvity Harmony imaging in three omics studies

250 papers · 602 named tools · 434 validated families (182 native, 252 upstream) · 3,078 reviewed observations · 0 pending · 145 missing labels.

Native Java measures regional fluorescence, border-excluded nuclei and puncta in supported images, and reads original Harmony plate and object exports. It reproduced the released P113 fluorescence summaries across 43,055 rows. On a public human-cell reference the two filtered wells matched the authors' cell counts and median nuclear areas under both published selections. On two original image fields, native threshold segmentation detected 106 and 118 objects where Harmony reported 392 and 449. Historical licensed imaging workflows remain unverified.

**Warnings and required actions**

The historical instrument workflows were skipped. Replaying them requires the corresponding images, analysis sequence and licensed Harmony installation. For native measurement use the documented image channel, calibrated threshold or supplied labels. For SKIP3 restore the missing input. For FAIL2 inspect WARNINGS.md, correct the image dimensions or export settings and retry in a new directory.

[Command and comparison results](../../literature/harmony-imaging/PAPERS.md)

---

# BCL Convert in three omics studies

250 papers · 602 named tools · 433 validated families (181 native, 252 upstream) · 3,078 reviewed observations · 0 pending · 146 missing labels.

Native Java demultiplexes supported per-tile BCL and NextSeq 500/550 lane-BCL reads with explicit index orientation, cycle masks and barcode mismatch allowances. The 617,038-read MiSeq output matched published fingerprints for 4.2.7, 4.3.6 and 4.3.13. The 4.0.3 fingerprint differed. It also summarizes seven public BCL Convert report fixtures from 462 original lane/sample/index rows. The three studies' original instrument conversions were skipped. NextSeq 2000 conversion remains unqualified.

**Warnings and required actions**

Licensed conversion was skipped at the user's request. For SKIP3, restore the named prerequisite. For native conversion, supply a supported run folder, sample sheet and index orientation. Review the warnings for unsupported layouts or settings and the counts of undetermined reads. For FAIL2, check WARNINGS.md, correct the input and rerun in a new directory. Report review requires an original lane-level Demultiplex_Stats.csv.

[Command and comparison results](../../literature/bcl-convert/PAPERS.md)

---

# DRAGEN across four papers, with public human DNA mapping and AJHG trio comparisons

250 papers · 602 named tools · 432 validated families (180 native, 252 upstream) · 3,078 reviewed observations · 0 pending · 147 missing labels.

Illumina’s open-source DRAGMAP 1.3.0 built a DNA reference index and aligned public NA12878 reads. Native Java reviews trio DN and DQ annotations and reads both AJHG studies’ published variant tables. The packaged mapper matched direct DRAGMAP on 1,238 primary paired-end reads and 272 singletons. Across both workbooks, Java checked all 1,101 P208 observations and all 73 P222 observations. The native trio review was checked against a documented DRAGEN pedigree example and quality boundaries. Licensed DRAGEN 3.7.5 alignment, germline calling and pedigree inference were skipped. P029 RNA alignment and P073 pooled single-cell preprocessing remain unqualified.

**Warnings and required actions**

For SKIP3, supply the named input or runtime. For the licensed germline operations, supply your own compatible DRAGEN installation, processor, entitlement, hash table and eligible data. For FAIL2, review WARNINGS.md and the original log, correct the reported issue and retry in a new directory. Read the audit categories before interpreting a trio candidate with missing quality or frequency evidence.

[Command and comparison results](../../literature/dragen/PAPERS.md)

---

# FragPipe in the P027 and P133 human proteomics studies

250 papers · 602 named tools · 431 validated families (180 native, 251 upstream) · 3,078 reviewed observations · 0 pending · 148 missing labels.

Native Java extracts experiment-level values from FragPipe protein reports and generates REPRINT spectral-count and razor-intensity tables. The original FragPipe 24 reader classified independent centroided and profile spectrum controls. The headless adapter invokes the installed FragPipe for execution or planning and records missing engines. All 115,710 P133 measurement cells matched the five source projections. Both published REPRINT tables from independent PXD083610 matched the native output, covering 6,118 spectral-count rows and 5,816 intensity rows. The authors’ raw-to-protein searches in P027 and P133 were skipped.

**Warnings and required actions**

For SKIP3, restore the named input or configure your own licensed MSFragger for the chosen edition. P133’s deposited FASTA contains submission metadata. Obtain the authentic search database and workflow for a historical replay. Use the reviewed sample mapping for P133’s numbered runs. For FAIL2, inspect WARNINGS.md and original.log, correct the reported issue and retry in a new directory. An upstream dry run produces a plan.

[Command and comparison results](../../literature/fragpipe/PAPERS.md)

---

# Weighted discovery and effect-size testing of splicing QTLs in P190

250 papers · 602 named tools · 430 validated families (179 native, 251 upstream) · 3,078 reviewed observations · 0 pending · 149 missing labels.

P190 introduced MAJIQTL for sGene discovery with correlated, covariate-weighted hypothesis tests and for splicing effect-size inference using beta-binomial regression. The deposited example and association programs provide separate evidence for weighting, association and false discovery rate calculations. The released chromosome 22 table has 385 rows and 353 distinct genes. Independent R comparisons verified all 6,160 hypothesis-by-column records at each of three FDR levels. At 5% FDR, 179 distinct genes were selected by the unweighted column, 207 at lambda 5 and 211 at lambda 7.5. Native calibration matched the original conditional weighting procedure on 360 measured BLUEPRINT summary pairs and 1,000 matched null draws per gene. The tissue of the released chromosome 22 panel, the participants' historical whole-genome fits and clinical effects were not independently established.

**Warnings and required actions**

Read WARNINGS.md. For SKIP3, supply the named runtime, indexed input or source component. For FAIL2, inspect the reported file, options or original.log and retry in a new output directory. Repeated gene IDs require a prespecified gene row or explicit row-level FDR. The printed AJHG composite expression is always at least one. Use love2014_p only for the cited Wald rule.

[Command and comparison results](../../literature/majiqtl/PAPERS.md)

---

# Genome assembly conversion for splicing QTLs in P201

250 papers · 602 named tools · 429 validated families (178 native, 251 upstream) · 3,078 reviewed observations · 0 pending · 150 missing labels.

P201 used the Bioconductor liftOver 1.26.0 workflow and its rtracklayer GRanges mapper to convert BLUEPRINT cis-sQTL coordinates from hg19 to hg38 before mashr sharing analysis. The deposited sharing code begins with processed BLUEPRINT data and joins on gene and rsID. P094 separately names the existing rtracklayer engine. On the public BLUEPRINT summary panel, Java and both R editions agreed on all ordered hits and missing mappings for 793,025 coordinate anchors and 786 allele spans. Of 743,398 shared rsIDs in the Indonesian S4/S5 union, 742,846 matched exactly, 542 had no chain hit and 10 mapped to a different position. The 1.26.0 GWAS Catalog vignette mapped 65,795 hg38 rows to 65,757 hg19 rows and retained all 37 metadata columns. The historical BLUEPRINT query, chain settings and 312 row-level mashr results were unavailable.

**Warnings and required actions**

Select the chain in the input-to-output direction. Review counts.tsv for zero or multiple hits before joining by rsID or splicing event. Harmonize effect alleles separately. Use hg19 to hg38 for BLUEPRINT. The packaged GWAS Catalog example runs hg38 to hg19. SKIP3 flags an absent R runtime, the native chain or a requested GWAS Catalog RDS. FAIL2 includes missing range tables, a missing ranges-original chain, and invalid data. Read WARNINGS.md, restore the named prerequisite or correct the input, then retry in a fresh directory.

[Command and comparison results](../../literature/rtracklayer-liftover/PAPERS.md)

---

# Mosaic Y-chromosome loss from human exome coverage in P216

250 papers · 602 named tools · 428 validated families (177 native, 251 upstream) · 3,078 reviewed observations · 0 pending · 151 missing labels.

P216 introduced MosCoverY to estimate mosaic loss of chromosome Y from human exome coverage using capture-kit-specific matched autosomal controls and sequencing-batch thresholds. Java reproduced the 184 initial xGen targets and all 18,114 historical Y/control memberships. On a separate public SureSelect v5 exome, 20,167 regional medians agreed with mosdepth 0.3.3. Both the 215-target panel and the 214-target panel without the unpaired target returned NA. On this exome the 213 targets with positive matched-control medians yielded matching finite estimates in Java and R. The seven published overlap categories yield 11,897 MosCoverY carriers and a 27,372-person union. Individual UK Biobank, SHCS and TCGA cohort calls require the original inputs.

**Warnings and required actions**

Choose the capture kit and sequencing batch before estimating calls. SureSelect v5 Table S3 contains a Y target without matched controls; the released normalization returns NA. A measured 0/0 persisted after omitting that target. Inspect groups.tsv and targets.tsv before making any exclusion. Compare mLOY_CF_script and mLOY_CF_equation before reporting cell fractions. For SKIP3, supply the missing file or pinned R installation. For FAIL2, correct the named input in WARNINGS.md and use a new output directory.

[Command and comparison results](../../literature/moscovery/PAPERS.md)

---

# Electronic health record phenotypes for human GWAS in P147

250 papers · 602 named tools · 427 validated families (176 native, 251 upstream) · 3,078 reviewed observations · 0 pending · 152 missing labels.

P147 used LTPI v1.0 to estimate genetic liability from related phenotypes, evaluated prediction in eMERGE and used liability in REGENIE 3.2.2 GWAS of nine UK Biobank diseases. Five publicly released disease pairs provided 36,812,335 allele-matched variant comparisons. All 619 Figure 6 entries matched the released significance and effect direction. Standardized effects agreed in 611 held-out rows across eight calibration groups. The source figure reports the bootstrap standard deviation of R² alongside its slopes. The original individual-level liability scores and UK Biobank LD needed for independent locus counts were unavailable.

**Warnings and required actions**

Provide matching phenotype headers, prevalence and labelled covariance columns in the study's trait order. Check the target, sample identifiers, missing traits and covariance conditioning in WARNINGS.md. Repeated covariance eigenvalues changed scores by up to 0.345 in one numerical control. Use quantitative-original when reproducing the original numerical routine. The published binary shrinkage branch can fail with a missing function. Read the upstream log. For SKIP3, restore the missing input or install the pinned LTPI runtime. For FAIL2, correct the named input, target or covariance and retry in a fresh directory.

[Command and comparison results](../../literature/ltpi/PAPERS.md)

---

# Single-nucleus expression imputation in P062

250 papers · 602 named tools · 426 validated families (175 native, 251 upstream) · 3,078 reviewed observations · 0 pending · 153 missing labels.

P062 used magic-impute 3.0.0 to impute single-nucleus expression for violin plots. P062 reported MAGIC 3.0.0 imputation for violin plots. On two public wild-type hippocampal libraries, all 139,302 selected expression values across 23,217 nuclei matched direct Python. The native comparison on 1,024 balanced nuclei matched to a maximum absolute difference of 4.22 × 10⁻⁹ across 6,144 values. Both violin exports matched their grouping and numerical summaries. The authors’ historical plotting matrix and settings were unavailable.

**Warnings and required actions**

Supply normalized cells-by-genes expression and unique cell identifiers. Check WARNINGS.md for missing genes, a change of solver or ties at the neighbor cutoff. Ties can change native expression estimates. Supply the original graph to Java to reproduce diffusion on the same neighbors. For SKIP3, restore the input or install the pinned original runtime. For FAIL2, correct the matrix, annotation keys or graph settings and retry in a fresh directory.

[Command and comparison results](../../literature/magic/PAPERS.md)

---

# Single-cell expression distances in P046

250 papers · 602 named tools · 425 validated families (174 native, 251 upstream) · 3,078 reviewed observations · 0 pending · 154 missing labels.

P046 used scDist 1.1.5 on SCTransform-normalized single-cell expression to estimate condition distances by cell class. The two deposited scripts fit condition and batch as fixed effects and replicate (orig.ident) as a random intercept. Six distGenes calls rank signed gene effects. The released count matrix matched metadata and three QC measures for all 29,379 cells. Reconstructed fits covered eight classes in two contrasts (320 PC effects). 16 of 16 new posterior medians fell within the published intervals. The largest absolute distance difference was 0.0123. The normalized Seurat object and historical seed were unavailable. Independent figure readback matched 16 published medians and 32 interval endpoints. The scripts select five genes per signed tail by default. Extended Data Fig. 5c shows twelve expression UMAPs, and its caption mentions three highlighted genes. The exact historical label selection is unresolved.

**Warnings and required actions**

Provide normalized expression, matching cell IDs and the same reference condition used by the study. Check WARNINGS.md for excluded classes or ambiguous zero pairs. For SKIP3, install scDist 1.1.5 and its dependencies. For FAIL2, correct the named input or model and retry in a fresh output directory.

[Command and comparison results](../../literature/scdist/PAPERS.md)

---

# SAINTexpress spectral-count scoring in P032

250 papers · 602 named tools · 424 validated families (173 native, 251 upstream) · 3,078 reviewed observations · 0 pending · 155 missing labels.

SAINTexpress scored candidate protein interactions using MaxQuant spectral counts and rabbit IgG pulldown controls. The study retained interactions with Bayesian false discovery rate at most 0.05. P032 reported SAINTexpress 3.6.1 spectral-count scoring of human T-cell pulldowns against IgG controls. Seven parameterizations of the independent TIP49 public example matched the original on all 5,521 bait–prey rows on Linux and Windows. The default retained 1,666 rows at BFDR ≤0.05, including 49 at the cutoff. For 1,789 published P032 rows, separate fits and the published calls differed for 16 resting and 4 stimulated rows. The union across conditions was 203 unique published preys and 190 recalculated, with 188 shared. The released counts support scoring comparisons; the full historical inputs and Figure 5a network were unavailable for exact replay. P029 separately used SAINTq for fragment-intensity scoring. Its implementation remains pending.

**Warnings and required actions**

Supply matched test and control runs and preserve the complete scoring universe. A submitted zero and an absent interaction have different meanings. For SKIP3, restore the input or install SAINTexpress 3.6.1 using the pinned installer. For FAIL2, read WARNINGS.md, correct the named input and use a fresh output directory.

[Command and comparison results](../../literature/saintexpress/PAPERS.md)

---

# Spatial nearest neighbors in P051

250 papers · 601 named tools · 423 validated families (172 native, 251 upstream) · 3,077 reviewed observations · 0 pending · 155 missing labels.

RANN 2.6.2 supplied six nearest neighbors from the x and y coordinates of each spatial spot. The authors excluded distances over 250 units before constructing an undirected graph with igraph. Four public coordinate panels from one human tissue section and one healthy mouse section yielded 3,916,289 ordered neighbor ranks per implementation and 1,909,951 undirected edges across eight six- and seven-rank comparisons. Native Java and the original RANN 2.6.2 adapter matched direct R on neighbor identity, distance and graph weights. P051 reports six neighbors and a 250-unit cutoff. The published figures reconcile 35,162 neighbor occurrences with 34,282 assigned occurrences after removing 3,811 undetermined labels and adding 2,931 focal neutrophils. The published mean of 11.997 neighbor occurrences exceeds the simple-graph degree bounds for the tested human panels and falls within the multigraph bounds. The final clinically annotated graph was unavailable.

**Warnings and required actions**

Use consistently scaled axes and specify the cutoff in the coordinate table's units. For repeated coordinates choose a k-d tree. For SKIP3, install RANN 2.6.2 or 2.6.3 in the selected R library. For FAIL2, inspect WARNINGS.md and correct the reported input or parameters.

[Command and comparison results](../../literature/rann/PAPERS.md)

---

# Ballgown transcript expression in P223

250 papers · 601 named tools · 422 validated families (171 native, 251 upstream) · 3,077 reviewed observations · 0 pending · 156 missing labels.

The authors named Ballgown in the HISAT2–StringTie–Ballgown workflow for short-read RNA-seq against GRCh38. They attributed read counts to Salmon and differential expression to edgeR. They did not specify a separate Ballgown test. All 13 expression measurements agreed with Ballgown 2.36.0 and 2.46.0 on 2,089,488 values from the first 250,000 read pairs in each of 16 public P223 libraries. Reads aligned to GRCh38 and quantification used chromosome 22. Six independent reference-RNA libraries reproduced six archived differential-expression tables. P223 used edgeR for differential expression.

**Warnings and required actions**

Supply matched feature tables from the same annotation for every sample. Use the feature's supported measurement. Gene FPKM requires transcript lengths and the union of exons within a gene. For SKIP3, configure R and install Ballgown in its library. For FAIL2, inspect WARNINGS.md and correct the indicated input.

[Command and comparison results](../../literature/ballgown/PAPERS.md)

---

# P227 human transcript annotation and cache verification

250 papers · 601 named tools · 421 validated families (170 native, 251 upstream) · 3,077 reviewed observations · 0 pending · 157 missing labels.

Running the P227 query with AnnotationHub 2.18.0 selected AH78783. The Ensembl 99 database yielded 250,641 versioned transcript mappings across 67,998 genes. The authors used tximport for count matrices and read isoform TPMs directly from Salmon files for their ROPN1B figure. On three public K562 libraries, the original versioned mapping and a stable-ID sensitivity gave matching row sets and 4,329,657 checked matrix entries across five Java versus R comparisons. The original INTERVAL carrier quantifications require controlled access. The paper named BiocGenerics 0.32.0 as supporting S4 method dispatch. The public pipeline called AnnotationHub and tximport. Tracing the original AnnotationHub initialization found BiocGenerics sort calls while ordering resource identifiers.

**Warnings and required actions**

Use the versioned transcript IDs when matching the authors' mapping. Check unmatched IDs before changing ID policy. A zero sum of isoform TPMs leaves proportions undefined. For missing cached paths, restore the resource before analysis. For SKIP3, restore the indicated database or R package. For FAIL2, correct the input described in WARNINGS.md.

[Command and comparison results](../../literature/annotationhub/PAPERS.md)

---

# Explaining six disease models with kernelshap in P191

250 papers · 601 named tools · 418 validated families (168 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 160 missing labels.

P191 used R kernelshap 0.9.1 to explain six disease models. The released notebook predicted log odds at lambda.min. It sampled up to 500 held-out participants and 250 training-background participants, stratifying the overall analysis by ancestry and outcome. Ancestry-specific analyses used the same fitted model with a background from the selected ancestry. The notebook summed signed contributions within each feature group for each participant before taking the mean absolute value. Calculate model-agnostic Shapley values against an explicit background or from supplied coalition values. Summarize individual features and signed groups by output and stratum. The original R adapter also accepts fitted R models. The notebook records R 4.5.0 and glmnet 4.1-8. Table S4 releases 954 coefficient rows across six diseases. The packaged commands reproduced 6,636 reference attributions from an independent NHANES asthma model and the six published models evaluated on constructed profiles. All 28 rounded feature-group bars matched the saved notebook. The original All of Us participant-level analysis requires controlled inputs.

**Warnings and required actions**

For the published log-odds scale, use identity with the linear coefficients or link predictions from the R model. Supply the relevant training background for each fit. Check convergence before interpreting rankings. For SKIP3, restore R and the named package. For FAIL2, inspect WARNINGS.md, correct the input and rerun in a new directory.

[Command and comparison results](../../literature/kernelshap/PAPERS.md)

---

# FAME in the P242 marginal epistasis comparison

250 papers · 601 named tools · 417 validated families (167 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 161 missing labels.

P242 ran FAME as a marginal epistasis comparator in simulations and at selected UK Biobank hits. The authors specified 100 random vectors in simulations and pinned the May 7, 2024 source commit cfdd03f. Estimate additive variance separately for each annotation bin, one interaction variance for the focal SNP and selected bin, and residual variance. Generate one-bin-per-variant annotations in BIM order. The historical FAME executable prints signed variance components and standard errors. Table S12 gives 10 finite FAME P values and one missing value across 11 selected hits. The full individual-level UK Biobank run requires authorized inputs.

**Warnings and required actions**

Supply complete genotypes for native fits, retain the same BIM order for annotations, and check the zero-based bin index. For a seeded comparison, supply identical random probes. Review undefined estimates. For SKIP3, restore the named executable. For FAIL2, inspect WARNINGS.md and correct the input before retrying in a new directory.

[Command and comparison results](../../literature/fame/PAPERS.md)

---

# Sparse marginal epistasis in P242

250 papers · 601 named tools · 416 validated families (166 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 162 missing labels.

P242 introduced sparse marginal epistasis (SME) and applied it to quantitative traits in UK Biobank. For each focal SNP, the authors tested the combined interaction variance of partners selected by a functional or trait-specific mask. Fit additive, interaction and residual variance components and report a one-sided interaction P value. The Java implementation accepts fixed trace probes or computes exact traces and builds masks from BED intervals or BIM IDs. The upstream adapter exposes both tested R package editions. Public study data cover the authors' simulation and eight UK Biobank summary files. All 11 significant P values agree at printed precision. For MCH at rs441460, Table 2 gives PVE 0.008 and the deposit gives 0.00980. The authors’ masked simulation tests pass their stated aggregate tolerance, although 60 individual variance-component targets differ from the executed release by more than 0.000001. An independent comparison used measured mouse mean corpuscular volume. The historical participant-level UK Biobank fit requires authorized inputs.

**Warnings and required actions**

Use the same BIM order for masks and genotypes. Check sample IDs, partner counts and component diagnostics. Supply matching trace vectors to compare Java with a seeded original fit. For SKIP3, install the indicated R edition and supply its library. For FAIL2, inspect WARNINGS.md and correct the input before retrying in a new directory.

[Command and comparison results](../../literature/sme/PAPERS.md)

---

# mvMAPIT and the P242 marginal epistasis comparison

250 papers · 601 named tools · 415 validated families (165 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 163 missing labels.

P242 used the R mvMAPIT package to run the original univariate MAPIT comparator. The authors report default software settings unless specified and give no mvMAPIT version. For real hematology traits they tested SME-selected SNPs in a 10,000-person UK Biobank subset. Estimate each selected marker's aggregate pairwise interaction component with the remaining markers for one quantitative trait. The background uses all retained variants. The study publishes selected comparator P values. The public simulation from its software archive provides an independent quantitative check on 200 samples and 100 markers. Rerunning its individual-level UK Biobank models requires authorized genotypes, phenotypes and the original sample selection.

**Warnings and required actions**

Align dosage and phenotype sample identifiers, supply finite observations and check nonvariable variants and covariate rank. Use the full intended marker background even for a short focal list. Use a varying quantitative phenotype. For SKIP3, install the indicated R release in a private library. For FAIL2, correct the inputs or inspect the run log. Review numerical status before interpreting a P value.

[Command and comparison results](../../literature/mvmapit/PAPERS.md)

---

# UCSC bigWigMerge and the P113 EU-seq tracks

250 papers · 601 named tools · 414 validated families (164 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 164 missing labels.

P113 names bigWigMerge and deepTools for EU-seq gene tracks and describes scaling factors derived from sense-transcript DESeq2 analysis. The Methods leave the executable version, arguments and order of merging, scaling and file conversion unspecified. The native command merges local BigWig tracks into bedGraph using UCSC sum or maximum semantics. It supports threshold, adjustment, clipping and input lists. The P113 comparison uses the deposited CC71 control and AGB1-only forward and reverse EU-seq tracks. Each tested merge has an independent original UCSC result. Reproducing the historical figures also requires the authors’ exact track inputs, commands and scaling order.

**Warnings and required actions**

Check the chromosome lengths in the source headers. The P113 tracks have one extra base on each of 21 nuclear chromosomes relative to UCSC mm10. Supply compatible shared lengths. Set threshold explicitly when zero or negative signal matters. The default retains values strictly greater than zero. The maximum operation starts at zero. Use a separate conversion step when binary BigWig output is needed. For an empty output, check the threshold and the input list. For SKIP3, restore permissions. For FAIL2, check the source format, shared lengths and whether the destination already exists.

[Command and comparison results](../../literature/bigwig-merge/PAPERS.md)

---

# BAMscale strand-specific END-seq coverage in P011

250 papers · 601 named tools · 413 validated families (163 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 165 missing labels.

P011 names BAMscale for reads-per-million END-seq coverage tracks. The executable version is unreported. The released Snakefile separately generates strand-specific coverage with BEDTools. Java writes single-end strand-specific RPM BigWigs using the deposited author convention or the BAMscale 0.0.9 convention. The original 0.0.9 adapter generates positive, negative and log2 tracks with the tested scaling modes. The qualification includes an independent original executable, native coverage comparisons and the first 250,000 public P011 vehicle-control reads from SRR39990697. Those results establish the scoped software behavior. Whole-library reconstruction and agreement with the original paper's tracks require separate evidence.

**Warnings and required actions**

Supply a coordinate-sorted single-end BAM and the study blacklist for the native author mode. That mode uses MAPQ ≥3, SAM strand, whole retained-library RPM and per-base coverage. BAMscale 0.0.9 labels the reverse SAM strand positive in its single-end END-seq mode. Its reverse-display operation fails in the original binary; invert the negative track in the viewer. Its original adapter requires an adjacent index and a matching executable. For a regional BAM, provide the intended whole-library denominator to the adapter. Read WARNINGS.md for unestimable normalization, upstream errors or unavailable inputs. SKIP3 identifies missing prerequisites and FAIL2 a failed analysis.

[Command and comparison results](../../literature/bamscale/PAPERS.md)

---

# MACS3 duplicate filtering and HMMRATAC in P023

250 papers · 601 named tools · 412 validated families (162 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 166 missing labels.

Java filters paired ATAC fragments and decodes compatible saved three-state models, including peak refinement. The original MACS3 3.0.3 hmmratac executable trains and applies Gaussian or Poisson models. The 3.0.3 refinement omits its last eligible open region before scoring. Native track-peaks thresholds a supplied bedGraph and was compared with 129 MACS3 3.1.0 bdgpeakcall runs. Windows alignment-based callpeak validation failed. Its runtime limits are recorded in MACS_RUNTIME_STATUS.md. P023 names the MACS3 3.0.3 hmmratac subcommand for RPE1 and Jurkat accessibility peaks. This label shares the MACS family. The standalone Java HMMRATAC program has no paper attribution here. P023 reports MACS3 3.0.3 duplicate filtering and hmmratac narrow-peak calling. At software qualification, both the RPE1 and Jurkat reconstructions are pending. The independent software benchmarks used publicly available yeast data. The authors did not deposit their called peaks or fully specify the model settings, so historical peak reproduction is unverified. PAPERS.md tracks the two human reconstructions separately.

**Warnings and required actions**

Install MACS3 3.0.3 in a private Python environment or supply --macs3. Supply paired BAMs or three-column MACS fragment intervals on the matching assembly. Inspect WARNINGS.md, cutoff diagnostics and model convergence. SKIP3 identifies missing software or input. FAIL2 identifies invalid data or an unsuccessful fit.

[Command and comparison results](../../literature/macs3-hmmratac/PAPERS.md)

---

# biobambam adapter clipping and PCR duplicate marking

250 papers · 601 named tools · 412 validated families (162 native, 250 upstream) · 3,077 reviewed observations · 0 pending · 167 missing labels.

Java applies the original as/a3 adapter length tags, retaining sequence and qualities in qs/qq. The original binaries find adapter marks, clip, mark PCR duplicates and recover alignment tags. A paired-read workflow connects the tested programs with BWA-MEM. For the P056 mouse panel, direct and packaged runs matched across 207,024 alignments. Of 206,976 deposited primary mates, 60 differed in locus, strand or CIGAR and 446 in duplicate status. On a public human cell line, the P082 MAPQ ≥10 and nonduplicate rule retained 616,826 alignments with the original 2.0.76 marker. P146 reports biobambam without an edition and receives no v2 execution credit.

**Warnings and required actions**

Use find-tagged BAMs for native clipping and paired, appropriately sorted reads with matching references for the original stages. Inspect WARNINGS.md for short remainders, old tags and nonreportable outcomes. SKIP3 identifies missing prerequisites; FAIL2 identifies invalid data or a failed executable.

[Command and comparison results](../../literature/biobambam2/PAPERS.md)

---

# dupRadar for expression-dependent RNA-seq duplication

250 papers · 600 named tools · 411 validated families (161 native, 250 upstream) · 3,075 reviewed observations · 0 pending · 168 missing labels.

Java reconstructs per-gene duplication rates and expression from four count sets, fits the original unit-weight binomial model and summarizes the distribution by expression. The original adapter counts a duplicate-marked BAM against its gene annotation and can run the source fit and plot. Both tested dupRadar releases and the Java methods were compared on four public HeLa RNA-seq lanes using 2,244 chromosome 14 genes. Those controls cover duplicate flags and strand settings. The public P182 figures and tables omit the per-gene results and patient-level values needed to reproduce its cartilage analysis.

**Warnings and required actions**

Supply a duplicate-marked BAM, matching GTF, strand setting and paired-end convention, or four compatible count sets with the original mapped-library denominators. Zero-count rates are NaN. Check WARNINGS.md for an unestimable or nonconverged fit. SKIP3 identifies unavailable inputs or an absent R package; FAIL2 identifies invalid inputs or an original execution failure. The authors' clinical RNA-seq alignments require controlled access.

[Command and comparison results](../../literature/dupradar/PAPERS.md)

---

# Bowtie 1 reference inspection and short-read alignment

250 papers · 600 named tools · 410 validated families (160 native, 250 upstream) · 3,075 reviewed observations · 0 pending · 169 missing labels.

Java reads reference names, lengths and FASTA from small and large Bowtie 1 nucleotide indexes. The alignment commands use the original Bowtie engine, including the two-stage rRNA and transcript workflow. These operations earn one family credit. P001 used the 1.3.1 engine for two successive worm ribosome-profiling alignments. The packaged and direct Bowtie runs matched across 38,129,384 trimmed reads in one full lane, including 4,804,455 unique best transcript alignments. The sample also has a second lane. Native and original readers recovered the full 20,145-transcript reference. P124 used 1.0.0 for ATAC-seq. Its flags were exercised separately on public hg38 chromosome 22. The gRNA analysis in that paper used Bowtie 2. Two additional Bowtie 2 paper attributions, P050 and P102, extend its source roster to 35 papers without an additional execution claim or family credit.

**Warnings and required actions**

Supply the correct index basename, assembly, read orientation and version. Inspect the rRNA and transcript indexes separately. P001 did not release the original rRNA index or depletion settings; record the replacement reference and mismatch limit. Suppressed multimappers and unaligned reads have distinct outcomes. SKIP3 identifies a missing runtime, input or unavailable downstream step; FAIL2 identifies an incompatible format or failed execution. Read WARNINGS.md before using the output.

[Command and comparison results](../../literature/bowtie1/PAPERS.md)

---

# ataqv for pseudobulk ATAC-seq quality control

250 papers · 600 named tools · 409 validated families (159 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 170 missing labels.

Java calculates ataqv 1.0.0 alignment, fragment, MAPQ, peak and TSS metrics. The original adapters generate the full metrics JSON and interactive reports from original metrics inputs. The native and original operations passed the host-local P187 software comparison. The authors reported pseudobulk TSS enrichment and read overlap with peaks. Their historical pseudobulk QC values could not be reproduced from the public release. Separate checks use the software authors’ public human BAM controls.

**Warnings and required actions**

Match the BAM, peaks, exclusions and TSS to the same assembly. Use an indexed BAM for TSS, set the read group or pool explicitly, and report the HQAA denominator. Overlapping peaks can count an alignment more than once. TSS enrichment with a zero normalization denominator is unreportable. Restore the 1.0.0 runtime for SKIP3 or correct the indicated input for FAIL2.

[Command and comparison results](../../literature/ataqv/PAPERS.md)

---

# FitHiChIP for peak-anchored chromatin contacts

250 papers · 600 named tools · 408 validated families (158 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 171 missing labels.

Java calculates raw cis coverage and peak-stratified bias, tests fitted expected counts, and merges significant contacts. The original FitHiChIP adapter fits the coverage regression and calls loops. On two public 8-Mb mouse Micro-C panels and four peak sets, 31 of 32 fits completed. The packaged workflow matched the original decisions across 5,105,661 tested rows and 11,034 merged entries. One regional MEF–SOX2 peak-to-peak fit failed in the original R smoothing step. The original genome-wide numerical loop table was unavailable in the audited releases.

**Warnings and required actions**

Use the matching genome, bin size and broad peaks. Keep the fitted contact background and the effect of restricting the genomic region visible when comparing q-values. Use the publication-era runtime for MCOOL input. If an upstream fit fails, run the other interaction types separately and report the failed model. For SKIP3 restore the input or the documented Linux runtime. For FAIL2 correct the indicated format or configuration and retry in a new output directory.

[Command and comparison results](../../literature/fithichip/PAPERS.md)

---

# Python bgen for genotype probabilities and DeepRVAT pseudovariants

250 papers · 600 named tools · 407 validated families (157 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 172 missing labels.

Java writes BGEN Layout 2 for unphased diploid biallelic probabilities and DeepRVAT impairment scores. The Python adapter reads and writes original BGEN files and runs the authenticated July and September DeepRVAT conversions. These operations count as one native family. P154 used Python bgen for per-gene pseudovariants. Three further papers describe BGEN input files. Checks include released numerical fixtures, measured human genotypes and an independent PLINK 2 and REGENIE 3.4.1 comparison.

**Warnings and required actions**

Check the effect allele, sample IDs, GTF edition and repeat selection. Review WARNINGS.md before consuming output. Restore missing inputs or install the documented Python runtime for SKIP3. For FAIL2 correct invalid probability triples, source hashes or input layouts and rerun in a fresh directory. Use a reader verified for BGEN free metadata and check whether explicit imputation INFO filtering removes pseudovariants.

[Command and comparison results](../../literature/bgen-python/NATIVE.md)

---

# Peakachu for human chromatin loop detection

250 papers · 600 named tools · 406 validated families (156 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 173 missing labels.

Java scores intrachromosomal contacts from fixed-bin Cooler maps with a portable random forest, pools scored pixels and reproduces the paper's downstream cross-platform loop union. The Peakachu 2.3 adapter runs original training, scoring, pooling and depth. These operations count as one native family. P003 used Peakachu with human Hi-C, Micro-C, ChIA-PET and PLAC-seq. Java pooling matched all eight fields for 12,200 calls across 21 human runs. The study's ordered merge reproduced all 287,505 published H1 and HFFc6 union records.

**Warnings and required actions**

Use the correct genome build, bin size, weighting, model and depth. Authenticate upstream pickle models by SHA-256. Keep the original file order for study-union. Read WARNINGS.md for empty or skipped outputs. Restore missing data or the Peakachu 2.3 environment for SKIP3. Correct malformed inputs or unsupported formats for FAIL2 and rerun in a fresh directory.

[Command and comparison results](../../literature/peakachu/NATIVE.md)

---

# MendelianRandomization for human GWAS summary associations

250 papers · 600 named tools · 405 validated families (155 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 174 missing labels.

Java fits univariable IVW and ordinary MR-Egger with independent or signed-LD instruments. The original R adapter also supports median methods and independent-instrument multivariable IVW and Lasso. The package receives one native family credit. Three studies identify applied methods. P135 provides fracture results, P177 provides seven original simulation scripts and P239 describes LD-aware cis-protein IVW. P189 lists the package as a resource and its primary analysis calls TwoSampleMR.

**Warnings and required actions**

Align exposure, outcome and signed LD to the same alleles. Inspect WARNINGS.md for weak instruments, singular LD, undefined standard errors and rounded P values. Restore missing inputs or supply the correct R library for SKIP3. Correct invalid inputs for FAIL2 and rerun in a fresh directory.

[Command and comparison results](../../literature/mendelianrandomization/NATIVE.md)

---

# ggplot2 graphics for human omics and GWAS figures

250 papers · 600 named tools · 404 validated families (154 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 175 missing labels.

Native Java renders Cartesian point, line, step, tile, box, violin and density layers. The separate adapter runs original ggplot2, including supported multilayer figures. Both routes count as one scoped family. Of 37 studies with visualization roles, 19 have a recognizable geometry in the reviewed evidence and 18 describe visualization more broadly. Four additional papers only list the package. P220 cites survminer. The published study checks cover selected retinal tiles, cancer-genome points and profiles, splicing-QTL stacked counts and schizophrenia CNV boxplots. One precision–recall plot uses simulations.

**Warnings and required actions**

Preserve source factor levels, axis transformations, groups and versions. Check WARNINGS.md, layer.tsv, outliers.tsv and panels.tsv for omitted data or changed geometry. If a required R/ggplot2 installation is missing (SKIP3), supply its paths or install where permitted. Correct invalid inputs or mappings (FAIL2) and rerun in a new directory.

[Command and comparison results](../../literature/ggplot2/NATIVE.md)

---

# Four companion tools identified in the TEMR source audit

250 papers · 600 named tools · 403 validated families (153 native, 250 upstream) · 3,072 reviewed observations · 0 pending observations · 176 missing labels.

The census adds 46 reviewed uses across ggplot2, MendelianRandomization, plinkbinr and ieugwasr: 40 identifiable operations and six declared package uses with unspecified tasks.

**Warnings and required actions**

All four families await a validated project command. Prioritize ggplot2's 37 identified plotting roles. Preserve the four separate ggplot2 package-only declarations, and establish explicit plinkbinr and ieugwasr operations before execution credit.

[Companion software and evidence](../../literature/temr/COMPANION-TOOLS.md)

---

# Trans-ethnic Mendelian randomization of biomarkers and disease

250 papers · 596 named tools · 403 validated families (153 native, 250 upstream) · 3,026 of 3,026 uses reviewed · 172 missing labels.

Native Java ranks exposure associations by P177's sum of unsigned normal quantiles before target-specific LD clumping. The conditional estimator supports the published equations and the original 0.1.0 package convention. Its adapter runs the original R optimizer. All 29,950 measured exposure ranks agreed with R and all six target LD selections matched PLINK 1.9. At 10 Mb, 1,000 of 1,334 EAS leads were monomorphic in the reference founders. On nine harmonized human-data panels, all 27 paper-equation target estimates matched independent R within 4.30e-14 for beta. The authors' final SNP lists for their reported biomarker analyses remain unavailable.

**Warnings and required actions**

Harmonize the SNP grid, alleles, and trait units across all populations. Explicitly choose paper or package-0.1.0. Provide the target LD panel, genome build and clumping window for selection. Review founder calls and allele counts in reference-qc.tsv, especially where target LD is uninformative. Inspect WARNINGS.md for an undefined Egger test, rho rounding or rank deficiency, original optimizer failure or a literal zero P-value. Restore missing data or the original R installation for SKIP3. Correct inconsistent inputs for FAIL2 and rerun in a new directory.

[Command and comparison results](../../literature/temr/NATIVE.md)

---

# Skeletal-muscle cis-eQTL meta-analysis and conditional signal isolation

250 papers · 596 named tools · 402 validated families (152 native, 250 upstream) · 3,026 of 3,026 uses reviewed · 173 missing labels.

Native Java fits fixed-effect cis-eQTL meta-analysis and homogeneous stepwise models from allele-aligned scores and genotype covariances. The source-format adapters decode original cohort stores and run upstream cohort and meta-analysis operations. The adapter runs the study-cited Apex2R helper to isolate signals using all-but-one conditioning in a homogeneous or heterogeneous model, preserving its singular and nonfinite results. On 445 public GEUVADIS donors, Java matched individual-level regressions for all 797 marginal tests and 13 ordered signals in both raw and standardized expression units. With the original compressed stores, Java retained eight terminal markers omitted by upstream meta-analysis and matched all 789 shared rows and 13 ordered signals. Both Apex2R models matched all seven returned fields for each of 680 conditional rows. P212 released 18,818 lead records for 12,283 skeletal-muscle eGenes. Twelve final joint P-values were missing and three exceeded the entry threshold.

**Warnings and required actions**

For native analysis, provide matching genome builds, ALT-oriented scores, residual units and a complete covariance triangle. Check covariance-qc.tsv and WARNINGS.md for precision issues on decoded original stores. For Apex2R, restore the pinned R sources, R packages, compiler and liblzma, then supply complete cohort stores and the selected variants. Restore missing prerequisites for SKIP3 and correct invalid inputs or alleles for FAIL2. P212's individual-level records and complete cohort stores are unavailable for replay.

[APEX commands and comparison](../../literature/apex/NATIVE.md) · [Apex2R commands and comparison](../../literature/apex/APEX2R.md)

---

# Simulated IBD sharing in ancient human relatives

250 papers · 595 named tools · 400 validated families (151 native, 249 upstream) · 3,025 of 3,025 uses reviewed · 174 missing labels.

Native Java simulates autosomal founder-haplotype inheritance with Poisson or sex-specific crossover interference, reports IBD1/IBD2, and applies the P078 marker-grid summary. The adapter runs original ped-sim 1.4 or 1.1.16. Both routes earn one scoped family credit. Both engines passed 130 analytic Poisson checks each over 11 pedigree classes. On 512 families per model, original and native simulations matched the expected endpoints for 45,056 parent–offspring chromosomes each and passed all eight full-sibling distribution checks across the two models. The three saved seeds recovered all nine worksheet fields for 201 P078 rows. The marker-filtered summaries matched the independent calculation for all 200 retained rows on both reconstructed grids.

**Warnings and required actions**

Use a compatible map and the ordered SNP grid for the study summary. Enable physical adjacency merging only for the full-sibling inputs. Native and original seeds give independent draws. For original runs, set PED_SIM_BIN or --ped-sim to the selected binary. The study-specific v54.1 HDF marker interiors remain unverified. Missing inputs or the unidentified supplementary v1.0.6 yield SKIP3. Correct malformed pedigrees, map units or unsupported options for FAIL2 and rerun in a new directory.

[Command and comparison results](../../literature/ped-sim/NATIVE.md)

---

# DoRothEA annotation of colorectal-cancer risk genes

250 papers · 595 named tools · 399 validated families (150 native, 249 upstream) · 3,024 of 3,024 uses reviewed · 175 missing labels.

Native Java imports human-global and pan-cancer DoRothEA regulon TSVs, selects cumulative confidence grades A–E and annotates exact query symbols at the TF or target endpoint. It preserves direction, signed mode, source order and repeated records and reports per-gene coverage. All 667,734 records from the two official R objects matched in source order; independent R also matched the annotation, query-coverage and confidence tables at every cutoff in both collections. All 213,230 pan-cancer study pairs matched the raw resource in confidence and sign. The unsigned historical global table shared 27,596 directed pairs with the signed global R table.

**Warnings and required actions**

Obtain the full signed human resource under its academic-use terms and declare its tissue context. Check symbols and the confidence threshold when genes are absent or below threshold. For P169’s historical combined oncoEnrichR reports, use omnipath tf-target and the archived collection. Missing source files give SKIP3. Correct unsupported grades, missing modes, or a mismatched known collection for FAIL2 and rerun in a new directory.

[Command and comparison results](../../literature/dorothea/NATIVE.md)

---

# SNPTEST genotype-probability association in Alzheimer’s disease

250 papers · 595 named tools · 398 validated families (149 native, 249 upstream) · 3,024 of 3,024 uses reviewed · 176 missing labels.

Native Java fits additive case/control association using all three genotype probabilities and the observed likelihood. It reports per-B-allele effects, standard errors and likelihood-ratio tests for the common effect, a binary-carrier interaction and the joint model, with per-variant complete-case and rank checks. Java agreed with independent R fits on 128 observed human variants in 503 public 1000 Genomes samples using a synthetic outcome. Direct probability-mixture optimization checked additive and interaction terms on 955 complete simulated samples. All 60 published lead-stratum associations were matched in the public summary comparison. Individual-level Alzheimer cohort replay remains unavailable.

**Warnings and required actions**

Check genotype and phenotype coding, allele order, exclusions and carrier counts in sample-qc.tsv. A nonregular null score, separation or rank deficiency can leave genetic estimates unavailable. Read WARNINGS.md and preserve NA rows. The original Oxford launcher requires a user-supplied authorized SNPTEST 2.5.6 installation. Original execution remains skipped pending license acceptance. Restore absent inputs or runtime for SKIP3 and correct malformed inputs for FAIL2.

[Command and comparison results](../../literature/snptest/NATIVE.md)

---

# ARACNe pancreatic regulatory-network inference

250 papers · 595 named tools · 397 validated families (148 native, 249 upstream) · 3,024 of 3,024 uses reviewed · 177 missing labels.

The upstream adapter runs the April 2016 ARACNe-AP release to calibrate mutual information, reconstruct regulator–target networks and consolidate seeded bootstrap runs. The native implementation estimates mutual information independently and provides a separate DPI operation for supplied candidate edges. On 242 CUMC epithelial expression profiles, the upstream adapter reproduced all 2,930 consensus edges from the original 100-bootstrap run, including MI and p-values. Native DPI reproduced all 1,706 retained edges at a cutoff of 0.04 nats using the original candidates. On the 6,249-gene B-cell panel, native and original MI selected 384 and 869 candidates, with 94 shared. These are panel reconstructions. Exact inputs for the five historical patient networks remain incomplete.

**Warnings and required actions**

For release-specific scores, use infer-original or network-original with your own authorized JAR and Java 8. Native mutual-information scores differ materially on real expression data. For SKIP3, restore the specified runtime or input. For FAIL2, correct the expression or regulator IDs, cutoff or input format and use a new output directory.

[Command and comparison results](../../literature/aracne/README.md)

---

# Protein activity and expression signatures in pancreatic cancer

250 papers · 595 named tools · 396 validated families (148 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 178 missing labels.

One software suite provides three independently tested operations for human expression analysis, including aREA weighted enrichment, VIPER single-network activity and row-wise Student tests, and metaVIPER multi-network activity. In P134's unperturbed cell-line data, each engine matched 101,792 gene-level two-group results. Across published activity tables and a pancreatic network, Java and GPL R agreed on 3,507 normalized and 37 raw enrichment scores. Figure 1g's analytic NES was 11.97 using the released tables. The figure reports 6.02 for its permutation analysis. On independent B-cell data the native multi-network scores matched 1,440 finite historical MIT pyVIPER scores. The full five-network P134 patient replay remains unavailable.

**Warnings and required actions**

Match gene and sample identifiers, review target overlap and nonfinite scores, and record the signature transform, minimum regulon size and network weights. A missing runtime or input gives SKIP3 with setup steps. For FAIL2, correct the indicated expression, regulon or group columns and use a new output directory.

[Command and comparison results](../../literature/viper-activity/README.md)

---

# Classic GERMLINE identity-by-descent segment calls

250 papers · 595 named tools · 393 validated families (145 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 181 missing labels.

Native Java finds pairs of phased individuals sharing long segments with classic GERMLINE 1.5.3. It supports exact slice seeds, haplotype and genotype extension, and separate-haplotype calling. The original adapter runs the authors' archived binary on phased PLINK PED and MAP files. The release example contained 55 reported segments. Native and original callers agreed on all 15 fields for 2,217 release fixture rows and 970 ancient Hazleton panel rows. P078 reported zero inter-individual calls among four downsampled Afanasievo individuals. Its phased replicates and full argument grid were unavailable for a historical replay.

**Warnings and required actions**

Check phase, marker order, cM or MB units, terminal padding and last-slice homozygosity flags. For SKIP3, restore the indicated file or install the original executable. For FAIL2, correct the listed alleles, MAP or parameters and retry with a fresh output directory.

[Command and comparison results](../../literature/germline-ibd/README.md)

---

# GERMLINE2 identity-by-descent segment calls

250 papers · 595 named tools · 392 validated families (144 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 182 missing labels.

Native Java calls identity-by-descent segments from phased human genotypes with the GERMLINE2 v1.0 64-marker word algorithm in diploid and haplotype modes. The original adapter runs the tagged C++ caller and decodes its optional binary output with the original parser. The published example produced 72,699 calls. All seven output fields matched the C++ release across 297,940 calls in six parameter settings. On the P078 authors' released Hazleton examples, Java, the original adapter and the direct executable agreed in 20 settings. At 4 cM with one allowed gap they found 20 and 54 calls on chromosome 3, and 24 and 9 on chromosome 20, using the target panel and high-INFO panel, respectively. Counts include within-person calls. The authors reported zero inter-individual GERMLINE2 calls in their separate Afanasievo comparison. Its per-run settings and phased inputs were unavailable for an exact replay.

**Warnings and required actions**

Supply sorted, single-chromosome Oxford HAPS, its sample file and a matching genetic map. Review the warning for incomplete terminal words and unsigned end-of-chromosome gap counts before summarizing segments. For SKIP3, restore the indicated inputs or configure the named executable. For FAIL2, correct the reported input format, map order or threshold and retry in a fresh output directory.

[Command and comparison results](../../literature/germline2/README.md)

---

# Exon propensity matching with MatchIt

250 papers · 595 named tools · 391 validated families (143 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 183 missing labels.

Native Java fits binomial propensity scores and greedily matches controls to treated units without replacement. The study used exon GC fraction and length, named calipers, common-support trimming and up to 100 controls per Y exon. The R adapter runs MatchIt 4.5.5, 4.6.0 or 4.7.2. The released P216 analysis contains 46,169 exons. Java and original MatchIt 4.7.2 agreed on all 18,114 ordered control matches. The final xGen panel has 17,031 published control assignments. All were reproduced with the 173 published Y exons and a sensitivity analysis retaining missing copy-number counts. The archived fit shared 12,827 of those pairs.

**Warnings and required actions**

Preserve the source input order and rounded GC, check common support, caliper units and unmatched exons. MatchIt 4.6.0 reproduced the archived exon pairs. Its exported subclass labels and weights can disagree with those pairs. Inspect the consistency warning before using 4.6.0 weights, or rerun with 4.7.2. For SKIP3, supply the missing data or install the requested R release. For FAIL2, correct the listed columns, treatment groups or model and retry in a fresh directory.

[Command and comparison results](../../literature/matchit/README.md)

---

# GWAS Catalog summary-statistics harmonisation

250 papers · 595 named tools · 390 validated families (142 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 184 missing labels.

Native Java calculates cohort reference-strand consensus from matched nonpalindromic variants. It harmonises effect estimates, confidence intervals and frequencies to the reference VCF ALT allele. The original adapter runs the pinned v1.1.12 harmoniser on aligned data or invokes its Nextflow workflow. In four released P123 analyses, 41,700,006 informative nonpalindromic records aligned to the forward reference among 50,881,151 aggregate rows. All 313 published leads matched the released tables. Separate human genotype controls from nine multiple sclerosis variants validated 410 strand and effect decisions in each implementation.

**Warnings and required actions**

Use one cohort and a forward-strand VCF on the same assembly with matching contigs. Supply a tabix index for a genome-wide reference. Review unresolved codes and warnings about zero frequencies, zero estimates and incomplete confidence intervals before meta-analysis. For SKIP3, restore the indicated input or runtime. For FAIL2, correct the indicated fields, reference or options and retry in a fresh directory.

[Command and comparison results](../../literature/gwas-sumstats-harmoniser/README.md)

---

# LDheatmap regional linkage disequilibrium

250 papers · 595 named tools · 389 validated families (141 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 185 missing labels.

Native Java draws regional linkage-disequilibrium heatmaps from supplied marker matrices or estimates r² and |D′| from unphased biallelic hard calls using the genetics genotype-likelihood convention. The original adapter runs the LDheatmap R package. The Taiwan Biobank study released eight square matrices for BRCA1, BRCA2 and MLH1. Their upper triangles contain 314,324 finite r² values and 130 missing entries. Java and R agreed on all 314,454 displayed cells and 1,537 physical map connectors. On two public HapMap examples, all 366 native r² and |D′| values matched the full-precision R export.

**Warnings and required actions**

For SKIP3, restore the requested inputs or install the original R dependencies. For FAIL2, check square-matrix labels, marker order, hard-call encoding and physical positions. Supply known positions to replace assumed 1 kb spacing. Exclude genotype pairs with zero jointly called samples. Specify whether the supplied matrix contains r² or |D′|.

[Command and comparison results](../../literature/ldheatmap/README.md)

---

# contamMix mitochondrial contamination estimates

250 papers · 595 named tools · 388 validated families (140 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 186 missing labels.

Native Java compares each mitochondrial read with the aligned sample consensus and candidate genomes, estimates error at invariant sites, and samples authentic and contaminating read fractions with credible intervals and convergence diagnostics. The original adapter runs contamMix 1.0-10 or 1.0-11. The packaged and upstream samplers passed independent posterior checks on three technical profiles each, including all 360,000 recorded likelihoods. Published tables report 28 P045 estimates and, among 207 P071 rows, 47 original and 172 filtered estimates. Seven public-read controls produced byte-identical count files containing 12,012 read rows. Authenticity and log likelihood agreed within tolerance for all 28,000 paired draws.

**Warnings and required actions**

For SKIP3, restore the mitochondrial SAM/BAM and aligned FASTA panel or saved per-read counts. For original execution, install the selected compatible R runtime. For FAIL2, check the consensus, contig, error calibration and read filtering. Inspect WARNINGS.md, informative reads and chain diagnostics before interpreting a contamination interval. Recover the authors' exact inputs and settings for a historical replay.

[Command and comparison results](../../literature/contammix/README.md)

---

# Image Studio band measurement and normalization

250 papers · 595 named tools · 387 validated families (139 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 187 missing labels.

Native Java measures saved Image Studio Shapes from their acquisition TIFFs, measures specified rectangle or labeled regions in grayscale channels, and normalizes exported Western band signals by a singleton reference band in each lane. All 49 fields from seven saved manufacturer shapes agreed within the vendor’s numerical precision. Thirty-two published Western Bands table rows were checked, including nine undefined marker rows. Independent calculations matched 767 numerical fields across 93 band measurements on five published renderings of three human-cell study panels. These measurements use analyst-selected regions and display intensities.

**Warnings and required actions**

For SKIP3, restore the requested acquisition or input file. For a fitted lane background, supply the signal table exported by Image Studio. For FAIL2, check region coordinates, image dimensions, channel names and pixel encoding. Missing or multiple reference bands leave the lane’s normalization undefined. Use the original acquisition for quantitative detector units.

[Command and comparison results](../../literature/image-studio/README.md)

---

# ANGSD human X-chromosome counting and nuclear contamination

250 papers · 595 named tools · 386 validated families (138 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 188 missing labels.

Native Java counts A/C/G/T bases from one human BAM into the ANGSD binary counts format and estimates contamination on the male X chromosome using both likelihood and method-of-moments models. The original adapter runs ANGSD 0.935 or 0.944 with its matched reference panel. Across seven measured profiles, all 4,828,022 original coordinate and count records matched Java byte for byte. An independent SAMtools pileup matched all 2,521,728 records across four profiles. In the original nine validation comparisons, the Java estimates matched 144 numerical fields at the original program’s display precision. P002 The paper identifies four males and reports 0.0 ± 0.0 contamination. Its nf-core/eager v2.3.4 workflow pins ANGSD 0.935 and sets both mapping and base quality to 30. None of the 26 archive records provided a separately identified human X-chromosome input or the original ANGSD report. The human method was validated with independent human data. P071 Supplementary Table 1 covers 207 people, including 95 reported males. It contains 44 ANGSD values and 91 HapCon values, with both estimates for 41 people. Three complete deposited BAMs yielded zero or one informative SNP window, which precluded reliable jackknife uncertainty. Count records matched in all four coded technical controls. On the fourth BAM, the initial package matched 14 of 16 fitted fields at the precision printed by ANGSD 0.935, including all eight point estimates. The finite Method 1 maximum-likelihood jackknife standard errors differed for both the old and new likelihoods. The corrected package matched all 16 fitted fields under the original tolerance. The correspondence between these controls and the published participant estimates is unknown.

**Warnings and required actions**

Use the exact BAM chromosome name and a matching human X allele-frequency reference. Apply the study's mapping/base quality thresholds and check the count of informative SNPs before interpreting estimates. For SKIP3, restore the named sample, panel or runtime. For FAIL2, inspect WARNINGS.md, reference build, covered flanks and the historical release. Report low-information results with their uncertainty. Use the corrected package for the multi-window comparison. Above the default depth limit of 200, use original ANGSD 0.935 when you need its jackknife output at the exact printed precision.

[Command and comparison results](../../literature/angsd/README.md)

---

# leeHom read trimming and paired-fragment reconstruction

250 papers · 595 named tools · 385 validated families (137 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 189 missing labels.

Native Java trims single reads, reconstructs fragments from paired human reads and their Phred scores, and applies study overlap and length filters to merged reads. The original adapter runs the historical C++ Ranis v1.1.5 and Shimao fa36f20 releases. Both commands accept FASTQ and BAM. The original Altai Neanderthal data contain 50,000 read pairs. The historical program trimmed and merged 40,540 pairs, merged 7,376 by partial overlap, kept 1,955 as pairs and flagged 129 dimers. Independent BAM replays check read order, base qualities, tags, duplicate handling and aligned human reads. P025 Across 237 surviving read pairs from seven Ranis libraries, v1.1.5 merged 29 with its default settings and two in ancient-DNA mode. Both profiles retained all merged products at the 30 bp study threshold. Eight of ten complete screening BAMs matched their published unique-fragment counts. The full assays lack original pre-merge mates. P071 The Shimao BAM program records identify revision fa36f20. The recorded command kept all 1,880 residual pairs in five processed libraries. Three complete mapped BAMs contained 258,349 singletons at least 30 bp long. The archived data cannot reconstruct the original mates of already merged reads.

**Warnings and required actions**

Use adjacent, name-matched mates or single reads with the library's adapters and Phred encoding. For the Shimao protocol, select fa36f20 and request minimum overlap 11 and minimum retained length 30. The multi driver nominally counts paired FASTQ clusters twice in Total. The original counter can lose concurrent increments. Use manifest.json for the true cluster count. For SKIP3, restore the named input or configure the required historical executable. For FAIL2, read WARNINGS.md and check mate ordering, alignment status and quality encoding before retrying.

[Command and comparison results](../../literature/leehom/README.md)

---

# hapROH intervals, length classes and population size

250 papers · 595 named tools · 384 validated families (136 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 190 missing labels.

Native Java infers autosomal ROH, calls intervals from posterior probabilities, summarizes segment counts and lengths, plots observed and expected ROH, and fits diploid effective population size. The adapter runs the unchanged hapROH 0.70 Python/C implementation. The southern Levant vignette includes nine individuals. Applying the authors’ density threshold of 50 SNPs/cM recovered 38 segments totaling 748.01 cM, with five people having zero calls. Excluding the individual with 50 cM or more of ROH longer than 20 cM reproduced the published eight-person diploid Ne estimate of 5,284 (95% interval 2,856–11,543). P025 Supplementary Fig. 7.6 reports observed and expected lengths. Supplementary Table 8.2 gives diploid Ne of 299.7 (241.9–374.0) at 4–20 cM. Table 8.1 reports pairwise IBD. The alternate Edmond genotypes recovered one of eight digitized observed classes within the 2 cM figure-reading tolerance; the largest difference was 26.55 cM. P071 Supplementary Table 14 reports individual coverage, ROH statistics and four observed length classes, with the 400,000-SNP confidence threshold. Across five prespecified genomes, the greater-than-50-SNPs/cM setting reproduced all 45 published counts, maxima and cumulative lengths at the table’s precision.

**Warnings and required actions**

Use autosomal genotypes, matched reference haplotypes, a genetic map in Morgans and GRCh37 physical coordinates. Include each successfully analyzed zero-call individual when summarizing or fitting Ne. Restore missing inputs or configure the hapROH 0.70 Python runtime for SKIP3. For FAIL2, check WARNINGS.md, allele orientation, file ordering and map units before retrying in a fresh directory. HapCon's male X-chromosome contamination model remains a separate pending tool.

[Command and comparison results](../../literature/haproh/README.md)

---

# READv2 relatedness estimates in ancient human genomes

250 papers · 595 named tools · 383 validated families (135 native, 248 upstream) · 3,024 of 3,024 uses reviewed · 191 missing labels.

Java computes READv2 pairwise mismatch from diploid or pseudo-haploid genotypes, estimates kinship and uncertainty, and distinguishes siblings from parent–offspring among eligible first-degree pairs. The upstream adapter runs READv2 release 2.1.1 in Python. In the method paper’s Gurgy cohort, the native classifier recovered every published degree and subtype for 4,371 pairs among 94 people. The 87 first-degree pairs comprised 41 siblings, 41 parent–offspring and five unresolved pairs. P071 reports pairwise READv2 results in Supplementary Table 3 and uses lcMLkin, KIN and ancIBD for separate comparisons. The public OMIX007494 deposit contains 207 people. Its three cohorts contained 21, 146 and 40 people. The packaged and original callers matched across all 11,575 pairs at both block sizes. Of 103 uniquely named published rows, 101 agreed in degree and all eight first-degree subtypes agreed. With the published point estimates, the 5 Mb sensitivity analysis matched both published Z scores within 10⁻⁶ for 98 of 102 eligible pairs. The stated 50 Mb protocol matched zero of 102 at that tolerance. The precise historical command remains unknown. A new source audit found 13 previously missing applications of nine tools in P002, P025, P045 and P071. These observations add nine labels to the implementation backlog.

**Warnings and required actions**

Use a SNP-major PLINK BED, BIM and FAM with consistent marker and sample order. Estimate normalization within a comparable population. First-degree subtyping requires at least 10,000 expected mismatches. The 2.1.1 interval labelled as kinship is centered on normalized P0. Convert [lower, upper] to [1 − upper, 1 − lower] for kinship. For SKIP3, restore the PLINK input or install the documented Python dependencies and pass --python to readv2 original. For FAIL2, inspect WARNINGS.md and the caller log before retrying in a fresh directory.

[Command and comparison results](../../literature/readv2/README.md)

---

# IBDseq on measured human pedigrees and ancient genomes

250 papers · 586 named tools · 382 validated families (134 native, 248 upstream) · 3,011 of 3,011 uses reviewed · 183 missing labels.

Java computes IBDseq marker LODs, LD exclusions and segments for selected sample pairs and prepares diploid genotype panels. The bundled source-built r1206 caller detects IBD between all sample pairs and HBD within individuals. In the independent chromosome 22 panel, 22 trios supplied 44 known parent–child pairs. Default settings produced 26 IBD segments and none for HBD. Masking measured GQ below 20 increased the number of parent–child pairs with a call from 21 to 31. A maximum LD r² of 0.5 yielded 368 IBD and 25 HBD segments. P078 reports precision and recall across 50 replicates per condition. Its figures retain plotted means and standard errors. The individual IBDseq replicates remain unavailable. P041 cites the IBDseq method paper in a passage about RefinedIBD and contributes no additional IBDseq use.

**Warnings and required actions**

Supply a diploid VCF on one chromosome and a fresh output directory. Score selected pairs with sample1 and sample2 columns and use a self-pair for HBD. The original detector reads GT and ignores GQ. Apply quality filters to genotype calls before detection when needed. Preserve chromosome names, allele order and coordinate system across inputs. A successful run can have zero segments. SKIP3 reports missing prerequisites. FAIL2 reports invalid data or failed execution.

[Command and comparison results](../../literature/ibdseq/README.md)

---

# CIRI2 discovery and CIRIquant junction quantification

250 papers · 586 named tools · 381 validated families (133 native, 248 upstream) · 3,011 of 3,011 uses reviewed · 184 missing labels.

The original CIRI2 2.0.6 caller detects circular RNA junctions from alignments. Java applies the cortex study’s separate candidate filter to the resulting calls. Java reproduces CIRIquant 1.1.3 junction counting from the genomic and pseudo-circular alignments and combines per-library GTFs into BSJ and junction-ratio matrices. The original paired-read workflow also runs through the adapter. The independent 40-library heart dataset contains 134,712 observed junctions. Requiring five supporting reads in at least 20 libraries recovered the published 1,500 circles. All 16 native matrices and metadata tables matched the original helper byte for byte. The methods paper’s quantitative RT-PCR comparison reported a correlation of −0.79 across six fetal tissues. P183 used CIRI2 counts for the single-end MSBB cohort. The other cohorts with paired-end reads could use CIRIquant. The published exclusive cortex counts give 24,243 circles across five cohorts and 18,241 in at least two. Removing the MSBB-only category gives 24,215. The paper reports 23,548 tested circles. The release does not identify the 667 individual exclusions.

**Warnings and required actions**

Supply matching candidate, genome and circular-junction alignments with original identifiers and 1-based inclusive coordinates. Keep paired-end CIRIquant and single-end CIRI2 evidence separate. Preserve candidate order for overlapping forward-junction assignments. For recurrence, include every assayed library and state the minimum read count and inclusive or strict prevalence threshold. Missing GTF circle rows become zero in the combined matrices. SKIP3 identifies unavailable inputs or tools. FAIL2 identifies invalid inputs or a failed analysis.

[Command and comparison results](../../literature/ciri/README.md) · [Cardiac abundance and prevalence filter](../ciri/REVIEW-HEART-PUBLISHED.json)

---

# STAR-Fusion transcript evidence and FusionInspector validation

250 papers · 586 named tools · 379 validated families (132 native, 247 upstream) · 3,011 of 3,011 uses reviewed · 186 missing labels.

STAR-Fusion identifies junctions in RNA reads using STAR and a matching CTAT reference. The adapter runs release 1.10.1. Java estimates fragment support, calculates and filters FFPM, and compares carrier evidence. FusionInspector checks candidate transcripts against read evidence. Use star-fusion original --inspector validate or --inspector inspect with matching reads and the CTAT library. In the measured MCF7 positive control, each original FusionInspector mode retained 15 of the 16 discovery candidates. The deposited v1.5 and v1.9.1 calls recovered 40 and 42 of 53 experimentally validated gene pairs. Native expression filtering matched all 13,128 threshold decisions across 60 human cell lines, and native FFPM matched all 2,326 v1.9.1 values with the original library depths. P227's released notebooks record 12 discovery gene pairs and 10 high-evidence pairs. The individual-level INTERVAL read and call files needed for an exact cohort rerun are controlled. P227 did not report a FusionInspector version. The current workflow checks the bundled FusionInspector 2.6.0 validation products and the stage outcome.

**Warnings and required actions**

Supply the actual library fragment count or STAR's final # Nreads record for FFPM. A nominal 20 million fragments gave wrong values in all four experimental breast libraries. Keep the original candidate set and single-sample unabridged read lists for EM. Re-estimating on filtered subsets changed four stored support estimates in two cell lines. Match the assembly and CTAT annotation when comparing breakpoints. Check the validator outcome for empty discovery inputs and for completed assays with zero supported candidates. Use the qualified igv-reports 1.0.2 for HTML output. Supply Trinity for optional de novo reconstruction. SKIP3 identifies missing inputs or software. FAIL2 identifies invalid inputs or failed analysis.

[Command and comparison results](../../literature/star-fusion/README.md) · [Experimentally validated fusions and DNA evidence](../star-fusion/REVIEW-PUBLISHED.json)

---

# IsoQuant transcript discovery and quantification

250 papers · 586 named tools · 377 validated families (132 native, 245 upstream) · 3,011 of 3,011 uses reviewed · 188 missing labels.

IsoQuant discovers and quantifies transcript isoforms from long RNA reads. The upstream adapter runs IsoQuant 3.5.0. Native Java computes source-compatible model counts and TPM. On physical R10.4 spike-ins, IsoQuant recovered 52 of 69 expressed transcripts, including 10 of 26 withheld from the annotation. Four source replays matched 44 original products. Native counts and 748 TPM entries agreed. The independent Isosceles benchmark yielded 39 of 59 true intron chains and four false positives. P027 documents the software and its application. Independent comparisons use physical RNA standards, endogenous human RNA and two wild-type C. elegans technical replicates. The paper-specific analytical results remain outside this qualification.

**Warnings and required actions**

Use the corrected Zenodo 7611877 BAM labels, keep source mapping order and use --check-counts for independent verification. Record the count strategy and TPM denominator. Inspect the caller log for low poly(A) evidence or annotation conflicts. SKIP3 identifies missing inputs or runtime and FAIL2 identifies invalid inputs or an unsuccessful run.

[Command and comparison results](../../literature/isoquant/README.md) · [Physical RNA reference comparisons](../isoquant/REVIEW-PUBLISHED.json)

---

# riboWaltz P-site offsets and periodicity

250 papers · 586 named tools · 376 validated families (132 native, 244 upstream) · 3,011 of 3,011 uses reviewed · 189 missing labels.

riboWaltz estimates length-specific P-site offsets and applies them to sense-strand transcriptome footprints. Native Java reads transcript BAMs or keyed reads, checks endpoint periodicity, estimates or accepts supplied offsets, and reports P-sites, A-sites, E-sites and frame counts. An adapter runs original R 2.0. Three independent source libraries gave exact original and Java offsets across 164 length rows and 124,634 assigned footprint occurrences at two flanking settings. All 162 corrected offset pairs shared between the original methods paper’s tables agree. Its table frame-zero medians are 57.90%, 52.13% and 39.40% across three tools. The prose gives 57.07%, 51.45% and 39.04%. P001 Extended Data Figure 1j labels P-sites. The downstream codon counts use A-sites, three nucleotides downstream in transcript orientation. The authentic four-replicate reanalysis recovers 15 of 20 printed offsets under automatic end selection, 17 with the 5′ end forced and 13 with the 3′ end forced. Applying the published offsets returns 292,160 verified placements in these samples. Of four Pearson correlations recalculated from the deposited counts, three match the printed rounding and the fourth is 0.92186 versus 0.921. The reporting summary offers custom code on request. The riboWaltz release, selected end and numerical periodicity cutoff were unspecified.

**Warnings and required actions**

Use 1-based inclusive transcript coordinates, record the transcript release, read-length and stop-codon conventions, and distinguish P-sites from A-sites. Set --flanking explicitly when reproducing the paper (prose 9 nucleotides, R releases 1.0.0 and 2.0 default 6). Inspect empty length filters, offset bins without anchor reads and offsets too near an endpoint. SKIP3 identifies missing inputs or runtime. FAIL2 identifies invalid data, an empty required selection or an unsuccessful fit.

[Command and comparison results](../../literature/ribowaltz/README.md) · [Published offset tables and Figure 4](../ribowaltz/REVIEW-PUBLISHED.json)

---

# NicheNet ligand activity

250 papers · 586 named tools · 375 validated families (131 native, 244 upstream) · 3,011 of 3,011 uses reviewed · 190 missing labels.

NicheNet ranks ligand activities against an observed receiver gene set. Native Java detects expressed genes, intersects sender and receiver lists with ligand–receptor pairs, computes four activity measures and exports weighted target and receptor links. An adapter also runs the original R package. Across 15 independent profiles, native and original software agreed on 845 ranked ligands and 3,380 activity values. The original methods paper’s tumor analysis reproduced 524 published activity values and 310 tumor-by-gene means. In 14 separate validation contrasts, the released model differed from the printed target AUROCs by 0.000776 to 0.0476. The four P005 source tables contain 85 ligand rows. Six Figure 2h Pearson entries are tenfold larger in the worksheet than in the printed figure. The Extended Data 4s worksheet names vGM3 while its title and caption name vGM2. The historical prior recovers all eight Figure 2h candidates when Cyr61 is mapped to Ccn1. Two workbooks permute three sender-expression labels. Both assignments retain all eight printed ligands. Exact historical priors and receiver backgrounds remain unresolved.

**Warnings and required actions**

Use matching, case-sensitive gene identifiers across the expression data, model and network. Record the species, prior release, ligand rank metric, receiver background and aliases. Keep AUROC, trapezoidal AUPR and prevalence-corrected AUPR separate. Inspect ties, NA target rows and nondetectable receptors. Treat retrospective rankings as associations. SKIP3 identifies unavailable required inputs or an unavailable original runtime. FAIL2 identifies invalid data or a failed run.

[Command and comparison results](../../literature/nichenet/README.md) · [Published activities and figure sources](../nichenet/REVIEW-PUBLISHED.json)

---

# LCV genetic causality proportion

250 papers · 586 named tools · 374 validated families (130 native, 244 upstream) · 3,011 of 3,011 uses reviewed · 191 missing labels.

LCV estimates the genetic causality proportion for two GWAS using mixed fourth moments, LD scores and a block jackknife. Native Java harmonizes effect alleles and fits the model. The original command runs a separately supplied R installation. All 100 scalar statistics from ten lipid and coronary disease runs agreed with original R. The authors’ premerged LDL data (1,037,026 SNPs) reproduce the printed GCP 0.87 and P = 3.6 × 10⁻⁵⁷. Their separate Zenodo inputs (1,028,011 SNPs) give GCP 0.86551 and P = 3.04 × 10⁻⁵⁷. Eight of the original method paper’s 30 lead pairs have P values floored at 10⁻²⁰ in Supplementary Table 12. P131 describes a posterior median. The public RunLCV program returns a posterior mean. The article does not release its exact first-order factor summary statistics and paired input. Six sensitivity runs used four component traits, two alternative composites and public PGC depression data excluding 23andMe. All 60 fitted statistics were compared with original R.

**Warnings and required actions**

Use matching genome builds, trait order, effect alleles and European LD scores for the published benchmarks. Review palindromic, unmatched and duplicate variants. Check genetic correlation, trait heritability Z-scores, intercepts and block count before interpreting direction. Record the significance threshold used for regression. Morrison et al. used 30. Keep the premerged RDS and the Zenodo reconstruction distinct. GCP measures relative genetic causality under a single-latent-variable model. SKIP3 identifies missing inputs or a missing original installation. FAIL2 identifies invalid data or execution failures.

[Command and comparison results](../../literature/lcv/README.md) · [Published method and comparator tables](../lcv/REVIEW-PUBLISHED.json)

---

# TISSUE spatial prediction intervals and uncertainty-aware testing

250 papers · 586 named tools · 373 validated families (129 native, 244 upstream) · 3,011 of 3,011 uses reviewed · 192 missing labels.

TISSUE estimates uncertainty in spatial gene predictions from held-out measured genes and a spatial neighbor graph. Java supports SpaGE cross-fitting, graph construction, calibration, prediction intervals, multiple-imputation t-tests, held-out coverage and P009 concordance. The original command invokes the selected Python source. The independent mouse benchmark tested 286,720 held-out intervals for hippocampal seqFISH and primary-cortex STARmap. At 90% nominal coverage the measured fold-weighted coverages were 85.15% and 87.84%. The authors’ Figure 2f provides 21 mouse calibration curves across seven datasets and three predictors. All 40 released numeric P009 concordance decisions matched. Reapplying the cohort criteria selected 26,209 cells versus the notebook’s 26,222. P009 used TISSUE to assess uncertainty in imputed spatial expression and test neighborhood effects in the ageing mouse brain.

**Warnings and required actions**

Use matched cell and gene IDs, held-out calibration predictions and the spatial coordinates or graph that generated the fit. Keep P009 and 1.0.1 release settings explicit. Original coverage excludes zero observed expression, prediction or uncertainty, uses strict interval endpoints and weights folds by the number of held-out genes. Inspect excluded values, pooled group fallbacks and missing intervals. P009’s 15 principal components exceeded the available rank in all ten reconstructed folds. Record any reduced rank and treat the resulting intervals as a sensitivity analysis. SKIP3 identifies missing prerequisites. FAIL2 identifies invalid inputs or execution failures.

[Command and comparison results](../../literature/tissue/README.md) · [Published mouse calibration curves](../tissue/REVIEW-PUBLISHED.json)

---

# SpaGE spatial expression prediction and held-out accuracy

250 papers · 586 named tools · 372 validated families (128 native, 244 upstream) · 3,011 of 3,011 uses reviewed · 193 missing labels.

SpaGE predicts the expression of unmeasured genes in spatial cells from a normalized single-cell RNA reference. Java supports principal-vector prediction, leave-one-gene-out refits, clock-matrix assembly and per-gene evaluation. The original command runs upstream Python. The original SpaGE paper reports six mouse benchmark pairings. Three pairings use 3,405 osmFISH cells with different RNA references. All three published osmFISH medians were recovered. Across two full reference comparisons, 8 of 224,730 predictions differed above 1e-7, all within the 14 flagged neighbor ties. Per-gene Spearman agreement measures prediction across spatial cells. P009 used SpaGE to transfer external mouse spatial clock features. Native and original agreed across 4,123,800 T-cell and OPC predictions. The reconstructed old-OPC difference was +4.37 months and the paper reports +4.56 months. Its uncertainty-aware differential analysis used TISSUE with SpaGE and Tangram predictions.

**Warnings and required actions**

Use consistently normalized matrices and distinct gene and cell identifiers. Hold the target gene out of the shared alignment to measure predictive accuracy. Preserve the original 50-neighbor choice, positive-cosine eligibility and principal-vector settings. Use the historical auto PCA solver and restore the original NumPy RNG state when prior draws changed it. Inspect zero or one eligible neighbor, ties and undefined weights. Preserve raw predictions and floor the entire P009 clock matrix after assembly, including measured features. Reproduce cutoff-tied membership with the matching upstream implementation. Inspect constant or incomplete genes and the reported denominator before interpreting a median. SKIP3 identifies missing prerequisites. FAIL2 identifies invalid inputs or execution failures.

[Command and comparison results](../../literature/spage/README.md) · [Full prediction and neighbor-tie results](../spage/REVIEW-FULL-PREDICTIONS.json)

---

# popV cell-type annotation and ontology evaluation

250 papers · 586 named tools · 371 validated families (127 native, 244 upstream) · 3,011 of 3,011 uses reviewed · 194 missing labels.

popV transfers cell-type labels from a reference and reports agreement across predictors. The original command invokes the 0.2.2 workflow, which completed all eight classifiers on a mouse cortex-to-hippocampus comparison. Six native operations cover majority and ontology voting, agreement with manual annotations and scoring exported SVM and random-forest models. Three Tabula Muris Senis mouse deposits supplied 2,349 held-out cells and 25,839 cell-by-method comparisons. The models were trained with 0.6.0. The unmodified 0.2.2 evaluator checked the labels, including 214 equal names outside the historical graph and 135 unresolved pairs. The P093 environment specifies popV 0.2.2. Its annotation notebook imports a checkout labeled 0.3.2. The paper’s comparisons include reference-guided cell annotation, ontology-aware and ordinary consensus, and evaluation against manual labels.

**Warnings and required actions**

Match genes, expression scaling and fitted model features before prediction. For fast plain annotation, specify supported --methods and omit OnClass. Use retrain or inference for ontology-aware OnClass. Inspect methods.tsv for completed methods and query-status.tsv for filtered cells. Preserve original method names and missing predictions. Treat predictor agreement as a vote count. Review low agreement. Where tied ontology ancestors depend on Python set iteration, supply --ancestor-order exported by the original environment with the same hash seed. Match Cell Ontology names and version exactly. Direct parent and child calls both have fine distance zero in 0.2.2. Equal names outside the graph receive an exact label. Unequal unknowns require an explicit decision to keep unresolved rows. SKIP3 identifies missing prerequisites and FAIL2 identifies invalid or failed analysis.

[Command and comparison results](../../literature/popv/README.md)

---

# sccomp cell-type composition and variability

250 papers · 586 named tools · 370 validated families (127 native, 243 upstream) · 3,011 of 3,011 uses reviewed · 195 missing labels.

sccomp fits Bayesian models for cell-type composition and variability. The original sccomp 2.0.0 Stan workflow fits real sample counts. Native Java prepares sample-level tables, evaluates posterior effects and contrasts, calculates pointwise likelihoods and predicts fitted proportions from exported draws. Two original sccomp input profiles were tested on 1,697 spleen cells from six Tabula Muris mice across three cell groups. The qualification covers count data with outlier handling and continuous proportions. P145 and P228 report sccomp use in human samples. P145 names the sccomp test in its Figure 6 legend for two contrasts in 14 neuronal culture replicates. P228 identified cycling radial glia as the only cell group increased at a reported FDR below 0.05.

**Warnings and required actions**

Preserve donor, replicate, time and batch identities and supply explicit zero counts for measured absent groups. Check the model formula, priors, convergence and outlier status. Use normalized variability draws for variability inference. Distinguish Bayesian FDR from a frequentist adjusted P value. Supply the source model matrix and align parameters and cell groups by name. Original 2.0.0 prediction can cap draws at the per-chain iteration count. Match the original draw subset when comparing its summaries. Preserve blank original chain labels when draw IDs are globally unique. Mixed labels or duplicated coefficient keys require an explicit draw mapping. SKIP3 identifies unavailable inputs or runtime. FAIL2 identifies invalid inputs or an analysis failure.

[Command and comparison results](../../literature/sccomp/README.md)

---

# Numbat single-cell copy-number and clone inference

250 papers · 586 named tools · 369 validated families (127 native, 242 upstream) · 3,010 of 3,010 uses reviewed · 196 missing labels.

Numbat infers copy-number changes and clones from single-cell RNA measurements. The original 1.4.2 workflow performs complete fits. Seven native commands cover phased pseudobulk, allele phase and segmentation, joint genotype and clone probabilities, cluster composition and genomic concordance. The two-iteration genome-wide ATC2 fit reproduced 20 original tables and eight figures for 173 cells and five clones. Across 50 profiles, native genomic concordance matched Numbat and GenomicRanges for 1,804 base counts, 1,130 finite rates and 223 undefined rates. The method publication's five paired myeloma WGS and RNA tracks gave figure-derived pooled precision 0.996 and recall 0.959 at about 0.93 Mb per pixel. The archived notebook stores precision 0.992 and 0.983 for the same displayed expression. Both outputs give recall 0.954. P117 reports Numbat 2.6. Its release history has no matching version, and its notebook loads an already fitted object. All 48 printed class counts and 44 defined fractions reproduced. The atlas independently confirmed the 24 cluster denominators, with 1,193 cells in the general embedding and 511 in the focused subset. The donor's original phased inputs and per-cell clone assignments were unavailable.

**Warnings and required actions**

Supply one specimen's integer counts, diploid expression reference and phased alleles with matching barcodes, chromosome labels and genome build. Inspect fit-status.tsv and the final iteration. An original R baseline fallback warning means the fit used a different expression baseline; check the reported normalization and sensitivity. A no_final_fit outcome can follow loss of all CNVs or clones. Retain that outcome and investigate the original threshold warnings. A joint probability sum can exceed one by a few parts in a trillion from floating-point accumulation. Inspect the recorded tolerance and preserve the underlying values. Retain in-memory priors or full-precision source objects when comparing exact posteriors. Reloading a very small prior from the original TSV changed amplification log evidence by 3.223 in 173 cells at segment 10a while classifications stayed the same. Keep empty-cluster fractions undefined and include Other cells in known denominators. Compare one specimen per interval table using inclusive coordinates and an appropriate gap mask. Whole-genome overlap and targeted marker agreement answer different questions. SKIP3 identifies unavailable inputs or runtime. FAIL2 identifies invalid data or an analysis failure.

[Command and comparison results](../../literature/numbat/README.md)

---

# REViewer repeat pileups and manual review

250 papers · 586 named tools · 368 validated families (127 native, 241 upstream) · 3,010 of 3,010 uses reviewed · 197 missing labels.

REViewer renders haplotype-resolved repeat pileups. The original v0.2.7 command implements P179’s figure generation. Native Java exports displayed repeat sizes and position-specific read evidence, summarizes ExpansionHunter graph alignments by node, and compares analysts’ verdicts with PCR. An independent comparison checked 163 actual SVGs, including 133 published human review challenges and five technical settings for six HG002 loci. Eight alleles at four distinct HG002 loci matched phased assembly truth. The method paper’s 1,596 analyst verdicts yielded 98 unanimous genotypes among 133. The chosen disease-repeat band matched the worksheet’s ExpansionHunter sizes for 114 of 133 genotypes. Nineteen differed, including 16 at TBP. The paper reports 90 exomes and 60 genomes in its in-house screen and 2,000 SweGen alleles. The published figures include eight forced-model expanded totals that exceed the corresponding short-read sizes. Four unforced panels match the four reported pairs. In a separate public control cohort, 77 of 78 alleles agreed with phased assembly on repeat length and ACT interruption position under either graph. The original individual graph alignments for the 2,300 screening alleles are unavailable.

**Warnings and required actions**

Supply one sample’s sorted, indexed ExpansionHunter graph BAM, its genotype VCF, the same catalog, genome assembly and reference index. Match the graph’s region-extension length. The HG002 PathAligner input required 750 bp. Using the renderer’s 1,000 bp default failed. Investigate missing mates, clipping, absent bands and insufficient spanning support. A gray base can be a mismatch or soft clip. Read counts summarize displayed alignments. Review multi-node loci by motif. At ZFHX3, compare an unforced graph with the ACT-interruption model before interpreting expanded-allele length. Compare uncertain or expanded alleles with orthogonal laboratory or phased long-read evidence. Keep tied manual votes and distinguish four-class from binary concordance. SKIP3 identifies unavailable prerequisites. FAIL2 identifies invalid input or an upstream failure.

[Command and comparison results](../../literature/reviewer/README.md)

---

# RE2C correlated GWAS meta-analysis

250 papers · 586 named tools · 367 validated families (127 native, 240 upstream) · 3,010 of 3,010 uses reviewed · 198 missing labels.

RE2C combines allele-aligned GWAS estimates using their sampling-error correlation. Native Java implements the Lin–Sullivan fixed-effect analysis used by P123 with RE2C v1.0.6 and constructs correlation matrices from overlapping case/control counts. The companion original R v1.06 implementation also provides the calibrated heterogeneous-effect test. In two independently recovered disease GWAS panels, all 528 native numerical fields agreed with independent covariance solves and 627 source fields agreed exactly with direct RE2C. The Alzheimer’s/Parkinson’s studies shared 5,571 controls. Accounting for overlap reduced the fixed-effect significance count from three to two at P < 2.5 × 10⁻⁸. All eight rheumatoid arthritis/type 1 diabetes decisions agreed with published participant-level results, with the largest common odds-ratio difference of 0.0552. The public study tables yielded 311 matching lead-table entries, including repeated variants and all 11 reported heterogeneity calls. The Japanese nominal count is 25 in Table S7 and 24 in the manuscript. An exact rerun of the European meta-analysis requires the unavailable full original discovery inputs and the authors’ estimated error correlation. P243 cites Lin–Sullivan in a MAOS analysis and does not document RE2C execution.

**Warnings and required actions**

Align effect alleles, assemblies and effect scales first. Supply sampling-error correlation in the same study order as the effects. Genetic correlation is a different parameter. Omitted correlation assumes independence. For case/control overlap, verify counts and that shared participants have consistent case/control status. Use paired NA values for a missing study. Native output reports variance and standard error separately. Original LSse contains variance rounded to two decimals and can be zero. Distinguish the original calibrated RE2C P value from its intermediate unadjusted value and the fixed-effect test. Check excluded.tsv for variants with fewer than two observed studies. SKIP3 identifies an unavailable prerequisite. FAIL2 identifies invalid input or runtime failure.

[Command and comparison results](../../literature/re2c/README.md)

---

# ExpansionHunter Denovo repeat discovery and candidate review

250 papers · 586 named tools · 366 validated families (126 native, 240 upstream) · 3,010 of 3,010 uses reviewed · 199 missing labels.

ExpansionHunter Denovo discovers repeat expansions from short-read alignments. Its original 0.9.0 profiler and merger generate cohort profiles. Six native Java commands compare case and control locus or motif counts, score outliers, intersect approximate candidates with shared identity-by-descent intervals and match calls to assembly truth. The P179 candidate overlaps all five released interval rows, which represent four distinct intervals. Two were available before the discovery. In the independent SynDip benchmark, the 30× profile detected 321 of 361 pure expansions of at least 150 bp. Among 45,071 eligible call intervals, 44,158 had no matching high-confidence assembly expansion. Five WGS depths and an exome assay represent one synthetic diploid genome. The released ZFHX3 candidate has raw P=0.07864 and Bonferroni P=1. The discovery inference used shared inheritance and manual review. The individual Swedish sequencing datasets require controlled access; the published summary does not identify the exact number of corrected tests.

**Warnings and required actions**

Use the study's 0.9.0 release and a reference matching the alignments. BAM profiling streams records without an alignment index. Supply a FASTA index for CRAM and cohort merging. Verify sample identifiers, case/control labels and depth in the cohort manifest. Counts absent for a sample contribute zero. The original profile reports 30×-normalized counts while the cohort test normalizes to 40×. Review WARNINGS.md for sparse or missing controls and excluded intervals. The source permutation test samples pooled ranks with replacement. Genome positions inferred from anchored reads are approximate. For the SynDip comparison use the same assembly, confidence regions, normalized motif and 600 bp window. Check raw and adjusted P values separately and seek orthogonal confirmation of candidate expansions. SKIP3 identifies a missing prerequisite and FAIL2 identifies invalid input or failed execution.

[Command and comparison results](../../literature/expansionhunter-denovo/README.md)

---

# ExpansionHunter repeat genotyping and read-support review

250 papers · 586 named tools · 365 validated families (126 native, 239 upstream) · 3,010 of 3,010 uses reviewed · 200 missing labels.

ExpansionHunter genotypes known repeats and nearby small variants from aligned reads and a locus catalog. The original 5.0.0 release supplies graph-based genotyping. Three native Java commands review existing JSON or VCF genotypes, estimate neighboring small-variant genotypes from read counts and summarize repeat-class counts. The P179 Table S5 analysis reproduces all 27 printed percentages with its caption denominator. Using the study catalog on 91 public samples reproduced all original JSON and VCF genotype records. Both allele lengths matched the independent haplotype assemblies in 38 of 39 directly comparable donors. In independent public human data, all 865,549 repeat genotypes and 8,978,991 read-support histogram bins matched the original ExpansionHunter JSON. The records included 18,499 haploid calls and 3,023 no-calls. Among comparable genotypes, exact agreement with independent assemblies ranged from 80.9% to 96.9% across the three benchmarks. The supplement provides the study catalogs. Access to individual sequencing data usually requires Swedish ethical approval. Table S5 lists 2,299 alleles in 27 repeat classes although its caption reports 2,300 alleles.

**Warnings and required actions**

For original genotyping, supply the 5.0.0 executable, matching catalog and indexed FASTA, and alignments from the same assembly. Seeking mode needs coordinate-sorted alignments and an index named alongside the full alignment filename. Streaming accepts unindexed reads. Select the sample sex explicitly. Check caller.log for missing mates, unpaired reads, unsummarized STR alignments and HTSlib warnings. Regional alignments can omit distant mates. Use the complete alignment and inspect affected loci and reference coordinates. Use the source JSON for read-support histograms and reported ploidy. Use the VCF for the site FILTER and inspect no-calls, incomplete genotypes and low depth before interpretation. For ZFHX3 size estimates, use the published catalog without a forced AGT interruption. The study showed that forcing an interruption can mis-size uninterrupted expanded alleles. For Table S5 use the reported denominator of 2,300 and retain the one-allele shortfall. SKIP3 identifies a missing prerequisite. FAIL2 identifies invalid input or an unsuccessful operation. Follow the named corrective action in WARNINGS.md.

[Command and comparison results](../../literature/expansionhunter/README.md)

---

# Manta structural-variant calling and junction review

250 papers · 586 named tools · 364 validated families (126 native, 238 upstream) · 3,010 of 3,010 uses reviewed · 201 missing labels.

Manta detects structural variants from paired-end alignments. The original 1.4.0 workflow runs somatic and germline calling. Three native Java commands review VCF junctions, intersect published BEDPE endpoints and calculate frequencies from explicit junction and reference read counts. In P089, native Java reproduced all 55 released frequency rows, the 38 figure-workbook observations and five comparisons of the published BEDPE. In an independent SEQC2 tumor–normal pair, eleven technical replicates contained 13,135 adjacencies. BCFtools and BEDTools comparisons verified 210,160 submitted decisions, including 1,129 distinct breakend pairs resolved using mate confidence intervals. The figure used eight paired cases. The released BEDPE contains 18 rows across nine case labels. Controlled patient alignments and the original visual review decisions remain unavailable for an independent caller replay.

**Warnings and required actions**

Use the pinned 1.4.0 release and a private Python 2.7 interpreter for original calling. The upstream Manta repository was archived in 2025. Match the indexed reference, alignments and target BED to the same assembly. Supply verified VCF sample labels or an explicit eight-column site-only copy. Use both records of a reciprocal MATEID pair and inspect UNRESOLVED junctions in evidence.tsv. Point, confidence and span overlap answer different questions. Review selected alignments in IGV. For the paper’s frequency calculation, supply the reported junction and two reference counts. SKIP3 identifies a missing prerequisite. FAIL2 identifies invalid input or an unsuccessful analysis. Inspect WARNINGS.md for the affected path and recovery action.

[Command and comparison results](../../literature/manta/README.md)

---

# DELLY structural-variant calling and somatic filtering

250 papers · 586 named tools · 363 validated families (126 native, 237 upstream) · 3,010 of 3,010 uses reviewed · 202 missing labels.

DELLY detects and genotypes structural variants from aligned reads. The original 0.7.6 adapter supports calling, targeted genotyping, merging and filtering. Two native Java filters implement the historical somatic evidence rule and the P042 postfilter. P042 reports 208,540 somatic structural variants in 1,364 breast cancers. Its two printed location categories sum to 208,254, leaving 286 unallocated. P082 lists Delly2 among the software used and attributes primary Strand-seq calling to scTRIP. In six independent tumor–normal cell-line pairs, 1,049 of 5,912 previously selected records passed the historical default filter. A separate GRCh38 population-frequency sensitivity matched 127 records. Seventeen met the four P042 gates with precision-dependent support and six with split-read support alone. The release number and DELLY command are unspecified. The public supplement, README and eight analysis notebooks do not identify a DELLY-specific analysis. The primary Strand-seq findings are attributed to scTRIP.

**Warnings and required actions**

Use the reference assembly and contig names that match the alignments. Supply the actual tumor and control sample names. For historical refiltering use discovery input with explicit interval END values. Previously populated SOMATIC or RDRATIO tags can make the original 0.7.6 filter terminate. Preserve the supplied VCF and use an explicitly prepared copy. Modern BND and historical TRA labels differ. The 0.7.6 somatic filter uses split-read support at PRECISE sites and paired-end support elsewhere. For P042 choose a support convention and supply allele frequencies from a documented panel. Missing frequencies cannot be interpreted as zero. Inspect WARNINGS.md and evidence.tsv for unavailable inputs or unassessable sites. SKIP3 identifies a missing prerequisite. FAIL2 identifies an invalid or unsuccessful analysis.

[Command and comparison results](../../literature/delly/README.md)

---

# metilene differential methylation

250 papers · 586 named tools · 362 validated families (126 native, 236 upstream) · 3,009 of 3,009 uses reviewed · 203 missing labels.

metilene tests for differential methylation in two groups. Native Java prepares matrices from sorted bedGraphs, tests predefined regions and individual CpGs, and filters signed region calls. The original adapter runs the 0.2-8 binary for discovery, predefined regions and individual CpGs. P174 retained 598 regions, 585 with higher methylation in cases and 13 with lower methylation. In B cells and monocytes from three matched healthy donors, 269 of 1,934 chromosome 21 candidates met the signature cutoffs at depth ≥5, compared with one at depth ≥31. The original Perl post-filter on separate measured colorectal tumor and normal samples retained 22 of 314 discovered regions, 25 of 613 predefined regions, and zero of 11,150 individual CpGs under its default ten-CpG minimum. The article reports 817 discovery regions and releases 598 signature regions with group means and adjusted P values. The study does not specify a metilene version or release the original sample-by-CpG matrix.

**Warnings and required actions**

Use sorted nonoverlapping bedGraphs and declare fraction, percent or count units. Matrix positions use union segment ends. Divide the Table S8 percentage-point differences and group means by 100. P174 discovery uses q < 0.05 and absolute difference ≥ 0.10. Signature selection uses q < 0.01 and absolute difference > 0.10. Both require at least ten CpGs and positive length. Supply integer BED coordinates. The historical parser can misread scientific notation. Pin the original executable by checksum. Two 0.2-8 builds gave 314 versus 185 discovery regions on the same human panel. Native tests require complete fractions or explicit --missing drop-site. Inspect the number of excluded sites. Check coverage before comparing adjusted P values. On a 598-target blood panel the original emitted a row for an empty interval. Java used 597 covered intervals for multiplicity correction, so q values differ despite matching raw statistics. At higher depth the original emitted zero rows while Java found 15 covered intervals. Inspect WARNINGS.md for missing or malformed inputs and empty results. SKIP3 identifies an unavailable prerequisite. FAIL2 identifies an invalid or unsuccessful analysis.

[Command and comparison results](../../literature/metilene/README.md)

---

# MethylDackel counts, bias and regional methylation

250 papers · 586 named tools · 361 validated families (125 native, 236 upstream) · 3,009 of 3,009 uses reviewed · 204 missing labels.

MethylDackel measures methylation from bisulfite alignments. The original adapter runs extraction, methylation-bias diagnostics, strand merging and per-read CpG summaries. Native Java combines strand counts, calculates three regional rate summaries, and audits per-read CpG fractions. P174 used extract and mbias on deduplicated alignments. Applying the native rate calculation to independent healthy white-blood-cell data yielded 4,784 checked region rows across eight profiles. The 598 selected regions include 585 with higher methylation and 13 with lower methylation in cases. The workflow pins MethylDackel 0.5.2, and invokes extract and mbias. The paper releases 598 selected regions and group summaries. Participant-level reads, processed counts and the exact regional averaging formula were unavailable.

**Warnings and required actions**

Supply assembly-matched indexed FASTA and coordinate-sorted indexed alignments for extraction. Use single-base counts for strand merging. The original standalone merger can return zero after emitting a partial file on an unknown contig. Match contig names to the FASTA. The 0.5.2 per-read path can evaluate the base after a low-quality base without retesting its quality. Use strict mode to test each aligned base and compare both modes when it matters. Pass decimal flag masks to the original commands. Version 0.5.2 treats hexadecimal masks such as 0xD00 as zero. A strict depth above 30× uses --min-depth 31. Read-pooled and site-averaged fractions use different denominators. Missing coverage produces NA. SKIP3 identifies missing inputs or software. FAIL2 identifies an invalid or unsuccessful run. Follow WARNINGS.md before retrying.

[Command and comparison results](../../literature/methyldackel/README.md)

---

# VEST4 transcript scores and two-paper benchmarks

250 papers · 586 named tools · 360 validated families (124 native, 236 upstream) · 3,009 of 3,009 uses reviewed · 205 missing labels.

VEST4 retrieves transcript-specific scores for human missense variants. Native Java retains transcript and protein identifiers, records missing slots, and optionally aggregates matched scores. The toolbox also computes the study benchmarks and published evidence categories. The original OpenCRAVAT adapter runs the VEST module. P103 used dbNSFP 4.7 for predictor comparisons. The published workbook assigns multiple finite scores to 127 distinct alleles. On chromosomes 11 and 19, all 53 distinct reported values for 26 such alleles occur among the original dbNSFP 4.7a transcript scores; only 26 values are allele maxima. The all-case capped average precision reproduces the paper’s 0.923651345. P174 reported the raw score for each study transcript. P091 mentioned unversioned VEST as a component of REVEL. The 11 published scores match the selected transcripts across 37 original dbNSFP transcript slots. None of the 11 allele maxima matches the reported score. Substituting the variant-level rankscore preserves the 11 broad color directions but changes six evidence strengths.

**Warnings and required actions**

Match genome assembly, forward alleles, transcript, protein and amino-acid change. Keep VEST4_score distinct from the variant-level VEST4_rankscore. Use explicit max or mean aggregation only for the intended question. Missing slots retain their positions. A GRCh38 query with an index on hg19 columns or zero-based coordinates scans the primary columns and issues a warning. The restricted P103 case-group benchmark remains unresolved. SKIP3 identifies missing inputs or software. FAIL2 identifies an invalid or unsuccessful run. Read WARNINGS.md for corrective action.

[Command and comparison results](../../literature/vest4/README.md)

---

# BayesDel missense scores and two-paper benchmarks

250 papers · 586 named tools · 359 validated families (123 native, 236 upstream) · 3,009 of 3,009 uses reviewed · 206 missing labels.

BayesDel supplies allele-specific scores for human missense variants. Native Java retrieves published scores, benchmarks classifiers, compares severity groups, and applies the published noAF evidence bins or P174 display rules. The original Ensembl VEP plugin adapter runs the upstream score lookup. P103 used dbNSFP 4.7 for comparison with popEVE. At 25,472 distinct GRCh37 alleles, the original noAF scores agree with all 24,630 published scores. The original table also has scores for 837 alleles left unscored in the supplement; five alleles lack an original score. The all-case benchmark reproduces published average precision at 2,982 positives. The restricted cohort definition remains unresolved. P174 used the predictions to assess 11 KDM2A variants. All 11 KDM2A missense alleles were matched across the two published genome builds. The 22 allele-specific UCSC addAF and noAF values agree within single-precision rounding. The dbNSFP ranks and predictions were checked separately. All 11 displayed S2 values use addAF, although the cited Pejaver calibration applies to noAF. Seven of the 11 evidence colors agree using the calibrated model.

**Warnings and required actions**

Match the genome assembly, forward REF/ALT and score model. The addAF model includes maximum allele frequency. UCSC's GRCh37 alternate-base tracks require a matching indexed FASTA. Keep missing scores separate from zero. P174 displayed addAF values against cutoffs calibrated for noAF. Select noAF for that calibration and label a literal paper replay separately. SKIP3 identifies missing files or a required runtime. FAIL2 identifies invalid inputs or failed execution. See WARNINGS.md for the affected records and corrective action.

[Command and comparison results](../../literature/bayesdel/README.md)

---

# Seaborn statistical plots and clustered heatmaps

250 papers · 586 named tools · 358 validated families (122 native, 236 upstream) · 3,009 of 3,009 uses reviewed · 207 missing labels.

Seaborn plots labelled measurements, fitted regression lines, kernel densities and clustered matrices. Native Java exports the displayed coordinates or matrix and the row and column linkage trees. The original Python adapter supports the documented upstream plot operations. P009 uses regression lines and kernel densities for brain aging. P014 uses PCA and clustered heatmaps of metabolites from archaeological sites. P072 reports joint seaborn/Matplotlib visualization of GWAS results. P157’s released code identifies heatmaps and density plots. P174 used a methylation clustermap. P250 reported the package version without attributing a figure panel to it. The released table has case and control means for each of 598 regions. The published dendrogram has four predicted loss-of-function carriers, nine missense carriers and 16 controls. The two main branches contain eight and 21 participants. Their individual regional values were unavailable.

**Warnings and required actions**

Check missing values, scaling axes and input labels before clustering. Constant profiles can produce undefined scaled values or distances. Keep the random seed and bootstrap count with regression intervals. QQ plots need quantiles on the intended scale. P174's public case and control means cannot recover individual methylation profiles. SKIP3 identifies a missing input or runtime. FAIL2 identifies invalid data, options or an unsuccessful run. Review WARNINGS.md before interpreting a plot.

[Command and comparison results](../../literature/seaborn/README.md)

---

# BWA-meth alignment of converted human methylation reads

250 papers · 586 named tools · 357 validated families (121 native, 236 upstream) · 3,009 of 3,009 uses reviewed · 208 missing labels.

BWA-meth aligns bisulfite or enzymatically converted reads while preserving their original sequence and cytosine-conversion strand. The original BWA-meth 0.2.2 workflow indexes references and aligns single-end, paired or interleaved FASTQ with BWA MEM. Native Java prepares the converted reference and reads. SAMtools can also create a coordinate-sorted BAM. P174 The P174 study workflow pins BWA-meth 0.2.2, BWA 0.7.17 and SAMtools 1.11. The study’s raw participant reads and deduplicated alignments were unavailable for an exact alignment replay. Independent human methylation reads were used to check the aligner. Among the 598 selected regions in the supplement, 585 had higher methylation in cases and 13 had lower methylation. MethylDackel supplied the methylation calls. The source review added 19 reported software uses across 12 papers. Of the seven newly identified tools, seaborn, BayesDel, VEST4, MethylDackel and metilene now have validated operations in the toolbox. The remaining two are Image Studio/Lite (six papers) and MutPred2 (one). The P174 audit records recruitment, database and deposition roles separately from analysis software. Tools present only in the linked pipeline and BWA-meth’s internal aligner are identified in the source record.

**Warnings and required actions**

Use the same human assembly for indexing and alignment and keep the original FASTQ mate order. For original alignment install BWA-meth 0.2.2, BWA and SAMtools. Version 0.2.2 strips leading lowercase r/f characters from mapped contig names and truncates headers at a colon. One control relabeled 388 real alignments to an all-N decoy. Rename affected contigs consistently in the reference and annotations before indexing. P174’s samtools view -m 4G applies a four-base read filter. Optional BAM sorting here retains all reads. Inspect mapped counts, strand tags and warnings before interpreting methylation rates. For unmapped records with the reverse flag, 0.2.2 keeps the original sequence and reverses qualities. This affected 277 of 50,000 measured primary reads. Recover these reads from the original FASTQ. SKIP3 identifies a missing file or runtime. FAIL2 identifies an invalid input, incomplete output or failed run.

[Command and comparison results](../../literature/bwa-meth/README.md)

---

# IBIS shared segments in ancient and modern human genomes

250 papers · 579 named tools · 356 validated families (121 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 202 missing labels.

IBIS calls long identity-by-descent segments from unphased diploid genotypes. Java detects IBD1, IBD2 and individual HBD, prepares genetic maps, estimates pairwise kinship and evaluates segment overlap. The original IBIS 1.20.9 executable is also available through a validated adapter. P078 The authors released 8,000 benchmark replicates. The IBIS results include 500 positive precision values in the 5–6 cM bin, below the documented 7 cM default. The exact original downsampled calls and 134 curated segments were unavailable. Separate chromosome 3 checks used six Hazelton individuals and five study negative controls.

**Warnings and required actions**

Check the genetic map units and the PLINK FAM order. The qualified original IBIS 1.20.9 build misreads sample slots 33–64 in each 64-person block. In each of two 99-person panels it reported 595 false whole-chromosome IBD2 calls. Use native ibis detect or the documented original panel-union script, which checks all pairs with at most 32 people per run. SKIP3 reports an unavailable input or runtime. FAIL2 reports an invalid input or failed analysis. When evaluating calls, use --fam to reconcile FID:IID and IID labels and verify that the truth and call sets share sample pairs. Read the run warnings before using results.

[Command and comparison results](../../literature/ibis/README.md)

---

# HapNe-IBD demographic history from shared genomic segments

250 papers · 579 named tools · 355 validated families (120 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 203 missing labels.

HapNe-IBD estimates recent effective population sizes from shared genomic segment lengths. Java prepares phased chromosome-arm genotypes and histograms, predicts segment counts and fits constant or fixed-knot demographic histories. The original Python workflow performs regularized inference, arm resampling and uncertainty estimation. P180 Four measured Armenian groups were reanalyzed from 36 public genomes. The 39-arm analysis found 33 Central, 10 Eastern, 123 Western and 141 Sasun segments at least 3 cM long before truncation by the histogram length range. Sasun had the lowest estimate in both analyses for all 100 comparable generations, but none of the 400 new uncertainty intervals overlapped the digitized published bands. The authors did not specify the HapNe release or deposit the exact phased inputs used for Figure S15.

**Warnings and required actions**

Supply the full diploid sample count, including people without a retained segment, the matching genetic map and a histogram for every analyzed chromosome arm. HapNe-IBD assumes contemporaneous samples. Check region filtering and sparse or near-boundary fits before interpreting the trajectory. SKIP3 reports an unavailable input or runtime. FAIL2 reports invalid input or a failed analysis. Read WARNINGS.txt and retry with a fresh output directory.

[Command and comparison results](../../literature/hapne-ibd/README.md)

---

# RareEffect gene heritability and rare-variant effects

250 papers · 579 named tools · 354 validated families (119 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 204 missing labels.

RareEffect estimates gene heritability and variant effects using loss-of-function, missense and synonymous variants. Java prepares allele dosages, fits quantitative or binary traits, scores participants and summarizes the released estimates. The original SAIGE v1.5.2 workflows fit genes and calculate risk scores from PLINK genotypes. P141 The authors released 3,034 gene–trait estimates and 407,378 effect rows across 100 UK Biobank phenotypes. Measured public validation used LDLR gene expression in 445 GEUVADIS participants and recorded sex as a negative control in 2,504 participants. In an independent 3,202-sample APOC3 panel, 50 participants had nonzero scores from verified allele dosages. The archived reader changed five scores when a group revisited the first BIM marker. Serum triglycerides were unavailable. Re-estimating the UK Biobank models and evaluating individual prediction requires authorized participant data.

**Warnings and required actions**

Check the PLINK ALT and REF convention, retained annotation groups and sample identifiers. The archived PLINK reader can misread the first BIM marker when a group revisits it after another marker. Check marker order and compare the scored genotypes. Fit one gene at a time. A large dense Java model can exceed its memory allowance. Use the original sparse R workflow if needed. SKIP3 identifies unavailable inputs or runtimes. FAIL2 identifies invalid data or failed execution. Read the warnings and retry in a fresh output directory.

[Command and comparison results](../../literature/rareeffect/README.md)

---

# SUPPA2 and P201 human alternative splicing

250 papers · 579 named tools · 353 validated families (118 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 205 missing labels.

SUPPA2 quantifies alternative splicing from transcript annotations and abundances. Java generates strict and variable-boundary event definitions, creates Salmon expression matrices and estimates event or transcript PSI. The original 2.3 and 2.4 workflows also run differential splicing and event clustering. P201 The original study script requested strict definitions for seven event classes. The exact Ensembl release yielded 297,986 definitions matching the original, including 123,567 in the five classes used downstream. An independent human chromosome 19 comparison checked 80,828 event and isoform rows across strict, variable and pooled annotations. The paper reports 419, 515 and 738 significant event incidences across three population contrasts. The printed and plotted population sharing counts disagree. Original whole-blood TPMs from 115 participants require controlled access. In two independent public libraries, exact GENCODE identifiers yielded no finite PSI values against this Ensembl annotation. Explicit stable-ID matching yielded 104,285 finite and 142,849 missing values.

**Warnings and required actions**

Check the genome assembly, transcript IDs and annotation release. A missing transcript can produce NA in event PSI. A zero denominator yields an undefined ratio. SKIP3 records a missing input or runtime. FAIL2 records invalid input or an upstream process error, including the original 2.3 classical differential test that failed on the measured tutorial data. Inspect the run warnings, correct the input and use a fresh destination.

[Command and comparison results](../../literature/suppa2/README.md)

---

# CAVIAR and the P104 human brain cis-eQTL fine-mapping

250 papers · 579 named tools · 352 validated families (117 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 206 missing labels.

CAVIAR fine-maps a single locus from signed Z scores and LD. Java converts signed PLINK pairs into position-ordered inputs and fits the source likelihood with a specified causal-count cap. The original adapter verifies CAVIAR 2.0 and 2.2 and reports set weights, marginal causal posteriors, credible sets and causal-count probabilities. P104 The P104 supplement reports 44,185 gene–cell entries across eight classes and 80,291 across 24 subclasses. Exact per-locus posteriors and cohort LD were unavailable. Independent GTEx frontal-cortex checks at four reported loci returned three concordant sets and one excluded locus. A separate 445-person GEUVADIS LDLR analysis used 70 measured common variants, with 65 selected in the one- and two-causal models. The packaged preparation is checked against the deposited Perl converter on 2,415 signed PLINK correlations.

**Warnings and required actions**

Check signed dosage alleles, Z/LD order and the source model version. The original set-selection weight is normalized across variants. Marginal causal probabilities also reflect null-model mass. SKIP3 identifies a missing runtime or input, a version mismatch, or an excluded study locus. FAIL2 reports invalid LD, a failed original likelihood or inconsistent posterior outputs. Review WARNINGS.md and diagnostics, then choose a fresh destination.

[Command and comparison results](../../literature/caviar/README.md)

---

# STAAR and the P154 rare-variant association comparison

250 papers · 579 named tools · 351 validated families (116 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 207 missing labels.

STAAR tests rare-variant sets for association using functional annotations. Java calculates Burden, SKAT and ACAT-V from keyed scores and covariance, combines their weighted components, and applies the P154 corrections. The original R adapter fits quantitative or binary null models, supports kinship in the standard profile, and runs each requested gene and mask. P154 Published P154 figures report 255 STAAR discoveries in training traits and 70 in held-out traits. The held-out replication curve marks rank 69. Participant-level UK Biobank data require approved access. Independent LDLR tests matched original fits on measured expression in 445 GEUVADIS participants and on recorded sex as a population-adjusted negative control in 2,504 1000 Genomes participants.

**Warnings and required actions**

EAC sums the input effect-allele dosages across a mask before MAF filtering. The cumulative minor allele count describes the variants retained by the test. P154 skips raw EAC below 10 and retains variants with MAF strictly below 0.001. Selected findings alone cannot establish the full study denominator. SKIP3 identifies unavailable dependencies or inputs, or a batch without eligible masks. FAIL2 identifies invalid data, failed original models or incompatible options. Read WARNINGS.md and runtime.log before retrying in a fresh directory.

[Command and comparison results](../../literature/staar/README.md)

---

# DEXSeq and the P201 differential transcript usage analysis

250 papers · 579 named tools · 350 validated families (115 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 208 missing labels.

DEXSeq tests differential exon or transcript usage. The Java commands prepare feature counts and within-gene alternatives, calculate exact per-gene q-values, summarize isoform fractions and evaluate published switches. The original Bioconductor adapter fits the negative-binomial model and supports the P201 transcript workflow, including robust abundance correction when covariates are supplied. P201 All 509 released transcript–contrast rows were checked. The strict switch criteria pass 506 using printed values, with three on the rounded dIF boundary. All 9,639 listed exon coordinates match Ensembl 110. The raw participant counts require approved EGA access. A separate six-sample GEUVADIS analysis checked 646 measured transcripts in 195 genes against independent original R fits.

**Warnings and required actions**

Use the complete tested feature family and the intended count-based contrast. P201 rounds estimated counts and turns off independent filtering. Undefined isoform fractions and unavailable p-values remain visible. Inspect robust-regression nonconvergence before interpreting corrected fractions. SKIP3 identifies missing software, a release mismatch or missing inputs. FAIL2 identifies invalid keys, confounded conditions or a failed fit. Read WARNINGS.md and runtime.log and rerun in a new output directory.

[Command and comparison results](../../literature/dexseq/README.md)

---

# eQTLEnrichment and the P153 human eQTL benchmark

250 papers · 579 named tools · 349 validated families (114 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 209 missing labels.

eQTLEnrichment benchmarks published human annotation intervals against eQTLs. Native Java prepares interval and gene inputs, calculates enrichment and target-gene recall by distance and score threshold, and reconstructs metrics from deposited count tables. The original v1.0 workflow runs the authors’ statistical Snakemake, R and bedtools rules with user-supplied matched biosamples and common variants. P153 The authors’ released fine and coarse tissue comparisons provide 3,757 matched rows. Independent interval processing recovers all 50 checked counts for K562 blood and spleen. A separate chromosome 22 GM12878–LCL reanalysis found 4.69-fold enrichment and correct-gene recall of 14/76 using a public European 1000 Genomes background; the deposited genome-wide enrichment was 7.01.

**Warnings and required actions**

Use a common assembly and coordinate convention, explicit tissue matches and the intended common-SNP background. A missing or zero denominator can produce a missing or infinite metric. Inspect counts and affected tissues before interpretation. The original uses distinct counting rules for variants and variant–gene pairs. Threshold inclusion and the handling of empty intersections can affect comparisons. SKIP3 identifies missing files, runtimes or incompatible source. FAIL2 identifies invalid input, failed original rules or incomplete output. Correct the named issue, check runtime.log and choose a fresh output directory.

[Command and comparison results](../../literature/eqtl-enrichment/README.md)

---

# AllelicSeries COAST-SS and P204 lipid associations

250 papers · 579 named tools · 348 validated families (113 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 210 missing labels.

AllelicSeries tests whether the effects of rare coding variants within a gene vary across functional classes. Java runs the COAST-SS burden, allelic SKAT and omnibus summary tests. The original R adapters run COAST-SS and individual-level COAST and produce marginal statistics and LD from individual data. The qualified CRAN releases are 0.1.1.2 and 0.1.1.5. P204 Figure 5 reports 108 associations across 64 genes and four lipid traits. The public MVP-only reanalysis had at least three eligible variants for 68 of these pairs, and 33 passed the paper's per-trait threshold. It used ancestry-specific MVP summary statistics, public coding annotations and identity LD. The original combined UK Biobank/MVP analysis used UK Biobank LD. P204 reports version 1.1.2. Its exact correspondence to the archived 0.1.1.2 release remains unresolved.

**Warnings and required actions**

Align allele orientation, variant IDs, sample IDs and annotation definitions before fitting. Missing LD invokes an identity matrix, and a missing variant class can produce a zero coefficient and SE. Check the component results when the omnibus remains reportable after an allelic SKAT failure. For the independent GEUVADIS analysis, 445 participants supplied LDLR expression and nine retained missense variants. Both release-specific COAST and COAST-SS omnibus P values were 1. SKIP3 identifies a missing input or R dependency or an unavailable original option. FAIL2 identifies invalid data or an unreportable model. Verify allele counts, phenotype coding and the named issue in WARNINGS.md before rerunning in a fresh output directory.

[Command and comparison results](../../literature/allelicseries/README.md)

---

# ashr adaptive shrinkage and P244 platelet enrichments

250 papers · 579 named tools · 347 validated families (112 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 211 missing labels.

ashr fits univariate adaptive shrinkage models to effect estimates and standard errors. Native Java learns normal or uniform mixture priors, computes posterior summaries, sign probabilities, false-sign rates and intervals, and derives the Fisher log odds ratios and standard errors used in P244. The original R 2.2-63 adapter also fits truncated normal components and supports the original Student-t likelihood for applicable mixture families. P244 Two separate original fits on the reconstructed 12 platelet and nine PanglaoDB tables reproduce all 21 positive-enrichment bar heights and all 19 visible false-sign colors within the resolution of Figure S20. Two zero-cell platelet tables have negative-infinite log odds and missing SE; the original returns zero positive probability and a local false-sign rate of 0.16051 for both. The supplemental Enrichr panel is retained as a separate marker-source comparison.

**Warnings and required actions**

Use full background membership counts including top genes for P244 and fit the two study panels separately. Inspect observations with missing SE and original probabilities inherited from the fitted prior. Keep Figure S20's marker source distinct from the expanded Enrichr list. Inspect optimizer warnings and fit convergence. On the measured Pasilla panel the original cxxMixSquarem solver exited with a segmentation fault. A credible-interval request on the missing-observation profile also failed. Use an available solver or inspect the affected inputs and original R log. SKIP3 identifies missing inputs, R or the pinned package. FAIL2 identifies invalid arguments, original-process failures or incomplete outputs. Correct the named issue and choose a fresh output directory.

[Command and comparison results](../../literature/ashr/README.md)

---

# GSA-MiXeR gene-set heritability and enrichment

250 papers · 579 named tools · 346 validated families (111 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 212 missing labels.

GSA-MiXeR estimates partitioned gene-set heritability and enrichment from GWAS summary statistics, LD and gene annotations. The original workflow splits summary data by chromosome, packs LD, fits baseline and full models, and runs MAGMA 1.10 competitive gene-set tests. Native Java partitions SNP heritability by gene set, reconstructs the original ST5/ST7/ST9 reports and applies P131’s exploratory and MAGMA criteria. P131 Of 665 published exploratory rows, 655 match both stated criteria using the printed values. Ten report enrichment below one. The paper lists 50 conservative results and six trait–set pairs appear in both lists. The 715 displayed enrichment ratios agree with the rounded heritability fractions. Reanalysis of four factors on chromosomes 21 and 22 tested three open GOA sets. None passed either its positive-AIC or MAGMA Bonferroni screen.

**Warnings and required actions**

Keep the baseline JSON and its per-SNP table together, and use matching chromosome and reference SNP order. Read gene-set standard errors and the original logs. Use the actual number of MAGMA tests for multiple-testing correction. The study did not release every hypothesis-family size. Check the 10 exploratory rows with enrichment below one against the stated rule. The regional GOA memberships and regional MAGMA background define the scope of the reruns. DrugBank ATC membership requires separate access. P035 uses ordinary MiXeR for genetic overlap. SKIP3 identifies unavailable inputs or runtime dependencies. FAIL2 identifies invalid data, incomplete outputs or original-stage failures. Restore or correct the named item and use a new output directory.

[Command and comparison results](../../literature/gsa-mixer/README.md)

---

# MiXeR genetic architecture and overlap

250 papers · 579 named tools · 345 validated families (110 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 213 missing labels.

MiXeR estimates trait-specific and shared causal variation from GWAS summary statistics and an LD reference. Its four original commands fit and test one- and two-trait models. Native Java derives architecture from original model parameters, combines replicate estimates, screens traits on effective sample size and heritability, computes overlap from published counts and effect correlations, and estimates the sample size needed to capture a specified fraction of heritability from original power curves. P035 The paper selected seven traits by its reported power threshold and included anorexia nervosa after reviewing its near-threshold result and AIC. Using the printed inputs and their rounding, 27 of 28 Dice scores, 20 genetic correlations and 17 within-shared concordance fractions are compatible with their published values. For ADHD–anorexia nervosa, the two chromosome 21 fits gave Dice 0.318 and 0.439, and genetic correlations −0.200 and −0.020. The genome-wide paper reported 0.82 and 0.16. Both chromosome fits had negative AIC differences against both overlap boundaries.

**Warnings and required actions**

Use a matching LD panel, trait alleles and replicate extraction lists. Keep fitted parameters in trait order and inspect the optimizer and evidence for distinguishable overlap boundaries. With four threads, seven of 37 ADHD–anorexia bivariate estimates exceeded the replay tolerance (largest absolute difference 6.68 × 10⁻⁷). Both overlap-boundary AIC decisions agreed. With one thread all 183 model, estimate and optimizer numbers matched exactly. Use one thread and a fixed seed for numerical replay. A single-chromosome result covers only that reference universe. P131 used the separate GSA-MiXeR gene-set model. SKIP3 identifies a missing or incompatible runtime or input. FAIL2 identifies invalid input or an unsuccessful analysis. Read WARNINGS.md and the original log before rerunning.

[Command and comparison results](../../literature/mixer/README.md)

---

# EWCE brain cell-type enrichment

250 papers · 579 named tools · 344 validated families (109 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 214 missing labels.

EWCE compares the summed cell-type specificity of a target gene list with the same sum in size-matched random lists. Native Java tests a prepared specificity matrix and applies BH across factors and cell types in each stage, dataset and region. The original R adapter performs species mapping, length/GC-matched or cell-type-conditional sampling and returns its complete bootstrap object. P035 Of 210 printed EWCE comparisons, 18 had FDR below 0.05. A reanalysis of ten adult Siletti cell groups used 100,000 draws per list. With the historical default background, the p-factor in oligodendrocyte precursors (FDR 0.00120) was the only one of two published associations to cross 0.05 again. Internalizing in Bergmann glia had FDR 0.44635. With all expressed genes as background, neither published association crossed 0.05 and five other associations did. The exact original references, gene background and FDR families remain unavailable.

**Warnings and required actions**

Supply the CTD species, annotation level, target genes and intended background. Inspect the effective hit count and the number of resamples before interpreting empirical zeros. In P035 the FDR family spans multiple target lists. SKIP3 identifies missing files, software or required reference resources. Restore the named dependency. FAIL2 identifies invalid inputs or an unsuccessful enrichment. Inspect WARNINGS.md and runtime.log, then choose a new output directory.

[Command and comparison results](../../literature/ewce/README.md)

---

# MAGMA.Celltyping brain-cell enrichment

250 papers · 579 named tools · 343 validated families (108 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 215 missing labels.

MAGMA.Celltyping tests whether genes associated with a trait have higher specificity for a cell type. Native Java prepares gene covariates and top-decile sets, and combines the paper’s separately adjusted method probabilities. The original R adapter runs linear gene-property and top-decile competitive tests on MAGMA gene statistics and an EWCE cell-type reference. P035 In Supplementary Tables 48 and 49, all 210 comparisons agreed on the reported average’s 0.05 cutoff (19 fetal and four adult). Recalculation from rounded method values differed by at most 0.00069. Among 30 adult Siletti comparisons, 14 were significant in the paper. The two-sided model marked 15 and shared eight with the paper. The package’s positive-direction model marked 14 and shared the same eight. P055 cites prior enrichment results. P125 uses a specificity protocol for stratified LD score regression.

**Warnings and required actions**

Use matched gene-level LD and statistics, check the organism and select the intended reference level. Review missing cell types or gene mappings and report the two original adjusted probabilities alongside their average. The average has no established false-discovery guarantee. The exact study CTDs and complete correction groups are unavailable. For the fetal Polioudakis reference, the secondary source contained 1,700 of 33,976 original barcodes. A new whole-atlas fit requires the original counts or complete cell-class means. For large samples, use the input N and inspect the MAGMA mean-N header separately. SKIP3 identifies missing software or input files. FAIL2 identifies invalid input or an analysis without reportable results.

[Command and comparison results](../../literature/magma-celltyping/README.md)

---

# BridgePRS cross-ancestry polygenic scores

250 papers · 579 named tools · 342 validated families (107 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 216 missing labels.

BridgePRS estimates cross-ancestry polygenic scores. Native Java fits a locus, transfers a fitted posterior to a target population and scores autosomal diploid PLINK genotypes with deposited weights. The Linux adapter runs the original two-population workflow using the article’s release 0.1 or the November 2023 revision. P076 The 51 deposited models produced 127,704 chromosome 22 scores in 2,504 public 1000 Genomes samples. Java scores matched the independently computed allele-count scores. The paper’s phenotype predictions use separate UK Biobank and BioMe cohorts. The 308 published figure points and 24 box medians were checked separately. P177 and P224 cite BridgePRS as background.

**Warnings and required actions**

Provide allele-aligned LD or matching genotypes for locus fitting and transfer. Inspect variant coverage and effect-allele mismatch counts before interpreting new scores. For the original workflow supply GWAS summaries, LD and scoring genotypes, and phenotype files for both populations. SKIP3 identifies missing inputs or software. FAIL2 identifies invalid inputs, runtime errors or incomplete products.

[Command and comparison results](../../literature/bridgeprs/README.md)

---

# Meta-SAIGE rare-variant meta-analysis

250 papers · 579 named tools · 341 validated families (106 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 217 missing labels.

Meta-SAIGE tests gene-level rare-variant associations across cohorts. Native Java scans reported combined probabilities and reproduces the publication function for combining supplied mask probabilities. The original R adapter runs the publication workflow from cohort-level GWAS, marker info and sparse LD files. P106 The 83 public phenotype files contain 1,500,955 gene–phenotype tests. At the exome-wide threshold the reported combined rows identify 228 associations, 211 shared with the 237 in Supplementary Table 4. Recombining the deposited mask values gives 254 associations, 235 shared. P127 cites a related per-variant SPA strategy for REMETA.

**Warnings and required actions**

Use scan-results for the deposited Cauchy rows. Meta-SAIGE can adjust the displayed mask probabilities after computing its combined test. The 435,750 out-of-range mask values prevent fresh combinations for 313,815 gene–phenotype tests. For a new analysis restore per-cohort variant summaries, marker tables, LD matrices and the authors’ SKAT fork. SKIP3 identifies missing input or software. FAIL2 identifies invalid input, failed execution or a run without a reportable mask.

[Command and comparison results](../../literature/meta-saige/README.md)

---

# MEGAHIT read assembly and contig filtering

250 papers · 579 named tools · 340 validated families (105 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 218 missing labels.

MEGAHIT assembles short reads into contigs. Native Java reads FASTA/FASTQ, filters contigs by length, and finalizes existing intermediate contigs. The original adapter assembles reads with the archived 1.1.4 and 1.2.9 distributions. P037 Published quality tables independently identify 118 participants and 707 sequenced/pseudoaligned count pairs. The archived 1.1.4 release reports 1.1.3. The paper supplied no executable checksum. P054 All 1,715 released contigs from ten Danish soil archaeal MAGs passed the reported length cutoff. All 20 original and native filter outputs matched byte for byte. The published 10,042 whole assemblies remain a separate historical result.

**Warnings and required actions**

Select the historical release explicitly and supply the original read-layer or contig-layer inputs for the command. Contig filtering verifies an existing assembly. SKIP3 identifies missing software or files and FAIL2 reports invalid input, a failed run or incomplete outputs.

[Command and comparison results](../../literature/megahit/README.md)

---

# MetaBAT2 contig depth and binning

250 papers · 579 named tools · 339 validated families (104 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 219 missing labels.

MetaBAT2 groups contigs by sequence composition and optional abundance. Native Java computes depth from alignments and summarizes contig depth within bins. The original 2.12.1 adapter runs the JGI depth program and MetaBAT2 binning. P037 Among 1,000 final MAGs, 254 carry an explicit MetaBAT tag and contain 22,591 contigs. The 407 generic bin or cluster tags do not identify a binner. This comparison used published table values. P054 In a pooled test of ten deposited Danish soil MAGs, composition-only binning placed 1,600 of 1,715 contigs into one bin. All 11 direct and packaged runs agreed. The paper used multisample depth, which was unavailable for these contigs.

**Warnings and required actions**

Match contig identifiers and lengths across the assembly, alignments and depth table. Omission of depth changes the analysis. A successful run can produce zero bins. SKIP3 identifies missing prerequisites and FAIL2 reports invalid input or failed analysis.

[Command and comparison results](../../literature/metabat2/README.md)

---

# dRep genome dereplication

250 papers · 579 named tools · 338 validated families (103 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 220 missing labels.

dRep groups assemblies and selects representatives. Native Java computes assembly statistics, filters quality, clusters supplied Mash or ANI tables, and scores representatives. Original dRep 2.6.2 workflows compare and dereplicate FASTAs with its installed tools. P037 All 1,000 final published quality rows passed the tested thresholds. The check used numerical Tables 1 and 2, with zero clinical sequences. Candidate-level clusters were unavailable. P054 Ten Danish soil archaeal genomes formed five clusters. All nine direct and packaged tables matched exactly. Four of five selected representatives matched the published roster. All 45 pairwise assignments agreed with independent GTDB R232 species labels.

**Warnings and required actions**

Preserve source genome names, quality provenance and ANI/coverage settings. Exact score ties depend on row order. SKIP3 identifies a missing input or runtime. FAIL2 identifies invalid input or an unsuccessful original comparison.

[Command and comparison results](../../literature/drep/README.md)

---

# fineSTRUCTURE, ChromoPainter and ChromoCombine

250 papers · 579 named tools · 337 validated families (102 native, 235 upstream) · 2,990 of 2,990 uses reviewed · 221 missing labels.

fineSTRUCTURE, ChromoPainter and ChromoCombine are three independently distributed programs used by P041 and P180. The native and upstream commands share the finestructure CLI. Each named program receives one family credit. P041 — All 45 displayed tree clades and 74 positive population counts agree with the open Extended Data Fig. 4A. The Tiwi clade contains exactly 34 people. The study genomes remain governed under the NCIG Governance Framework in NCI project TE53. P180 — The 86 labels in Fig. S10 identify 915 of 926 people. The clade containing all 36 Armenians also contains five other individuals. Direct and packaged painting agreed on 157,749 sites across four autosomes in the 36 available genomes. The combined correction factor was 0.436740221. In the independent 0.0.2 clustering, the common ancestor of the five Sasun samples included 33 people. All five shared a sampled cluster in 0 of 201 draws. The authors used 4.1.1 and a larger, genome-wide panel.

**Warnings and required actions**

For a new painting run, record the phase and map inputs, donor roster, runtime and parameter estimates. Check the raw regional matrices when estimating the correction factor. P041 reports fineSTRUCTURE 4.0.1 and P180 reports 4.1.1. These two historical executions are unverified. SKIP3 identifies missing inputs or runtimes and FAIL2 identifies invalid requests or unsuccessful analyses.

[Command and comparison results](../../literature/finestructure/README.md)

---

# ADMIXTOOLS2 population models and graph searches

250 papers · 576 named tools · 334 validated families (100 native, 234 upstream) · 2,984 of 2,984 uses reviewed · 221 missing labels.

ADMIXTOOLS2 fits population admixture models using allele-frequency statistics. Native Java checks admixture-event bounds for the populations in a graph. Six original R operations compute blocked f2, run qpAdm and qpWave, fit a specified graph, search topologies and compare two graphs by paired bootstrap. The verified release tag v2.0.1 installs R package version 2.0.0. P071 — All 4,536 candidate graphs matched between direct R and packaged execution across 13 independently seeded searches. Twenty-one candidates violated the published population bounds. Refitting all four printed topologies gave different scores from the paper. The historical version and seeds are unspecified. P180 — All 36 deposited Armenian whole genomes joined to the published sample table. The two reconstructions estimate 77.1% and 72.0% Iron Age Levantine ancestry by qpAdm, compared with the printed 60%. On the published fixed graph the corresponding estimates were 50.4% and 46.0%, compared with 45%.

**Warnings and required actions**

Record the genotype panel, population membership, common or quartet-specific SNP selection, graph constraints and random seed. P025 lists the R package without identifying an analysis. The original C ADMIXTOOLS programs have their own catalog entry. SKIP3 reports missing inputs or runtime. FAIL2 reports invalid inputs or unsuccessful analysis.

[Command and comparison results](../../literature/admixtools2/README.md)

---

# ADMIXTOOLS population statistics and admixture models

250 papers · 575 named tools · 333 validated families (99 native, 234 upstream) · 2,982 of 2,982 uses reviewed · 221 missing labels.

ADMIXTOOLS computes population allele-sharing statistics and fits admixture models. Five original-program adapters run qpDstat (D or f4), qp3Pop, qpAdm, qpWave and qpGraph using the 2017-06-12 source or releases 5.1 and 7.0.1. P025 — The Reporting Summary identifies 5.1 program versions. On 28 published comparisons the full public deposit agreed with all 28 Z signs and 24 significance decisions. No Z matched at printed precision. P041 — Extended Data Fig. 8 publishes aggregate comparisons. Both figure sources agree on the classifications of 15 f4 Z scores, 30 directed f3 Z scores and six adjusted rank-test P values. The underlying genotypes are governed under NCI TE53. P071 — Four program-version strings match the 2017-06-12 source. The paper separately used ADMIXTOOLS2 findGraphs in R. All 60 published Z signs and significance decisions matched with 14 Mbuti.DG outgroup individuals. No Z matched at printed precision. P180 — Ten published workbooks contain 4,067 D values compatible with the reported pattern counts at joint print precision. For 411 eligible S14 rows, two genotype selections agreed with 388 and 394 published significance decisions. The authors used the separate R implementation for their modeling.

**Warnings and required actions**

Record group order, marker selection, outgroups, program release and jackknife settings when comparing estimates. Inspect SNP counts for unsupported comparisons. SKIP3 reports missing prerequisites. FAIL2 reports invalid inputs or an unsuccessful run.

[Command and comparison results](../../literature/admixtools/README.md)

---

# HaploGrep 2 human mitochondrial haplogroup classification

250 papers · 574 named tools · 332 validated families (99 native, 233 upstream) · 2,978 of 2,978 uses reviewed · 221 missing labels.

HaploGrep 2 assigns mitochondrial haplogroups to human profiles. The adapter runs the original 2.1.16, 2.1.25 or 2.4.0 classifier on HSD, FASTA or VCF input and preserves the selected engine’s report. P002 — Bibliographic attribution only, original software citation CR82. P041 — Supplementary Note 7 credits HaploGrep2. Historical sequence data and calls are governed under NCI TE53. P045 — The Reporting Summary identifies v2.1.16 and PhyloTree Build 17. Six recoverable indexed alignments reproduced six of the 28 published assignments under both independent consensus settings. P071 — The Methods and Reporting Summary identify HaploGrep2 and the Methods specify Build 17. Table S1 has 206 assignments and one missing marker. Of 204 unambiguously linked samples, 184 labels matched releases 2.1.16 and 2.1.25, and 185 matched 2.4.0. P180 — Table S1 includes 34 new and two previously published assignments. Both external comparator genomes matched both published labels across all three releases and two consensus settings. The two public VCFs and BIM lack mitochondrial loci for checking the 34 new assignments.

**Warnings and required actions**

Record the classifier release, phylogenetic tree build and reference convention when comparing assignments. Read the release-specific column definitions. In 2.1.16, Overall_Rank is a quality score. SKIP3 identifies a missing prerequisite. FAIL2 identifies unusable input or an unsuccessful analysis.

[Command and comparison results](../../literature/haplogrep2/README.md)

---

# Tracer posterior summaries and trace plots

250 papers · 573 named tools · 331 validated families (99 native, 232 upstream) · 2,973 of 2,973 uses reviewed · 221 missing labels.

Tracer summarizes samples from Bayesian posterior trace logs. The native commands compute posterior statistics, including effective sample size, and draw trace and marginal-distribution plots. On two public primate runs, 11 of 25 parameters in the shorter run and all 25 in the longer one exceeded ESS 200. P002 records a bibliographic method attribution in reference CR104. P041 Supplementary Note 7 reports Tracer v1.7 and a strict ESS > 200 criterion. The Reporting Summary independently confirms v1.7 on page 2. Neither document identifies the patch release. The historical posterior trace is unavailable for public comparison.

**Warnings and required actions**

Specify burn-in in logged state units. Consider each chain separately when assessing mixing and read the diagnostics for parameters with a constant trace or too few samples. SKIP3 identifies a missing input. FAIL2 identifies an unusable log or incompatible explicit combination.

[Command and comparison results](../../literature/tracer/README.md)

---

# BEAST 2 Bayesian phylogenetic inference

250 papers · 572 named tools · 330 validated families (98 native, 232 upstream) · 2,971 of 2,971 uses reviewed · 221 missing labels.

BEAST 2 performs Bayesian phylogenetic inference by MCMC. The adapter runs a trusted local BEAST 2.6.0 or 2.6.7 release on a supplied XML analysis and retains its traces and sampled trees. Independent public primate controls include the original release’s relaxed-clock and skyline examples. Bibliographic method attribution only. No study data or workflow were replayed. The Methods identify BEAST 2.6.0 for mitochondrial inference. The historical inputs and posterior are unavailable for public replay. Four previously checked clade-age readings come from the published figure.

**Warnings and required actions**

Use the declared release and record the seed. SKIP3 identifies a missing input or compatible runtime. FAIL2 identifies an invalid configuration or failed execution. Review the sampled trace before interpreting estimates.

[Command and comparison results](../../literature/beast2/README.md)

---

# CIBERSORTx cell-type fractions

250 papers · 572 named tools · 329 validated families (98 native, 231 upstream) · 2,971 of 2,971 uses reviewed · 222 missing labels.

CIBERSORTx estimates cell-type abundances in bulk human gene expression. The Java workflow prepares a labelled single-cell reference, fits relative fractions from a supplied signature without batch correction, and applies optional quality filters and group comparisons to reported abundances. Licensed signature fitting and B-mode inference have separate adapter commands. Fresh licensed execution was skipped. All 112 displayed fractions were checked in 14 cortical mixtures. The 14 deposited RSEM files agreed with tximport for counts and TPM. Two eight-class reference preparations reflect different labels in the Methods (iN) and figure (AC). The trained historical signature is unavailable. The 121 displayed mixtures yielded 5,324 figure-derived abundances across relative and absolute scales. Five Wilcoxon P-values reconstructed from the figure markers agree at the reported precision with two-sided tests, although the caption specifies one-sided tests. Per-mixture fit P-values and exact original fractions were unavailable.

**Warnings and required actions**

To run signature-original or fractions-original, supply your own Stanford CIBERSORTx license and a licensed local Fractions image. Set your personal CIBERSORTX_EMAIL and CIBERSORTX_TOKEN in a private environment or credential manager. The native Java commands run without Stanford credentials. Use unlogged nonnegative expression and a matching signature. Native fitting uses zero permutations and reports the original uncomputed P-value sentinel 9999. The strict P < 0.05 filter requires a computed fit P-value. SKIP3 identifies a missing prerequisite. FAIL2 identifies an input or execution error.

[Command and comparison results](../../literature/cibersortx/README.md)

---

# ggtree phylogenetic visualization

250 papers · 572 named tools · 328 validated families (97 native, 231 upstream) · 2,971 of 2,971 uses reviewed · 223 missing labels.

ggtree draws rooted phylogenetic trees and aligns tip annotations with the displayed rows. The Java layout writes a rectangular SVG, branch coordinates and tip-aligned heatmap tiles. The original R command also renders circular, fan and slanted trees with ggtree 3.2.1. The methods name ggtree 3.2.1 for the visualization. Underlying tree inference and distance calculations are attributed separately. Supplementary Note 7 names ggtree and gives no package version. Two public renditions agree on four Figure 10 age markers within 13.2 years. The historical tree and per-tip plotting data remain unavailable. The authors report ggtree 3.2.1 for tree visualization. Figure 5D shows 18 haplogroup–allele associations; the supplement independently supports three for rs28729516. Both plotting commands also matched direct ggtree on 88 independent MUC5B haplotypes from 44 study donors. The historical IQ-TREE trees and per-tip plotting key remain unavailable.

**Warnings and required actions**

Use unique tree labels for metadata. Record the layout, ordering and branch-length units when comparing figures. For SKIP3 restore the named input or R package. For FAIL2 check the reported label, file or argument and retry in a new directory.

[Command and comparison results](../../literature/ggtree/README.md)

---

# TreeAnnotator posterior-tree summaries

250 papers · 572 named tools · 327 validated families (96 native, 231 upstream) · 2,970 of 2,970 uses reviewed · 224 missing labels.

TreeAnnotator selects a maximum clade credibility tree and estimates clade support and node heights from ordinary rooted bifurcating posterior trees. The original adapter runs the verified BEAST 2.6.0 or 2.6.7 release. The authors report an MCC tree in Fig. 4 from their BEAST 2.6.7 posterior. This entry has published-method evidence only. The authors used BEAST 2.6.0 and TreeAnnotator for the human mitochondrial MCC tree. Four published clade-age markers in Extended Data Fig. 10 read 30.8, 18.1, 28.5 and 24.0 thousand years. The historical posterior is unavailable from the public supplements. Access to study sequence data, variant calls and metadata is governed by NCIG.

**Warnings and required actions**

Set burn-in and node heights from the analysis record. BEAST 2.6.0 applies common-ancestor heights when asked to keep target heights. With nonzero burn-in its common-ancestor metadata also includes zero-filled discarded draws, while output branch lengths use retained draws. For SKIP3 restore the posterior or the correct original beast.jar. For FAIL2 inspect the stated tree, taxa, runtime or height setting. Use the original release when a posterior contains sampled ancestors or richer trait annotations.

[Command and comparison results](../../literature/treeannotator/README.md)

---

# LOVD human variant lookup and curation

250 papers · 572 named tools · 326 validated families (95 native, 231 upstream) · 2,970 of 2,970 uses reviewed · 225 missing labels.

LOVD queries dated variant exports by record ID, database ID or literal HGVS with transcript or chromosome context. The study commands reconcile all 10,228 published APC variants and all 181 JAG1 controls. The combined study table contains 9,121 ClinVar and 1,887 LOVD variants, with 780 shared. Of 6,142 initial variants of uncertain significance, 3,866 remained after the published algorithm and pilot step. The separate follow-up column brings this to 3,843. Supplemental Table S1 lists 1,877 unique database records; Figure 4 and the variant workbook attribute 1,887 rows to LOVD. The published control sets attribute two benign or likely benign and six pathogenic or likely pathogenic alleles to LOVD. All eight match measured assay alleles. Six of the full 181 controls lack an exact assay match.

**Warnings and required actions**

For a historical lookup, restore the dated export from the applicable LOVD installation. The APC supplement supplies one identifier per shared row. The JAG1 supplement identifies its LOVD controls by allele and supplies no database accessions. For SKIP3 restore the named export or workbook. For FAIL2 check the indicated input, column or query and retry in a new directory.

[Command and comparison results](../../literature/lovd/README.md)

---

# DeepRiPe RNA-binding effects in human variant studies

250 papers · 572 named tools · 325 validated families (94 native, 231 upstream) · 2,970 of 2,970 uses reviewed · 226 missing labels.

DeepRiPe reads released human RNA-binding scores and preserves the reported alleles, strand, assay, cell line and model. Native projections agreed on all 4,446,120 chromosome 21 variant–model scores, 62,196 published study rows and 510 feature-importance values. The original CPU models reproduced the published probabilities for 174 observed P238 allele changes within 10⁻⁵. Eight model-specific annotation columns cover six RBPs. The 15 published analysis splits reproduce all 34 feature means and all 23 plotted quantitative bars. The 208,981-row quick-start example is randomly generated. Participant-level historical annotations remain unavailable. Both reported allele scores and all 29 published significant P values were recovered from Table S3. The matched control draws remain unavailable. The 16 BGVEX curves match 1,600 of 1,600 sampled points. The 13 curves labeled CMC match 223 of 1,300 CMC points and all 1,300 corresponding BGVEX points within the stated tolerances.

**Warnings and required actions**

Keep signed ALT minus REF and absolute differences distinct. Preserve the study’s reported allele order and verify the genome reference and strand before interpreting a model. The chromosome 21 release stores rounded REF and delta and omits raw ALT. For SKIP3 restore the named runtime, weights or input from its source and generation. For FAIL2 check panel IDs and file schemas, then rerun in a fresh output directory.

[Command and comparison results](../../literature/deepripe/README.md)

---

# ColabFold prediction confidence and human protein structure comparisons

250 papers · 572 named tools · 324 validated families (93 native, 231 upstream) · 2,970 of 2,970 uses reviewed · 227 missing labels.

ColabFold ranks and summarizes saved prediction confidence, measures Cα distances and compares aligned structures. The native score reader matched the ranking logs, residue confidence and aligned errors from 20 published human models and fresh v1.5.5 controls. The original v1.5.5 runtime supports offline prediction and relaxation for the reference human study proteins. Native Cα distances matched independent calculations on all 127,802 requested residue pairs, including missing coordinates, and all 8,782 rigid-fit residuals agreed within 10⁻¹² Å. The source documents protein-catalogue modelling. Validation for this paper is limited to literature evidence. The source identifies ColabFold v1.5.2 for its complex models. Validation for this paper is limited to literature evidence. The three apoB100 predictions seeded subsequent refinement. The primary deposited model reproduces all 446 published crosslink distances at their printed precision. Among 145 high-confidence pairs, published tables place 88 within 20 Å and the two deposited models place 86. Both give 132 within 50 Å. Three rank-one PAE images survive, while raw prediction scores remain unavailable. The paper reports pTM 0.777 and ipTM 0.795 for JAG1–NOTCH2 and nine JAG1 pTM values. Its original ranked models, alignment and numerical confidence files remain unavailable. Independent original v1.5.5 predictions and deposited reference-structure checks are reported separately.

**Warnings and required actions**

Use the recorded rank and saved score precision when interpreting close models. Missing ipTM or chain boundaries can leave the ranking unresolved. Original inference needs a compatible offline alignment, weights and runtime. For SKIP3 restore the indicated input. For FAIL2 check the model, chain identifiers, residue numbering and diagnostics before retrying in a fresh directory.

[Command and comparison results](../../literature/colabfold/README.md)

---

# WashU genomic contact maps, comparative tracks and chromatin states

250 papers · 572 named tools · 323 validated families (92 native, 231 upstream) · 2,970 of 2,970 uses reviewed · 228 missing labels.

WashU regional genome tracks support contact-matrix extraction, paired BED anchors, comparative alignment projection, categorical chromatin states and portable data hubs. The original browser renders qualifying local tracks. Native Java matched all coordinates and scores across 19,667 original contact records. Eleven direct and packaged original browser views matched in track data and all 16,828,000 rendered pixels. WashU and IGV plotted the H1 chr2:20404583–58108703 profile. The authors’ H1 SPIN source contains 40 intervals and agrees with the printed colour in 861 of 960 columns. The 4DN alternative has 25 intervals and agrees in 558. The authors’ compartment track matches the 4DN file byte for byte and agrees in direction in 919 of 959 columns. The authors separately obtained EpiMap inputs from WashU. The public hg38 session distributes 35 tracks. Its four indexed longrange tracks return 306 glial-cell links at the saved viewport, with both anchors visible for 74. The authors cite it in data availability. Their printed figures have separate analysis provenance. Fourteen rough and fine genome-alignment queries matched the original browser intervals. The published macaque labels calibrated the human windows. Those windows also tested the marmoset and mouse projections. Ten regional matrix queries matched the independent reader. The best tested source-to-figure rank correlations were 0.997, 0.890 and 0.954 for panels 5b–d. The authors reported neither resolution nor normalization. The figure uses GRCh38 and the separate bait-selection maps use GRCh37. All 2,874 source intervals and 381 coverage rows matched across 127 Roadmap tracks. Four labelled inset rows agreed with printed colour boundaries within one pixel. The authors credit UCSC for other regulatory and contact views.

**Warnings and required actions**

Match the track assembly and browser position before querying. Genomic output is BED zero-based and half-open. WashU can return raw counts when a selected Hi-C chromosome lacks normalization vectors. An unavailable file-wide normalization produces an empty table. For SKIP3 restore the input, index or original browser runtime. For FAIL2 check assembly, track format and diagnostic files before retrying in a fresh directory.

[Command and comparison results](../../literature/washu/README.md)

---

# SAW spatial expression and original workflow

250 papers · 572 named tools · 322 validated families (91 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 229 missing labels.

Native Java quantifies square-bin gene, molecule and exon counts from GEM or bin1 GEF and summarizes cell expression from GEF or H5AD. The original 7.0.1 Linux tools provide single-lane PE+Q40 mapping and counting, tissue quantification, image registration, segmentation and cell assignment. A 200,000-read-pair mouse kidney control matched all 138,690 mapped alignments, and the full 26,460 × 26,460 registered image and mask matched the original. The C01939A4 section supplied 32,841,794 positive entries at bin50. Count reconstruction and rebinning can be checked at that resolution. The public Dryad record lists the finer GEFs, but its data stream was unavailable during validation. Historical raw reads require EGA access. The GRCh38 study released three human adrenal tissue GEMs containing 311,944,347 bin1 rows and 449,170,140 UMIs. They yield 212,370,650 gene/bin40 entries and 268,597 occupied bins. Native summaries cover 373,961 adjusted cells. Independent checks against the published atlas use 225,177 shared cells. On the 7.0.1 image tile, six of 276 historical interior centres matched exactly and none matched both centre and UMI count. Historical FASTQs require controlled access and the study did not deposit its binary cell masks.

**Warnings and required actions**

Bin local expression coordinates on the original grid. Add the recorded chip offsets when joining positions to chip-space barcode read counts, and use masks, registered images and assemblies from the same section. P117 reports 7.0.0. The official registry supplied 7.0.1 for comparison. For multiple lanes, perform deduplication jointly before counting under the original workflow. SKIP3 identifies missing source files or runtime. For FAIL2, check component diagnostics and the declared input matrix type before retrying in a fresh output directory.

[Command and comparison results](../../literature/saw/README.md)

---

# ggraph network geometry and original figures

250 papers · 572 named tools · 321 validated families (90 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 230 missing labels.

Native Java computes ordered linear and seeded Fruchterman–Reingold layouts, directed Bézier arcs and straight links. It interpolates colour scales and assembles the liver regulatory-network attributes. The original ggraph 2.1.0 renderer produces figures and plot-layer data from ordered graph tables. All five Figure 3b/c and 4d arc panels matched the direct R rasters on the workbook inputs. The 45 printed node centres agreed with the linear positions within 0.0058 PDF point. Source widths include missing and infinite values. The released Figure 4d workbook gives 325 directed links across 197 vertices. The published vector graphic contains 450 links and 313 vertices. Starting from the printed endpoints, all 45,000 path points agreed within 0.01 PDF point. The notebook omits the historical layout seed. Fixed-seed renders differ in repelled text placement, while all 2,250,000 pixels of the node and edge marks agree when text is omitted.

**Warnings and required actions**

Keep the vertex order used for linear arcs. Supply a seed for reproducible force-directed coordinates and use explicit attraction weights only when used by the source. P100 uses regulatory importance for edge width. Use the original R renderer for device-space caps, arrowheads and repelled labels. SKIP3 identifies a missing input or runtime. For FAIL2 inspect graph endpoints, aesthetic columns and the original R diagnostic, then use a fresh output directory.

[Command and comparison results](../../literature/ggraph/WORKFLOW.md)

---

# snpAD ancient human genotype calling

250 papers · 572 named tools · 320 validated families (89 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 231 missing labels.

Native Java calls diploid genotypes from strand-specific observations, fitted substitution matrices and genotype priors, filters VCF records and summarizes heterozygosity. The original 0.3.11 workflow prepares observations from indexed alignments, joins read groups, estimates error profiles and priors, and calls genotypes. On 99,479 Vindija sites the native ordinary and GL VCFs matched the original byte for byte. All 68,859 shared historical genotypes and depths matched, while genotype quality matched on 15 sites. All 59 numerical P025 diploid genotypes printed for 31 loci matched the regional calculation. Three published genotypes were missing. For the separate Vindija comparison, the masked chromosome 22 archive yielded 3,818 heterozygotes among 19,636,250 calls. The paper reports 3,232 among 17,487,229. Reproducing its denominator requires the original site intersection. Across six P045 alignments, 73 of 73 reported numeric entries had the same most-supported allele set and 69 had identical base counts. Choosing site QUAL or genotype GQ retained 167,101 or 167,111 regional calls, with 326 heterozygotes in each. The deposit supplies pseudohaploid genotypes. Historical whole-genome diploid calls remain unavailable.

**Warnings and required actions**

Match error-profile IDs and genotype priors to the same sample and reference. Choose the quality and depth fields used by the study. The original GL branch assigns AA unit prior and can change the genotype. SKIP3 identifies a missing input or runtime. FAIL2 identifies an invalid model, an undefined posterior or an upstream failure.

[Command and comparison results](../../literature/snpad/WORKFLOW.md)

---

# CRUK-CI ampliconseq targeted variant calling

250 papers · 572 named tools · 319 validated families (88 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 232 missing labels.

Native Java groups overlapping amplicons, joins per-library base counts, applies fitted position and library noise thresholds, and assigns replicate confidence. The pinned CRUK-CI release 1.0 provides the original Nextflow workflow and the R beta-noise estimator. The original VarDict route completed 264 tasks on the 377-target human panel. HaplotypeCaller and Mutect2 each completed 60 tasks on eight targets in four capped libraries. In 12 complete human reference libraries, all 1,520 position-noise flags, 5,858 library-noise flags and 3,627 confidence labels matched the original. The released 1,122 variant allele fractions have a mean of 0.07766, matching the printed 0.078. All nine checked sites in five libraries have at least eight alternate fragments, and three pooled fragment fractions fall below the paper’s 1% threshold. The historical primer intervals and workflow version were unavailable. All 844 published calls carry PASS. Of those, 813 exceed the reported site threshold, five are below and 26 have no threshold. Each of six sites checked against deposited reads has support from at least two distinct assays. The complete historical per-library inputs remain unavailable.

**Warnings and required actions**

Use a panel and reference from the same assembly, and place a matching BAI or CSI beside each coordinate-sorted BAM. Preserve the two studies’ distinct minimum allele fractions and their separate downstream filters. Release 1.0 reads caller depth as text when assigning confidence. SKIP3 identifies missing inputs or runtimes. FAIL2 reports invalid data or an original program failure.

[Command and comparison results](../../literature/ampliconseq/WORKFLOW.md)

---

# AmpliconArchitect human tumour reconstruction

250 papers · 572 named tools · 318 validated families (87 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 233 missing labels.

Native Java reads oriented breakpoint graphs and copy-weighted walks, fits copy-number flow, counts repeat hits at junction endpoints, summarizes endpoint recurrence by interval and compares overlap proportions. The original v1.6.r2 adapter reconstructs human tumour amplicons from indexed alignments, seed intervals and a matched reference. The four original modes reproduced all 37 scientific text outputs. On the GBM39 control, the deposited v1.3.r6 and new v1.6.r2 graphs have three shared discordant junctions and three shared ordered walks. The two reconstructions have four and five walks in total. The two published example amplicons reproduce 8 and 23 discordant junctions and one repeat-overlapping junction each. The ecDNA versus pooled other classes gives the reported P = 0.000892. The pediatric archive contains 17,075 SV rows, with 9,116 unambiguously assigned to one named class. The historical primary-sample whitelist and exact endpoint window are unavailable. P042 reported 387 ecDNA-positive tumours among 1,364 genomes. The 10 released example junctions give zero in all ten example intervals and 20 endpoint counts across 16 of 619 genome tiles, matching the authors’ R code. The full cohort alignments are controlled and the historical v1.2 solver requires licensed MOSEK.

**Warnings and required actions**

Use the graph and cycles from one reconstruction, match all reference assemblies, and supply the same repeat definition and endpoint convention when comparing rates. Preserve each source step and repeated segment. EcDNA classification needs independent classifier evidence. SKIP3 reports a missing input or runtime, including the historical solver when unavailable. FAIL2 identifies input, fit or original-runtime failures.

[Command and comparison results](../../literature/ampliconarchitect/WORKFLOW.md)

---

# hdp mutational signature inference

250 papers · 572 named tools · 317 validated families (86 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 234 missing labels.

Native Java computes posterior signature profiles, sample exposures and shortest 95% credible intervals from aligned count draws. It also computes event attribution from released profiles and exposures. An adapter runs the original hdp v0.1.5 Gibbs sampler, with optional signature priors, and extracts components from original single- or multi-chain posterior objects. Sampling from a saved preactivation hdpState activates its held-out DPs independently for each chain while retaining frozen priors and active ancestors. The published 16 named components omit unassigned probability mass in all 157,429 scored SBS rows. Conditional on those components, attribution agrees for all 2,518,864 values within 1e-9. Estimating the omitted component from separate calibration observations also recovers 2,495,424 held-out raw probabilities to within 1.6e-14. The original unassigned profile itself was unavailable. The archived 20 chains with 100 draws each cover 152 branches and 103,301 mutations from 16 patients. Original and packaged extraction recover seven assigned signatures plus component zero. The separately published spectra contain nine assigned signatures plus component zero and list 1,139 clone rows. Only 63 archived branch identifiers match published clone identifiers. The 96 psoralen probabilities in Extended Data Figure 2 also differ from Table 5 and the Mendeley profile, with a maximum absolute difference of 0.00715.

**Warnings and required actions**

Use the same mutation categories and component order across the count tables. Keep component 0 and include every posterior draw, including zero-count draws. The 95% limits are NaN with fewer than two informative draws. For a fresh prior use a source-compatible R runtime. Identical rounded pseudocount totals can cause the original to lose items, which the adapter reports. Supply the original hierarchy and per-chain seeds. SKIP3 identifies a missing input or runtime. Correct invalid inputs or a failed original fit reported as FAIL2 before retrying in a fresh output directory.

[Command and comparison results](../../literature/hdp/WORKFLOW.md)

---

# IntOGen driver discovery and cohort tables

250 papers · 572 named tools · 316 validated families (85 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 235 missing labels.

Native Java retrieves cohort-specific driver evidence from the 2020, 2023 and 2024 releases, counts exact gene memberships, computes weighted Stouffer significance, ranks method ballots with the Schulze election and assigns driver tiers and roles. The v2023 adapter runs original ballot extraction, combination and dNdScv. All 20,091 gene tests matched the original on a public prostate tumor cohort. The stock Nextflow test failed at its first task. A host diagnostic completed six preprocessing tasks before ProcessVariants failed.

**Warnings and required actions**

Supply matching driver and cohort releases. The colorectal disease code is COREAD in 2020 and COADREAD in the newer tables. Ragged annotation suffixes and missing driver roles are preserved. Use the original seven method tables for combination and supply the tested-gene and cancer-gene reference sets. Inspect missing method evidence, CGC eligibility and low optimized objective scores before interpreting a rank. SKIP3 identifies an unavailable reference or runtime. Correct the reported input or scientific error on FAIL2 and retry in a fresh directory.

[Command and comparison results](../../literature/intogen/WORKFLOW.md)

---

# Broad WARP single-sample germline exomes

250 papers · 572 named tools · 315 validated families (84 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 236 missing labels.

Native Java subsets VerifyBamID resources by capture target, calculates WARP's adjusted contamination estimate from a fitted selfSM file, and scatters calling intervals using the Broad exome workflow's Picard balancing mode. The original adapter validates and runs release-specific WDL with WOMtool and Cromwell. On a public NA12878 exome, the aligned-BAM comparison covers 257 chromosome 20 intervals.

**Warnings and required actions**

Supply an assembly-matched interval list and positional BED, UD and mu from one VerifyBamID reference, or a single-sample selfSM. The historical target-conversion command omits entire intervals starting at coordinate 1. The original workflow requires its declared assets and a compatible execution backend. Chromosome 20 alone failed the original default VerifyBamID marker check. Supply sufficient genome-wide marker coverage for contamination inference. SKIP3 identifies missing inputs or software. Correct a reported FAIL2 and retry in a fresh output directory.

[Command and comparison results](../../literature/warp-exome/WORKFLOW.md)

---

# NanoSeq somatic mutation calling, burden and duplex efficiency

250 papers · 572 named tools · 314 validated families (83 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 237 missing labels.

NanoSeq 3.5.5 runs the original whole-library driver or individual stages to tag and sample duplex read bundles, prepare a reference-backed site table and call somatic substitutions and indels against a matched control. Native Java collects caller partitions, computes observed and trinucleotide-corrected mutation burden with Poisson intervals, builds unique-site SBS96 profiles, and calculates duplex sequencing efficiency and duplicate rate from matched merged and deduplicated alignments.

**Warnings and required actions**

Supply a matched normal and duplex alignment, matching reference and indexes, and the source filters for the intended stage. For native burden, use the variant rows, trinucleotide opportunities and masking counts from the same collection. Keep job count and partition order fixed when comparing corrected burdens because NanoSeq 3.5.5 can change its correction after sharding even with identical mutations and opportunities. Zero unmasked variants leave the corrected confidence interval undefined. Read the detailed tables and the VCF for counts because the original summary can mislabel empty or repeated outcomes. SKIP3 lists missing inputs or software. FAIL2 records a data or process error. Resolve the reported cause and retry in a new output directory.

[Command and comparison results](../../literature/nanoseq/WORKFLOW.md)

---

# MAPS contact preparation, regression and peak calling

250 papers · 572 named tools · 313 validated families (82 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 238 missing labels.

Native Java prepares AND and XOR model tables from chromosome-specific PLAC-seq contact files, genomic features and one-dimensional enrichment peaks. It filters fitted contacts, groups nearby bin pairs, classifies peak clusters and writes BEDPE interactions with cluster summits. The original programs support both preparation and peak formatting, and fit positive Poisson or negative binomial regressions separately for each chromosome and anchor class.

**Warnings and required actions**

Supply chromosome-matched long BEDPE and short BED reads, anchor peaks, genomic features and a common bin size. SKIP3 lists a missing file or original runtime; install Python/pandas or R with VGAM, MASS and data.table for the indicated stage. FAIL2 reports an invalid table or a model or clustering failure. If zero contacts clear the fitted thresholds, inspect source counts and assay coverage. Use a new output directory to retry.

[Command and comparison results](../../literature/maps/WORKFLOW.md)

---

# GTEx expression aggregation and QTL phenotype preparation

250 papers · 572 named tools · 312 validated families (81 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 239 missing labels.

Native Java aggregates RSEM gene or isoform abundance by sample and prepares eQTL expression phenotypes using Broad’s TPM and read-count thresholds, TMM or quantile normalization, row-wise inverse-normal scores and the transcription start sites of annotated transcripts. Outputs include tabular RSEM abundance, indexed BED phenotypes and Parquet. Both operations can also run the pinned original Broad scripts.

**Warnings and required actions**

SKIP3 indicates a missing input, Python or a required upstream dependency. Supply matching expression files, a GTF and the sample-to-participant lookup. For original BED output install bgzip and tabix. For FAIL2 check gene and sample identifiers, column types and formats, then retry in a new output directory. Inspect empty or undefined phenotypes before QTL analysis. For genes at the same TSS, compare outputs by gene and coordinates or use prepare-expression-original to reproduce the tested Python ordering.

[Command and comparison results](../../literature/gtex-pipeline/WORKFLOW.md)

---

# Yak parental k-mer counting and phasing accuracy

250 papers · 572 named tools · 311 validated families (80 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 240 missing labels.

Native Java counts canonical k-mers into interoperable Yak databases and evaluates assembly phasing using parent-specific k-mer streaks. Reports include per-contig parental votes and transitions, optional fragment and switch locations, and aggregate switch and Hamming error counts and denominators. The original-command adapters run a supplied Yak executable.

**Warnings and required actions**

SKIP3 indicates a missing input or original executable. Provide both parental databases, the assembly and a supported upstream binary for the original commands. For FAIL2, check the k-mer lengths, database format and counters, then retry in a new output directory. A zero switch or Hamming denominator gives an undefined rate; inspect informative votes before interpreting it.

[Command and comparison results](../../literature/yak/WORKFLOW.md)

---

# Legacy SnapATAC accessibility and gene–peak associations

250 papers · 572 named tools · 310 validated families (79 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 241 missing labels.

Native Java binarizes accessibility matrices, filters cells and bins, computes Jaccard similarities and fits window-based or preselected gene–peak associations. Original SnapATAC 1.0.0 extracts stored matrices and computes diffusion coordinates, landmark projections, nearest neighbors, UMAP and window-based gene–peak fits.

**Warnings and required actions**

SKIP3 identifies absent input or R dependencies. Supply Rscript with SnapATAC 1.0.0 for original commands. For FAIL2, check cell IDs, genomic windows, retained peaks and model estimability before retrying in a new directory. The original model can fail on a singleton interval or undefined slope. The P153 uniform analysis used a distinct two-sided test.

[Command and comparison results](../../literature/snapatac-legacy/WORKFLOW.md)

---

# GISTIC recurrent copy-number results

250 papers · 572 named tools · 309 validated families (78 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 242 missing labels.

Native Java reads GISTIC lesion, gene, arm and score files, compares reported intervals and q-values, plots genomic score tracks, and computes marker frequencies and mean amplitude from segmented samples. The four qualified commands cover published outputs and descriptive marker profiles. GISTIC recurrence significance and peak calling require the original engine.

**Warnings and required actions**

SKIP3 indicates a missing input or runtime. For gistic run, supply a registered local GISTIC executable and its compatible MATLAB runtime. The registered engine has not been scientifically qualified in this environment. For FAIL2, check the file schemas, genome build, coordinate units and original GISTIC logs, then retry in a new directory. Some compact deletion-score intervals span distinct marker-level q-values. Consult the original marker curves for interior positions.

[Command and comparison results](../../literature/gistic/WORKFLOW.md)

---

# plotsr synteny and structural rearrangements

250 papers · 572 named tools · 308 validated families (77 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 243 missing labels.

Native Java reads ordered SyRI or BEDPE comparisons, reports chromosome homology and selected structural blocks, and draws a chromosome-and-ribbon SVG. The render command runs original plotsr 1.0.0 for figures with the upstream marker, track, styling and region options.

**Warnings and required actions**

Supply the structural calls and matched genome sizes or FASTAs in adjacent-genome order. Inspect WARNINGS.md and the input names for SKIP3. Install the pinned Python environment to use render. For FAIL2, check chromosome identifiers, coordinate bounds, assembly order and upstream logs. Retry in a fresh output directory. The original R5 recipe on Windows produced a 2,125 × 2,609 regional PNG. The shipped example is 2,595 × 1,726, so its exact figure settings remain unresolved.

[Command and comparison results](../../literature/plotsr/WORKFLOW.md)

---

# KIN ancient-genome kinship inference and report comparison

250 papers · 572 named tools · 307 validated families (76 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 244 missing labels.

KINgaroo prepares windowed observations from aligned BAMs. KIN fits ten relationship models per pair. Native Java regenerates relationship and IBD reports from the fitted models and compares published pair tables. KIN and KINgaroo count as one family.

**Warnings and required actions**

For SKIP3, supply the named input, index or pinned upstream Python environment and retry in a fresh output directory. For FAIL2, inspect WARNINGS.md and the runtime log. Check for unsupported pairs, tied fits and empty IBD1 windows. On the upstream simulated pedigree, 44 of 49 listed relationships matched the independent labels. All 87 unlisted pairs were called unrelated and lacked an independent label.

[Command and comparison results](../../literature/kin/WORKFLOW.md)

---

# fgbio molecular families and consensus reads

250 papers · 572 named tools · 306 validated families (75 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 245 missing labels.

Native Java groups aligned, UMI-tagged templates by fgbio 1.3.0 adjacency and reports the family-size histogram. The paper profiles run the original tools for FASTQ conversion, UMI grouping, molecular or duplex consensus, and consensus filtering. The duplex profile also transfers alignment tags, clips reads and measures duplex families.

**Warnings and required actions**

SKIP3 identifies missing inputs or a missing fgbio runtime. Supply the pinned JAR and the files named in WARNINGS.md, then rerun in a new directory. For FAIL2, correct the reported input, profile or parameter. Check warnings for empty output after filtering. ZipperBams requires the matching reference dictionary. If duplex QC returns numeric tables without plots, check Rscript, ggplot2 and scales. For P137, supply the three FASTQ read structures and the molecular caller’s minimum read count. The paper specifies the minimum of two for filtering. Both studies’ original sequences require authorization. P137’s release describes UMI-resolved BAMs. Obtain suitable pre-group inputs and family assignments to verify the historical grouping.

[Command and comparison results](../../literature/fgbio/WORKFLOW.md)

---

# OmniPath signaling and regulatory interactions

250 papers · 572 named tools · 305 validated families (74 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 246 missing labels.

OmniPath now prepares expression-supported ligand–receptor pairs and source evidence for Squidpy, and reports transcription-factor–target evidence and graph tables from oncoEnrichR collections. Native Java implements both operations. The packaged original Python client also reconstructs intercellular networks from three captured resource responses.

**Warnings and required actions**

Supply dated interaction and annotation snapshots with their resource licenses. SKIP3 identifies a missing input or runtime. For FAIL2, check required fields, policy and identifiers, then retry in a new directory. Check WARNINGS.md on successful mixed-direction runs. In the CellPhoneDB control the original client returned the same 483 pairs as the undirected-only input. Running directed rows separately recovered 1,644 additional pairs. Split inputs by direction and inspect both outputs before interpreting coverage. The full academic capture contained only directed rows. P010’s historical resource and P169’s exact figure inputs remain unresolved.

[Command and comparison results](../../literature/omnipath/WORKFLOW.md)

---

# MapMyCells reference-based cell annotation

250 papers · 572 named tools · 304 validated families (73 native, 231 upstream) · 2,967 of 2,967 uses reviewed · 247 missing labels.

MapMyCells runs Allen's v1.5.5 hierarchical mapper from an H5AD query, reference statistics and markers. Java summarizes assignments, confidence and runners-up. The packaged and original software agreed on all 40,000 taxonomic assignments in Allen's example, the P018 and P158 RNA queries, and the P158 control ATAC gene-activity query.

**Warnings and required actions**

SKIP3 means a required input or the Allen runtime is unavailable. Install v1.5.5 for permitted use and supply the matching reference statistics and markers. For a no-marker FAIL2, check gene identifiers and retry in a new output directory. P018's hosted version, P158's historical RNA labels and the original ATAC gene-activity matrix remain unresolved. Reconstructed ATAC activity totals differed for every historically matched control barcode.

[Command and comparison results](../../literature/mapmycells/WORKFLOW.md)

---

# GWAS benchmarking of enhancer–gene maps

250 papers · 572 named tools · 303 validated families (73 native, 230 upstream) · 2,967 of 2,967 uses reviewed · 248 missing labels.

Native Java takes the benchmark's variant–prediction intersections, silver-standard gene table and matched strata as inputs. It computes variant enrichment and recall, score-threshold curves, credible-set gene linking, PoPS and distance baselines, and pooled statistics.

**Warnings and required actions**

Prepare intersections in a matching genome build and supply the original trait, biosample and background denominators. The four published curve tables omit components needed for 193 of 2,012 pooled counts. Twelve adjusted probabilities also need the original test multiplicities. The article and deposited table give different estimates for Multiome gene-link recall.

[Command and comparison results](../../literature/gwas-e2g-benchmarking/WORKFLOW.md)

---

# Intervene genomic interval intersections

250 papers · 572 named tools · 302 validated families (72 native, 230 upstream) · 2,967 of 2,967 uses reviewed · 249 missing labels.

Native Java Venn and UpSet commands compare ordered genomic BED sets using a one-base overlap, plot membership counts and save the contributing BED records, including duplicate rows.

**Warnings and required actions**

Use compatible genome assemblies and retain the author input order. The studies omit their Intervene releases. P169's original genome-wide BEDs require approved EGA access and a verified sample/mark mapping.

[Commands and study uses](../../literature/intervene/WORKFLOW.md)

---

# nf-core 1.2.1 ChIP-seq and ATAC-seq

250 papers · 571 named tools · 301 validated families (71 native, 230 upstream) · 2,964 of 2,964 uses reviewed · 249 missing labels.

OmicsMatic runs the original nf-core/chipseq and nf-core/atacseq 1.2.1 workflows through release-specific commands and verifies their returned results. Direct and packaged runs matched for broad single-end ChIP and broad paired-end ATAC on the declared controls. The family credit covers these two releases and layouts.

**Warnings and required actions**

Use the documented matching workflow, Linux runtime, library layout and reference. A P169 peak replay requires controlled EGA reads, the corresponding author BEDs, and a verified assembly and file mapping. The other five nf-core study entries retain their own requirements.

[Command and comparison results](../../literature/nfcore-epigenomics121-oci/WORKFLOW.md)

---

# pycisTopic accessibility models and consensus peaks

250 papers · 571 named tools · 300 validated families (71 native, 229 upstream) · 2,964 of 2,964 uses reviewed · 250 missing labels.

Fit candidate topic counts to a named sparse accessibility matrix with original pycisTopic 2.0a0 using MALLET or Ray/lda, inspect four model-selection statistics and export region and cell weights. Use native Java for Otsu, Yen, Li or top-rank binarization, or run original pycisTopic binarization and consensus peak calling with supplied peaks and genome references.

**Warnings and required actions**

Supply matching peak coordinates, barcodes and model parameters. Install the documented Python runtime for original operations and MALLET for its backend. P008's historical full-cohort weights and P094's historical metacell fit inputs and weights are unavailable.

[Command and comparison results](../../literature/pycistopic/WORKFLOW.md)

---

# CellProfiler image analysis and native intensity measurements

250 papers · 571 named tools · 299 validated families (71 native, 228 upstream) · 2,964 of 2,964 uses reviewed · 251 missing labels.

Run the original CellProfiler headless image-analysis pipeline on supplied images and inspect its exports. Native Java measures all 15 Intensity-category features on labeled 2D objects, including object-edge statistics, mass displacement and the original quartile convention, for one or more channels.

**Warnings and required actions**

Match the project edition, plugins, channel order and intensity scale. P040 reports 4.2.5 and its saved projects record 4.2.4. P018's WFA project requires manual ROI curation. Use the original curated labels for a measurement replay and inspect nonfinite values before interpretation.

[Command and comparison results](../../literature/cellprofiler/WORKFLOW.md)

---

# Native scHiCluster contact imputation

250 papers · 571 named tools · 298 validated families (71 native, 227 upstream) · 2,964 of 2,964 uses reviewed · 252 missing labels.

Native Java reads raw cis counts from fixed-resolution Cooler groups, including single cells in scool files. It applies scHiCluster 1.3.2 Gaussian smoothing, random walk with restart and symmetric normalization, and writes a float32 Cooler with window-level convergence diagnostics.

**Warnings and required actions**

Inspect windows that reached the 30-iteration limit. For study reconstruction, filter cis contacts at greater than 2,500 bp before binning and use the reported distances. The studies did not specify the historical imputation window and step sizes. P053 group loop calling requires separate inputs.

[Command and comparison results](../../literature/schicluster/WORKFLOW.md)

---

# Original FastTree phylogenetic inference

250 papers · 571 named tools · 297 validated families (70 native, 227 upstream) · 2,964 of 2,964 uses reviewed · 253 missing labels.

Serial original FastTree 2.1.10 and 2.1.11 infer trees from supplied aligned nucleotide or protein FASTA. The Java entry checks alignment widths, names, complete tree tips, branch lengths and reported local supports.

**Warnings and required actions**

Choose the paper's edition and model when reported. Preserve source warnings, distinguish unrooted estimation from subsequent rooting and inspect which original taxa and alignments were available for study comparisons.

[Command and comparison results](../../literature/fasttree/WORKFLOW.md)

---

# Native Biostrings sequence and motif operations

250 papers · 571 named tools · 296 validated families (70 native, 226 upstream) · 2,964 of 2,964 uses reviewed · 254 missing labels.

Native exon base counts and MosCoverY GC calculation, matrix reverse complementation and all exact ungapped peptide locations on supplied proteins.

**Warnings and required actions**

Preserve the original inclusive exon endpoints and matrix label order. A zero canonical-base denominator yields NaN. For peptide analyses use the assigned protein isoforms and inspect multiple and unmatched rows. P097 does not report its historical alignment function or scoring settings.

[Command and comparison results](../../literature/biostrings/WORKFLOW.md)

---

# Original Gviz and GenomicInteractions locus plotting

250 papers · 571 named tools · 295 validated families (69 native, 226 upstream) · 2,964 of 2,964 uses reviewed · 255 missing labels.

Render ordered supplied genomic tracks in original Gviz 1.38.4 or 1.46.1, including gene models, annotations, signals, heatmaps, intervals and supported alignment profiles. Construct and render scored cis interaction tracks with GenomicInteractions 1.36.0 using P153's score ordering, strand-aware anchors, FDR-field width transform and original colors.

**Warnings and required actions**

Supply assembly-matched one-based coordinates and a matching original R library. P153's complete historical signals, P175's historical plotting script and P227 Figure 5D's participant FusionInspector files are separate prerequisites. P175 Tables S7 and S8 disagree at the focal chromosome 2 coordinate.

[Command and comparison results](../../literature/gviz/STUDIES.md)

---

# mosdepth coverage for three study editions

250 papers · 568 named tools · 293 validated families (69 native, 224 upstream) · 2,961 of 2,961 uses reviewed · 254 missing labels.

Native Java calculates per-base alignments' coverage, region and fixed-window means or medians, and BED threshold counts for the qualified options in mosdepth 0.3.3, 0.3.5 and 0.3.11. The project writes BGZF and CSI for supported tracks.

**Warnings and required actions**

Supply coordinate-sorted indexed alignments and the matching FASTA for CRAM. Use the original for unsupported operations, including quantization. P036's cohort mask and P216's matched normalization are separate analyses.

[Command and comparison results](../../literature/mosdepth/STUDIES.md)

---

# VarDictJava 1.8.3 calling and P036 site masks

250 papers · 566 named tools · 292 validated families (68 native, 224 upstream) · 2,958 of 2,958 uses reviewed · 253 missing labels.

VarDictJava 1.8.3 single-sample, paired and amplicon calling through its R and Perl postprocessors, including the released P036 stringent caller settings. A separate Java operation computes P036's two site masks.

**Warnings and required actions**

Supply matching indexed BAMs, reference and target intervals. The P036 site-mask procedure also requires the combined pre-QC data. The EGA reads require authorized access, and Supplementary Table 3 contains final calls.

[Command and comparison results](../../literature/vardict/STUDIES.md)

---

# Software reported in P153 Code availability

250 papers · 561 named tools · 291 validated families (68 native, 223 upstream) · 2,947 of 2,947 uses reviewed · 249 missing labels.

Ten additional software families have study-specific source records. Gviz and legacy SnapATAC also appear in other studies.

**Warnings and required actions**

Use the named editions where available. P043 specifies legacy SnapATAC for the global 5-kb view and SnapATAC2 for iterative clustering.

[Study methods and versions](../../literature/p153-code-availability/README.md)

---

# scE2G power-law models for supplied human feature tables

250 papers · 551 named tools · 291 validated families (68 native, 223 upstream) · 2,934 of 2,934 uses reviewed · 239 missing labels.

Native Java and the pinned original scE2G v1.3 apply the released Multiome and scATAC power-law models to precomputed observational feature tables, including quantile calibration and the expression filter.

**Warnings and required actions**

Supply complete cell-type tables for calibration. Raw data processing, model training, MegaMap scoring and the separate GWAS_E2G_benchmarking v1.0 workflow remain outside the qualified operations.

[Command and comparison results](../../literature/sce2g/WORKFLOW.md)

---

# MSstats quantitative proteomics

250 papers · 550 named tools · 290 validated families (67 native, 223 upstream) · 2,933 of 2,933 uses reviewed · 239 missing labels.

Java computes fixed-effects contrasts from eligible protein-run summaries. The original MSstats 4.8.7 runtime processes DDA feature intensities and fits contrasts with MSstatsConvert 1.10.5.

**Warnings and required actions**

Use the original runtime when biological replicates require a mixed model. To reproduce P032, obtain the MaxQuant feature intensities, artMS run keys, settings and signed contrast. The public SAINTexpress tables report interaction confidence against IgG controls.

[Command and comparison results](../../literature/msstats/WORKFLOW.md)

---

# PheWAS diagnosis-code mapping

250 papers · 550 named tools · 289 validated families (66 native, 223 upstream) · 2,933 of 2,933 uses reviewed · 240 missing labels.

Java translates vocabulary-tagged ICD codes to phecodes using PheWAS 0.99.6, with optional hierarchy expansion and duplicate removal.

**Warnings and required actions**

Choose the ICD vocabulary and map release explicitly. In the international ICD10 table, hierarchy expansion removes all output for 105 diagnosis codes. Participant case and control definitions, EHR event aggregation, covariate adjustment and association tests require separate inputs and validation.

[Command and comparison results](../../literature/phewas-r/WORKFLOW.md)

---

# Recurring mutation and QTL workflows

250 papers · 550 named tools · 288 validated families (65 native, 223 upstream) · 2,933 of 2,933 uses reviewed · 241 missing labels.

Nine individually sourced paper–tool observations were added.

**Warnings and required actions**

Check whether the study used an entire pipeline, a modified workflow or one released component.

[Paper methods and versions](../../literature/recurring-pipeline-roles/README.md)

---

# CELLECT cell-type prioritization from GWAS

250 papers · 546 named tools · 288 validated families (65 native, 223 upstream) · 2,924 of 2,924 observations reviewed · 0 pending · 237 missing labels.

Java maps gene identifiers and assigns cell-type specificity and the all-genes control to reference variants. CELLECT 1.3.0 and its pinned LDSC fork compute LD scores and fit stratified LD-score regressions. The WHRadjBMI comparison covers three deposited P192 adipose cohorts.

**Warnings and required actions**

For Table S1 comparisons, use the documented cohort labels and the 108-test correction. The CRYO donor selection and some CRYO and RYSA historical labels remain unresolved. MASLD requires the original genome-wide statistics and phenotype definition. T2D requires the original Pan-UK Biobank phenotype key, release and ancestry column.

[Command and comparison results](../../literature/cellect/WORKFLOW.md)

---

# Software roles across the 250-paper catalog

250 papers · 546 named tools · 287 validated families (64 native, 223 upstream) · 2,924 of 2,924 paper–tool uses reviewed · 0 pending · 238 missing labels.

72 uses were checked against primary methods, including 35 newly identified tools.

**Warnings and required actions**

All presently inventoried paper–tool observations have an individual source review. Paper-wide discovery and missing implementations remain open.

[Paper roles and reported versions](../../literature/omics-study-roles/README.md)

---

# Genetics and comparative genomics software

250 papers · 511 named tools · 287 validated families (64 native, 223 upstream) · 2,852 of 2,882 paper–tool uses reviewed · 30 pending · 203 missing labels.

Eleven software uses now have individually reviewed methods. In P103, SPARK denotes the autism research cohort.

**Warnings and required actions**

Check the paper version and the implementation status before running a workflow. DAVID's numerical equivalence remains open.

[Reviewed paper uses](../../literature/genetics-tool-roles/README.md)

---

# SnapATAC2 chromatin accessibility

250 papers · 512 named tools · 287 validated families (64 native, 223 upstream) · 2,841 of 2,883 observations reviewed · 42 pending · 204 missing labels.

Java computes per-cell QC and sparse tiling for SnapATAC2 1.99.99.3 and 2.4.0. Both original releases run QC. The 2.4.0 workflows also convert paired alignments, score doublets, compute gene activity and run spectral graph clustering.

**Warnings and required actions**

Use the correct edition and reference build. The atlas paper describes a score threshold. Its removal script uses doublet probability. A post-filtered matrix cannot reconstruct discarded barcodes.

[Command and comparison results](../../literature/snapatac2/WORKFLOW.md)

---

# SEAK rare-variant score tests

250 papers · 512 named tools · 286 validated families (63 native, 223 upstream) · 2,841 of 2,883 observations reviewed · 42 pending · 205 missing labels.

Native SEAK 0.4.3 score tests for quantitative and binary phenotypes with fixed-effect covariates cover weighted linear kernels, burdens, Davies and saddle probabilities, and quantitative G2 conditioning. The original runtime also supports quantitative kinship models. Check each test’s method, convergence diagnostics and estimability.

**Warnings and required actions**

Review per-set status and warnings. Use fixed covariates for the P154 conditional design. Native scoring requires unrelated samples. Use the original quantitative two-kernel model when a kinship adjustment is needed.

[Command and comparison results](../../literature/seak/NATIVE.md)

---

# DeepRVAT pretrained rare-variant scores

250 papers · 512 named tools · 285 validated families (62 native, 223 upstream) · 2,841 of 2,883 observations reviewed · 42 pending · 206 missing labels.

Native Java computes all thirty pretrained DeepRVAT 1.0.0 models, their source-grouped or individual scores, and ensemble means from the original padded input tensors. The upstream CPU workflow prepares annotated genotypes or scores them. Both routes were compared on the complete published simulated example.

**Warnings and required actions**

Obtain the licensed model ZIP and supply the original annotation order. Source mode averages extra checkpoints in reported repeats 1 and 2. Use individual mode for one network per channel. Missing inputs produce a visible skip.

[Command and comparison results](../../literature/deeprvat/WORKFLOW.md)

---

# Sample-level cell composition with scCODA

250 papers · 506 named tools · 284 validated families (61 native, 223 upstream) · 2,829 of 2,871 observations reviewed · 42 pending · 201 missing labels.

Fit scCODA 0.1.9 models to sample-by-cell-type counts with the original CPU HMC runtime. Native Java aggregates cell annotations and recalculates posterior inclusion, credible effects, expected counts and fold changes at a chosen expected FDR.

**Warnings and required actions**

Use the pinned runtime for HMC fits. Inspect reference cell type, model design, divergences and posterior uncertainty. The public CIBERSORTx analyses for P046 and P148 were checked. Fresh licensed B-mode runs were skipped.

[Command and comparison results](../../literature/sccoda/WORKFLOW.md)

---

# Donor clustering and cross-well matching with Souporcell

250 papers · 506 named tools · 283 validated families (61 native, 222 upstream) · 2,827 of 2,871 observations reviewed · 44 pending · 202 missing labels.

Count alleles at supplied sites in an aligned, barcode-tagged BAM with original VarTrix. Run original Souporcell 2.5 genotype clustering and troublet singlet/doublet calling from paired allele-count matrices and barcodes. Native Java ranks cross-well cluster candidates from two completed run directories. De novo variant calling, remapping and consensus-genotype inference remain outside these commands.

**Warnings and required actions**

For clustering, supply paired count matrices, cell barcodes and the pinned runtime. For cross-well ranking, use two complete run directories and inspect allele identity, coverage, repeated cluster labels and tied losses before assigning donors.

[Command and comparison results](../../literature/souporcell/WORKFLOW.md)

---

# Cell-type expression specificity and seven related software uses

250 papers · 506 named tools · 282 validated families (61 native, 221 upstream) · 2,827 of 2,871 observations reviewed · 44 pending · 203 missing labels.

CELLEX provides 18 specificity tables from annotated counts or saved release summaries. Seven newly reviewed paper observations cover cell-type annotation, communication, dimensionality reduction, accessibility and composition.

**Warnings and required actions**

Raw counts require the original CELLEX 1.2.2 environment. Use prepare to save the ten summaries for subsequent Java scoring. P192 donor and cell-type selections differ across deposits. CELLECT enrichment and the seven related software operations still need separate qualification.

[Software, study inputs and qualification limits](../../literature/cellex/STUDY-ROLES.md)

---

# Isoform association and six related human omics methods

250 papers · 506 named tools · 281 validated families (60 native, 221 upstream) · 2,820 of 2,871 observations reviewed · 51 pending · 204 missing labels.

The isoTWAS burden and stagewise commands are available. Six additional reviews document cell-type enrichment, differential splicing, duplicate-read QC and Bayesian shrinkage.

**Warnings and required actions**

Check model allele orientation against the GWAS and supply a complete eligible tissue/trait family for FDR. The six additional tools await qualification. Study-specific inputs and access requirements appear in the linked review.

[Study inputs, source versions and replay limits](../../literature/isotwas/STUDY-ROLES.md)

---

# Graph construction, community detection and network visualization

250 papers · 506 named tools · 280 validated families (59 native, 221 upstream) · 2,813 of 2,871 observations reviewed · 58 pending · 205 missing labels.

Native igraph construction and degree, together with the original Louvain stage, qualify one family. Four studies have direct igraph evidence. Four adjacent packages await validation.

**Warnings and required actions**

Use the source vertex order, directedness, edge attributes and cutoffs for the graph being analyzed. Louvain also requires the supplied graph, resolution and random state. See the study-specific replay limits.

[Graph methods, study sources and verification](../../literature/igraph/STUDY-ROLES.md)

---

# Human gene-set memberships from msigdbr 7.5.1

250 papers · 501 named tools · 279 validated families (58 native, 221 upstream) · 2,804 of 2,862 observations reviewed · 58 pending · 201 missing labels.

Four studies retrieved human reference memberships for enrichment or scoring. The authors' scripts document separate uses of gene symbols and Entrez identifiers.

**Warnings and required actions**

Restore the 7.5.1 reference and choose the collection and gene identifier used in your study. The native command returns memberships. Enrichment and signature scoring have separate inputs and settings.

[Study roles, reference and comparisons](../../literature/msigdbr/STUDY-ROLES.md)

---

# Ancient human relatedness and identity-by-descent tools

250 papers · 500 named tools · 278 validated families (57 native, 221 upstream) · 2,800 of 2,858 observations reviewed · 58 pending · 201 missing labels.

The original ancIBD 0.5 pair caller and native segment summary qualify one family. Eight additional relatedness, comparison and simulation tools have reviewed published uses.

**Warnings and required actions**

Supply phased autosomal HDF5 and the corresponding allele frequencies for the HMM. For the summary, supply original segment rows and check the study's threshold definitions. Eight reviewed tools await runtime qualification.

[Study roles, sources and command scope](../../literature/ancibd/STUDY-ROLES.md)

---

# AlphaFold model sources and ColabFold workflows

250 papers · 492 named tools · 277 validated families (57 native, 220 upstream) · 2,789 of 2,849 paper–tool observations reviewed · 60 pending · 194 missing labels.

The review added seven AlphaFold observations, including two reported in figure captions, and identified four direct ColabFold uses.

**Warnings and required actions**

Check whether the paper used an archived structure, an original prediction, or a model of unspecified origin. ColabFold remains pending runtime validation.

[Study roles and primary source evidence](../../literature/alphafold-remaining/README.md)

---

# Reference sequence retrieval for named genomic ranges

250 papers · 491 named tools · 277 validated families (57 native, 220 upstream) · 2,768 of 2,838 paper–tool observations reviewed · 70 pending · 193 missing tool labels.

Retrieve the sequence of named, one-based, closed linear ranges in Java from a supplied indexed FASTA. The command retains range order, names and strand, and validates the index against the reference.

**Warnings and required actions**

Use the assembly and exact chromosome identifiers required by the study. The native command checks linear ranges and explicitly reports invalid or missing coordinates.

[Command and comparison results](../../literature/bsgenome/NATIVE.md)

---

# Native BigWig to WIG conversion

250 papers · 491 named tools · 276 validated families (56 native, 220 upstream) · 2,768 of 2,838 paper–tool observations reviewed · 70 pending · 194 missing tool labels.

The native converter matched both UCSC editions for the complete public baseline MEF signal track.

**Warnings and required actions**

Use the original normalized BigWig for a conversion comparison. Reproducing peak enrichment also requires the original peak intervals, BED conversion and density aggregation.

[Command and comparison results](../../literature/bigwigtowig/P013.md)

---

# Chromatin, peptide and mutation-spectrum methods

250 papers · 491 named tools · 275 validated families (55 native, 220 upstream) · 2,838 observations · 2,768 reviewed · 70 pending · 195 missing labels.

The review adds Biostrings, seqPattern and BSgenome and resolves four existing tool uses in the nucleosome study.

**Warnings and required actions**

Use the genome package, reference build and study-specific operation recorded for each paper. Runtime qualification is separate.

[Study methods and inputs](../../nucleosome-study-tools.md)

---

# Local genetic correlation with LAVA

250 papers · 275 validated families (55 native, 220 upstream) · 2,757 reviewed observations · 74 pending · 192 missing labels.

Estimate local SNP heritability and bivariate genetic correlations using LAVA 0.1.0 from signed GWAS statistics, reference genotypes, loci and sample overlap. The native hotspot command ranks supplied loci by the number of significant trait pairs.

**Warnings and required actions**

Use the study's LD, overlap matrix and phenotype-specific summary statistics. For a partial hotspot table use the study-wide test count and interpret ranks within the supplied rows.

[Command and comparison results](../../lava.md)

---

# Multicausal colocalization with eCAVIAR

250 papers · 274 validated families (55 native, 219 upstream) · 2,757 reviewed observations · 74 pending · 193 missing labels.

Run original eCAVIAR for two traits with variant-aligned signed Z scores and LD matrices. The command preserves the original posterior, credible-set and CLPP files and reports indefinite LD and non-unit probability histograms.

**Warnings and required actions**

Align effect alleles and signed LD. Inspect the original probability masses and LD warnings before interpreting a locus. Use the study's specific LD and trait pairs for a P183 replay.

[Command and comparison results](../../ecaviar.md)

---

# Corrected muscat paper attributions

250 papers · 273 validated families (55 native, 218 upstream) · 2,757 reviewed observations · 74 pending · 194 missing labels.

Two prior muscat observations referred to grape cultivars and a city in Oman. One other paper cited the package as background for its Dreamlet analysis.

**Warnings and required actions**

The 250 primary articles supply no verified application of the muscat package. The toolbox retains its sample-aware single-cell methods.

[Source census and corrections](../../literature/muscat/SOURCE-CENSUS.json)

---

# Spatial mapping with Tangram

250 papers · 273 validated families (55 native, 218 upstream) · 2,757 reviewed observations · 76 pending · 194 missing labels.

Original Tangram 1.0.3 cell or cluster mapping, optional gene projection, and spatial annotation scores from supplied AnnData. Native Java also projects annotations from an existing mapping H5AD.

**Warnings and required actions**

Use section-matched references for the facial atlas. Replaying the mouse study's differential analysis also requires its reference cohorts, folds and downstream TISSUE tests.

[Command and comparison results](../../tangram.md)

---

# Spatial expression imputation and cell-type mapping

250 papers · 489 named labels · 272 validated families (55 native, 217 upstream) · 2,833 paper–tool observations · 2,757 reviewed · 76 pending · 195 missing labels.

Tangram had two distinct roles. The mouse ageing study also used TISSUE and SpaGE.

**Warnings and required actions**

For expression imputation, recover the two predictors and TISSUE testing settings. For the facial atlas, recover each section's reference and cluster mapping.

[Study methods and input requirements](../../spatial-imputation-studies.md)

---

# Credible-set colocalization and binary mixed-model association

250 papers · 272 validated tool families (55 native, 217 upstream) · 2,753 reviewed observations · 78 pending observations · 193 missing labels.

P181's native CLPP statistic is qualified. Binary fastGWA is a searchable alias of the validated GCTA family.

**Warnings and required actions**

P183 requires the original eCAVIAR model. P140 cites a GCTA edition released before fastGWA-GLMM.

[Command and comparison results](../../credible-set-clpp.md)

---

# Protein structure models in four inherited-variant studies

250 papers · 272 validated tool families (55 native, 217 upstream) · 2,753 reviewed observations · 78 pending observations · 194 missing labels.

Four reviews distinguish structure prediction, structural comparison, confidence measures and experimental coordinates.

**Warnings and required actions**

RCSB identifies the 5UK5 comparator as rat Jagged1 bound to Notch1. Replaying variant-specific predictions needs the original model inputs and coordinates.

[Study roles and structural references](../../alphafold-variant-studies.md)

---

# Spatial RNA decomposition with RCTD

250 papers · 272 validated tool families (55 native, 217 upstream) · 2,749 reviewed observations · 82 pending observations · 194 missing labels.

Original spacexr 2.2.1 full-mode spatial cell-type weights and doublet-mode fitting, including classification, rejection and filtering. Accepts original RDS objects or labeled raw counts in TSV and Matrix Market formats.

**Warnings and required actions**

Inspect filtered spots and rejected classifications. The brain atlas used a modified solver. The adrenal reference's published molecular totals differ from the raw single-cell matrices.

[Command and comparison results](../../rctd.md)

---

# GWAS association, fine-mapping and prediction methods

250 papers · 271 validated tool families (55 native, 216 upstream) · 2,831 paper–tool observations · 2,749 reviewed · 82 pending · 195 missing labels.

Twelve reviewed uses cover ten methods. The brain QTL study adds local genetic correlation with LAVA and multiple-causal-variant colocalization with eCAVIAR.

**Warnings and required actions**

For P181, calculate the reported sum of products of shared SuSiE inclusion probabilities. The paper supplies no evidence of an eCAVIAR software run. Check study-specific modes, versions and cohorts before replication.

[Study methods and source evidence](../../gwas-study-roles.md)

---

# Fusion calling in human leukemia and lymphoma

250 papers · 271 validated tool families (55 native, 216 upstream) · 2,737 reviewed observations · 92 pending observations · 195 missing labels.

Original Arriba 1.2.0 with separate chimeric STAR records and 2.3.0 with chimeric BAM input, including both passing and discarded fusion predictions. A separate native 2.3.0-compatible operation exports passing calls to paired-breakend VCF.

**Warnings and required actions**

Match the genome build and the STAR chimeric format to the caller version. Inspect passing and discarded predictions before interpreting a reported fusion.

[Command and comparison results](../../arriba-cli.md)

---

# Quality reports, rare-variant scores and spatial cell mixtures

250 papers · 270 validated tool families (55 native, 215 upstream) · 2,737 reviewed observations · 92 pending observations · 196 missing labels.

Six study-specific reviews identify tool versions, benchmark participants, spatial reference populations and software modifications.

**Warnings and required actions**

The brain atlas changed the RCTD solver. The adrenal atlas used two modes of the standard package. DeepRVAT benchmark groups also differed across methods.

[Study roles and validation scope](../../multiqc-deeprvat-rctd-studies.md)

---

# Copy-number inference from nucleus expression

250 papers · 270 validated tool families (55 native, 215 upstream) · 2,731 reviewed observations · 98 pending observations · 196 missing labels.

Two original package versions reproduced the fitted expression profiles and six-state calls of independent runs on public human tumour data.

**Warnings and required actions**

Choose the study's version and reference groups. Legacy Bayesian filtering needs a compatible R runtime.

[Command and comparison results](../../infercnv.md)

---

# Cytoscape network methods in five human studies

250 papers · 269 validated tool families (55 native, 214 upstream) · 2,731 reviewed observations · 98 pending observations · 197 missing labels.

The studies imported pathway, protein-similarity, transcription-factor and enrichment graphs. One used the STRING app, and another shared three interactive desktop sessions.

**Warnings and required actions**

Select the network input and version documented for each study. Use the original STRING app or session when the reported display depends on those features.

[Study inputs, versions and reported endpoints](../../cytoscape-studies.md)

---

# Heat-map and optical-mapping software in two studies

250 papers · 269 validated tool families (55 native, 214 upstream) · 2,726 reviewed observations · 103 pending observations · 197 missing labels.

The review identifies NGCHM, infercnvNGCHM, Bionano Solve and Bionano Access across six paper uses.

**Warnings and required actions**

These four programs still need runtime validation. The guide identifies the source, historical version and comparison needed for each.

[Study roles and validation needs](../../literature/infercnv/COMPANION-TOOLS.md)

---

# How two human studies used inferCNV

250 papers · 269 validated tool families (55 native, 214 upstream) · 2,720 reviewed observations · 103 pending observations · 193 missing labels.

The melanoma study profiled two RNA assays separately. The cortical study reported six-state dosage calls and a separate continuous expression heatmap.

**Warnings and required actions**

Explicitly select the reference cells and HMM settings. The cortical study does not report the contingency counts needed to repeat its reported test.

[Study inputs, versions and reported endpoints](../../infercnv-studies.md)

---

# GSVA pathway scoring in four expression studies

250 papers · 269 validated tool families (55 native, 214 upstream) · 2,718 reviewed observations · 105 pending observations · 193 missing labels.

Historical GSVA reproduced 12 published T-cell scores to nine decimal places. The liver study used a different GSVA interface.

**Warnings and required actions**

Select the package version, expression scale and kernel used by the study. The liver heatmap omits its row-order file and numeric source table.

[Command and comparison results](../../gsva-studies.md)

---

# Adrenal signature scoring with corto

250 papers · 269 validated tool families (55 native, 214 upstream) · 2,718 reviewed observations · 105 pending observations · 193 missing labels.

P117 used corto for bulk adrenal signature scoring. The review also identified four papers using GSVA and three using UCell.

**Warnings and required actions**

Select the reported scoring method. The original TCGA expression intermediate is absent from the deposited code archive. Both public TCGA input comparisons retain the differences from the paper.

[Command and comparison results](../../corto-ssgsea.md)

---

# COMMOT spatial signaling in human tissue

250 papers · 268 validated tool families (54 native, 214 upstream) · 2,710 reviewed observations · 112 pending observations · 193 missing labels.

Original COMMOT 0.0.3 collective optimal transport on spatial AnnData with filtered human CellChat or explicit ligand–receptor tables, pathway transport, spot-level sent and received scores, and direction vectors.

**Warnings and required actions**

Supply physical coordinates and the distance threshold in the same units. Original liver-section inputs require approved access, and that study did not specify the signaling radius.

[Command and comparison results](../../commot.md)

---

# Arriba, AUCell and Cutadapt paper methods

250 papers · 267 validated tool families (54 native, 213 upstream) · 2,710 reviewed observations · 112 pending observations · 194 missing labels.

The three source reviews cover 31 paper–tool observations. Four Cutadapt observations already had an individual review. The 27 additional reviews identify each paper’s input, reported version and use.

**Warnings and required actions**

Check the operation and software version before applying an existing command. Read demultiplexing, adapter trimming and signature scoring can require different parameters across studies.

[Study roles and current implementation status](../../literature/HANDOVER_CURRENT.md)

---

# Stereopy spatial expression conversion

250 papers · 267 validated tool families (54 native, 213 upstream) · 2,683 reviewed observations · 139 pending observations · 194 missing labels.

Stereopy GEF and GEM conversion to AnnData, native Java binning of count-based tissue GEM under the 1.1.0 default rules, and H5AD-to-Seurat conversion with the upstream R script.

**Warnings and required actions**

Select the matching Stereopy and GEFpy versions and inspect WARNINGS.md on a failed or skipped run. Craniofacial bin-30 replay requires the original tissue GEF. The adrenal GEO deposit supplies molecule counts for tissue binning and separate segmented-cell H5ADs.

[Command and comparison results](../../stereopy.md)

---

# Spatial GWAS Cauchy combination with gsMap

250 papers · 266 validated tool families (54 native, 212 upstream) · 2,683 reviewed observations · 139 pending observations · 195 missing labels.

Native Java aggregation of matched per-spot spatial LDSC P values by annotation and section, with gsMap v1.73.8 outlier selection, Cauchy combination and unfiltered medians.

**Warnings and required actions**

Use spot-level regression results and matching annotation identifiers for each section. The two surveyed studies published combined P values. Their original spot-level inputs and software versions are needed to replay their historical spatial regressions.

[Command and comparison results](../../gsmap.md)

---

# Variant annotation in 25 studies

250 papers · 265 validated tool families (53 native, 212 upstream) · 2,681 reviewed observations · 141 pending observations · 196 missing labels.

Ten studies used ANNOVAR, ten used REVEL and ten used AlphaMissense. These overlapping groups span 24 human studies and one broomcorn millet study.

**Warnings and required actions**

Use the paper’s build, transcript, database release and threshold for each comparison. In P196, the Table S4 GRCh37 heading conflicts with the chromosome accession for Thr359Pro. Resolve the assembly before matching this variant by coordinate.

[Study annotations, cutoffs and source evidence](../../variant-annotation-studies.md)

---

# SIFT and PolyPhen missense annotations in 12 human studies

250 papers · 265 validated tool families (53 native, 212 upstream) · 2,651 reviewed observations · 165 pending observations · 196 missing labels.

The 12 SIFT and ten PolyPhen uses include VEP lookups, transcript-specific predictions and paper-specific damaging-variant filters.

**Warnings and required actions**

Preserve transcript, model and confidence information. Use each paper’s own rules to interpret the annotation. Standalone predictor execution remains unverified.

[Study annotations and interpretation](../../missense-predictors.md)

---

# PredictDB training and brain-model selection

250 papers · 265 validated tool families (53 native, 212 upstream) · 2,630 reviewed observations · 182 pending observations · 196 missing labels.

Original PredictDB v7 nested-CV elastic-net training, TSS-centered windows, covariance and selected SQLite export. Native Java model selection applies ancestry-wide BH or deposited q values to original PredictDB performance tables.

**Warnings and required actions**

Supply the complete correction family when recomputing FDR. Inspect gene-level discrepancies with the published brain tables. Retraining the 484-donor valve cohort requires approved access to its paired genotype, expression and covariate data.

[Command and comparison results](../../predictdb.md)

---

# ChimeraX visualization and PAE domain analysis

250 papers · 264 validated tool families (53 native, 211 upstream) · 2,630 reviewed observations · 182 pending observations · 197 missing labels.

Original ChimeraX 1.6.1 offscreen protein cartoons, map overlays, per-residue density sampling and AlphaFold PAE-domain assignment. Qualified on deposited human LDL structures and a human MTTP prediction.

**Warnings and required actions**

Use a licensed private runtime and check the offscreen graphics dependencies. The authors' apoB prediction-error matrix and original camera settings remain unavailable. Domain validation used a separately identified human MTTP control.

[Command and comparison results](../../chimerax.md)

---

# MAJIQ-CAT comparison of neurological gene splicing

250 papers · 263 validated tool families (53 native, 210 upstream) · 2,625 reviewed observations · 186 pending observations · 198 missing labels.

Native comparison of consistent and inadequately represented splicing events across tissues, with study-specific gene filters, per-tissue denominators and any/all accessible tissue counts.

**Warnings and required actions**

Recover the original public event tables and check symbols without consistent events. The historical AJHG panel was recovered. Percentages from the public event tables differ from the historical portal figure.

[Command and comparison results](../../majiq-cat.md)

---

# Crumblr cell-composition models

250 papers · 262 validated tool families (52 native, 210 upstream) · 2,625 reviewed observations · 186 pending observations · 199 missing labels.

Native historical and modern centered log ratios, precision weights and variance stabilization, with upstream weighted models and covariate-adjusted age trends.

**Warnings and required actions**

Use 0.99.6 for the lifespan paper. Review the paired effect tables before drawing study conclusions. Cohort-level numerical agreement with upstream software exceeds agreement with the published effects. Internal-node, MERFISH and mediation analyses remain open.

[Command and comparison results](../../crumblr.md)

---

# Dreamlet single-cell and multi-study models

250 papers · 261 validated tool families (51 native, 210 upstream) · 2,625 reviewed observations · 186 pending observations · 200 missing labels.

Sample-by-cell-type count aggregation, precision-weighted differential models, Pearson residuals, variance fractions and native fixed-effect meta-analysis of study coefficients.

**Warnings and required actions**

Preserve donor and biopsy identities, examine assay-level model warnings, and keep one contrast per meta-analysis. The public cortical summary contains pooled effects. Reproducing the original three-bank fit requires bank-level inputs.

[Command and comparison results](../../dreamlet.md)

---

# Variance partitioning and repeated-measures tests

250 papers · 260 validated tool families (51 native, 209 upstream) · 2,625 reviewed observations · 186 pending observations · 201 missing labels.

Native single-predictor fractions, variancePartition 1.33.11 mixed and weighted models, and the original 1.24.0 repeated-measures dream count workflow.

**Warnings and required actions**

Check the measurement scale and reference level before fitting. The original cortical raw pseudobulk requires access, and the nutrition archive provides transformed MAGs and raw transcript counts. Read stage warnings before interpretation.

[Command and comparison results](../../variance-partition.md)

---

# PeptideProphet and ProteinProphet identification workflows

250 papers · 259 validated tool families (51 native, 208 upstream) · 2,616 reviewed observations · 188 pending observations · 200 missing labels.

The two control searches yielded 85,833 modeled spectrum matches and 6,502 inferred groups before final filtering.

**Warnings and required actions**

Review shared-peptide protein assignments, ion expectation values and the achieved FDR before interpretation. Original MSFragger searches require a licensed distribution. FragPipe workflow execution remains pending.

[Command and comparison results](../../prophet.md)

---

# MetaboAnalyst protein abundance comparisons

250 papers · 257 validated tool families (51 native, 206 upstream) · 2,616 reviewed observations · 188 pending observations · 202 missing labels.

Native two-group protein t-tests and published-table threshold checks, with an upstream MetaboAnalyst workflow for imputation, normalization and release-specific test behavior.

**Warnings and required actions**

Record the variance assumption, missing-value policy and group labels. The mouse study's two thresholds disagree for SNAA. The prostate study's published p-values differ from Welch tests on its deposited normalized matrix.

[Command and comparison results](../../metaboanalyst.md)

---

# Seqminer2 genotype preprocessing for the Meta-SAIGE benchmark

250 papers · 256 validated tool families (51 native, 205 upstream) · 2,606 reviewed observations · 190 pending observations · 199 missing labels.

Native indexed VCF range extraction for biallelic hard calls, validated against seqminer 9.7.

**Warnings and required actions**

Confirm the VCF assembly and index, inspect duplicate positions and convert the -9 missing code before downstream statistics. The study did not specify its input format or software version.

[Command and comparison results](../../seqminer2.md)

---

# seqMINER mouse transcription-start coordinates and Seqminer2 genotype preprocessing

250 papers · 255 validated tool families (50 native, 205 upstream) · 2,606 reviewed observations · 190 pending observations · 200 missing labels.

P013 used a historical mm9 coordinate list. P106 cited a separate genotype reader for a rare-variant benchmark.

**Warnings and required actions**

Supply exact gene symbols or RefSeq transcript identifiers for the mouse lookup. The Seqminer2 genotype integration is pending.

[Command and comparison results](../../seqminer-tss.md)

---

# MetaSTAAR rare-variant meta-analysis

250 papers · 254 validated tool families (49 native, 205 upstream) · 2,604 reviewed observations · 190 pending observations · 199 missing labels.

MetaSTAAR 0.9.6.3 cohort null models, score statistics, sparse trait-weighted LD and annotation-weighted rare-variant meta-analysis.

**Warnings and required actions**

Check identical allele coding, the case count, genotype QC, and the cohort and pooled MAF cutoffs. Published timing ratios disagree between the TTN source table and the article text.

[Command and comparison results](../../metastaar.md)

---

# PolyFun priors and fine-mapping for human GWAS

250 papers · 253 validated tool families (49 native, 204 upstream) · 2,602 reviewed observations · 192 pending observations · 200 missing labels.

Native lookup of the dated PolyFun priors and original 22-chromosome calibration and SuSiE 0.11.92 fine-mapping.

**Warnings and required actions**

Use aligned Z-scores for fine-mapping. Exact cohort LD and the reported CRC PolyFun edition remain unresolved. Six deposited credible-set assignments fall below the stated individual PIP threshold.

[Command and comparison results](../../polyfun.md)

---

# tradeSeq gene expression along developmental lineages and spatial axes

250 papers · 252 validated tool families (49 native, 203 upstream) · 2,600 reviewed observations · 194 pending observations · 201 missing labels.

Original tradeSeq 1.16.0 and 1.0.1 trajectory and receiver-signal association tests, original smoothers, and native Java filtering using the developmental atlas notebooks.

**Warnings and required actions**

Supply gene-filtered counts and matching lineage weights or receiver scores. Check unavailable statistics and convergence. The released epididymis table yields 338 genes where the saved notebook reports 485.

[Command and comparison results](../../tradeseq.md)

---

# Mouse methylation-array quality, normalization and copy number

250 papers · 251 validated tool families (49 native, 202 upstream) · 2,598 reviewed observations · 196 pending observations · 202 missing labels.

Original SeSAMe 1.12.9 MM285 quality metrics and normalized methylation, explicit three-metric sample QC, and mouse segmentation with user-specified normal controls.

**Warnings and required actions**

Use the matching annotation bundle. Choose a probe-success definition for sample QC and supply matched controls for copy-number analysis. The authors did not publish their complete control groups or modified segmentation code.

[Command and comparison results](../../sesame-array.md)

---

# Strobealign short-read mapping in human mucin and complex-locus studies

250 papers · 250 validated tool families (49 native, 201 upstream) · 2,597 reviewed observations · 198 pending observations · 203 missing labels.

Original Strobealign 0.11.0 and 0.13.0 short-read alignment, with separate Locityper background and target mapping profiles and native SAM flag counts.

**Warnings and required actions**

Use already-recruited reads for the Locityper profiles. Supply the study-matched executable, panel and mean read length. A missing or mismatched mapper skips analysis.

[Command and comparison results](../../strobealign.md)

---

# Guppy basecalling in five studies and native read-quality selection

250 papers · 249 validated tool families (49 native, 200 upstream) · 2,595 reviewed observations · 200 pending observations · 204 missing labels.

Java selects reads by Guppy-reported Q scores from basecalled summaries and FASTQs. Guppy signal-to-sequence basecalling remains pending.

**Warnings and required actions**

Use ge for inclusive and gt for strict thresholds. Supply existing basecalled files. Guppy execution is skipped pending a properly authorized installation, inputs and matching models.

[Command and comparison results](../../nanopore-qscore.md)

---

# CAUSE model comparison in two human GWAS studies

250 papers · 249 validated tool families (49 native, 200 upstream) · 2,590 reviewed observations · 205 pending observations · 204 missing labels.

CAUSE 1.2.0 nuisance estimation and Bayesian sharing/causal model fitting, with native LD clumping, paired ELPD checks and directional replay of reported results.

**Warnings and required actions**

Use matched alleles and a direction-specific clumped SNP set or matched LD panel. Install CAUSE 1.2.0 with loo 2.4.1 for new fits. Correlated pleiotropy can limit interpretation.

[Command and comparison results](../../cause-mr.md)

---

# Illumina sequencing workflows in six studies

250 papers · 248 validated tool families (49 native, 199 upstream) · 2,588 reviewed observations · 207 pending observations · 205 missing labels.

Seven reviewed uses cover NextSeq demultiplexing, yeast RNA alignment, human single-cell preprocessing and pedigree-aware germline calling.

**Warnings and required actions**

Vendor execution is skipped. BCL Convert needs an eligible run and authorized installation. DRAGEN needs a licensed platform and the study-specific module and inputs.

[Study methods and runtime requirements](../../illumina-study-workflows.md)

---

# scds doublet screening in blood cells and brain nuclei

250 papers · 248 validated tool families (49 native, 199 upstream) · 2,581 reviewed observations · 214 pending observations · 205 missing labels.

Per-sample scds doublet detection with native Java CXDS scoring and an original 1.18.0 runtime for boosted scores, hybrid scores and estimated calls.

**Warnings and required actions**

Run each capture independently. Choose an explicit calling mode and supply the pinned R runtime for boosting or estimated thresholds. Exact study cutoffs and cross-caller decisions remain unspecified.

[Command and comparison results](../../scds-studies.md)

---

# GREAT gene assignments and region enrichment in mouse ChIP and human liver

250 papers · 247 validated tool families (49 native, 198 upstream) · 2,580 reviewed observations · 215 pending observations · 206 missing labels.

Native GREAT regulatory domains, peak-to-gene assignments and explicit-background region enrichment, with a separate count-table replay for published results.

**Warnings and required actions**

Use assembly-matched TSS or curated domains and a foreground contained in the exact background BED. The published liver hits imply 254,979 background regions; the full-depth GEO release contains 306,706.

[Command and comparison results](../../great-studies.md)

---

# PRS-CSx ancestry-specific weights and polygenic scores

250 papers · 246 validated tool families (48 native, 198 upstream) · 2,578 reviewed observations · 217 pending observations · 207 missing labels.

Pinned upstream cross-population posterior estimation with ancestry-specific weights, native genotype scoring and standardized linear score combination.

**Warnings and required actions**

Provide one discovery GWAS per ancestry and a matching LD panel. Keep model selection and validation participants disjoint. Use the original reference population for score scaling.

[Command and comparison results](../../prscsx-studies.md)

---

# RSeQC alignment and strandness quality control in human RNA sequencing

250 papers · 245 validated tool families (48 native, 197 upstream) · 2,576 reviewed observations · 219 pending observations · 208 missing labels.

Native RNA alignment counts, library strandness inference and read-distribution QC independently compared with RSeQC 3.0.1 and 4.0.0.

**Warnings and required actions**

Use a gene model matching the alignment reference. Check the usable-read denominator and read layout before applying a strandness threshold. The other cartilage exclusion criteria require their own measurements.

[Command and comparison results](../../rseqc-studies.md)

---

# Native pyBigWig means for fly accessibility and human RNA coverage

250 papers · 244 validated tool families (47 native, 197 upstream) · 2,575 reviewed observations · 220 pending observations · 209 missing labels.

Native indexed BigWig means with raw and zoom access, full-width sliding windows and unstranded LaDDR v1.0.0 depth-scaled coverage.

**Warnings and required actions**

Match the track chromosome names and lengths. Choose default zoom or exact means explicitly for the fly comparison. Check uncovered bins and supply the original median for cohorts above 1,024.

[Command and comparison results](../../pybigwig-studies.md)

---

# GATK germline workflows and attribution across 30 papers

250 papers · 243 validated tool families (46 native, 197 upstream) · 2,575 reviewed observations · 220 pending observations · 210 missing labels.

GATK supports historical HaplotypeCaller, BQSR training and application, GenomicsDB import and joint genotyping with sample and reference verification.

**Warnings and required actions**

Match the GATK edition, JVM, known sites and input annotations to the cohort. Older RAW_MQ data require an explicit compatibility decision. Study-specific VQSR, CNV and legacy operations remain open.

[Command and comparison results](../../gatk-germline-studies.md)

---

# Bowtie 2 alignment workflows across 33 papers

250 papers · 243 validated tool families (46 native, 197 upstream) · 2,551 reviewed observations · 244 pending observations · 210 missing labels.

Bowtie 2 supports exact historical editions, multiple placements, alignment-score functions, fragment geometry, mapped-only SAM and individual unmapped-mate FASTQ export.

**Warnings and required actions**

Choose the assay-specific reference and edition. Resolve conflicting versions, fragment constraints and mate-selection rules before study replication.

[Command and comparison results](../../bowtie2-studies.md)

---

# Historical BCFtools workflows across 27 papers

250 papers · 243 validated tool families (46 native, 197 upstream) · 2,523 reviewed observations · 272 pending observations · 210 missing labels.

BCFtools now supports historical cohort merges, quality filters, normalization, ordered haplotype consensus, ROH and gene-level transcript selection in addition to the original hts-tools operations.

**Warnings and required actions**

Choose the reported version, match the reference build and verify the model, sample order and allele definitions. Inspect no-information ROH samples and consensus skips. Several studies leave the exact command unspecified.

[Command and comparison results](../../bcftools-studies.md)

---

# Differential splicing from aligned reads and deposited P027 results

250 papers · 243 validated tool families (46 native, 197 upstream) · 2,497 reviewed observations · 298 pending observations · 210 missing labels.

Original rMATS-Turbo 4.1.2 BAM counting and independent-group fits for five alternative-splicing event types, with native Java selection for JC and JCEC result sets.

**Warnings and required actions**

Check used reads for each BAM and keep JC and JCEC counts separate. Review NA rows, use the declared biological group order, and preserve the paper's strict raw P and inclusive absolute delta PSI thresholds.

[Command and comparison results](../../rmats-fit.md)

---

# GWAS variant filters and cohort diagnostics

250 papers · 242 validated tool families (46 native, 196 upstream) · 2,495 reviewed uses · 300 pending uses · 211 missing labels.

EasyQC 23.8 allele harmonization with GRCh37 SNP filters, native Wald P, EAF and cohort SE diagnostics, and optional signed positive controls.

**Warnings and required actions**

Supply a matched positive-strand reference and report INFO availability. For P162, supply known associations to enable the positive-control check. Use each study's reported sample size.

[Command and comparison results](../../easyqc.md)

---

# UMI counting and lineage barcode grouping

250 papers · 241 validated tool families (46 native, 195 upstream) · 2,494 reviewed uses · 301 pending uses · 212 missing labels.

Original UMI-tools 1.0.1 BAM deduplication and gene/cell counting, plus pooled barcode grouping by the original networks and native Java connected components.

**Warnings and required actions**

Use the UMI source and pair policies appropriate for the library. Inspect missing tags and both mate counts. The lineage paper reports at most three mismatches and leaves the network rule unspecified.

[Command and comparison results](../../umi-tools.md)

---

# FastQC versions, raw reads and mapped alignments

250 papers · 240 validated tool families (46 native, 194 upstream) · 2,493 reviewed uses · 302 pending uses · 213 missing labels.

Original FastQC per-file reports on FASTQ, SAM and BAM, including mapped-only alignment QC, across five historical releases and 0.13.0. The adapter checks report identities, read counts and module findings.

**Warnings and required actions**

Select the release and input stage reported for the assay. Mapped-only mode excludes unmapped records and applies upstream soft-clip handling. Inspect WARN and FAIL modules before interpreting library quality.

[Command and comparison results](../../fastqc-paper-workflows.md)

---

# Demuxlet and freemuxlet donor assignment

250 papers · 240 validated tool families (46 native, 194 upstream) · 2,471 reviewed uses · 324 pending uses · 213 missing labels.

Original popscle demuxlet matches BAM or pileup evidence to GT, GP or PL donor genotypes. Study profiles cover candidate donors, RNA UMI filtering, read qualities, MAC and call rate. Native Java selects upstream singlets. Original popscle v0.1-beta generates cell/SNP pileups, detects doublets, clusters cells without external donor genotypes and emits cluster genotypes.

**Warnings and required actions**

Inspect non-finite results, the historical BEST.POSTERIOR scale, the supplied donor field and the raw RNA UMI count used for eligibility. Check study-specific input availability before interpreting assignments.

[Command and comparison results](../../popscle.md)

---

# Genotype demultiplexing of pooled single-cell data

250 papers · 238 validated tool families (46 native, 192 upstream) · 2,471 reviewed uses · 324 pending uses · 216 missing labels.

Original Vireo 0.5.8 estimates donor and doublet probabilities from pooled allele counts, with a complete, partial or absent donor reference. Java exports its singlets with the original barcode suffixes.

**Warnings and required actions**

Check genome build, allele overlap, genotype tag and donor labels. Keep doublets and unassigned cells visible in donor_ids.tsv. The souporcell and popscle workflows and the two atlases’ original donor assignments remain open.

[Command and comparison results](../../vireo.md)

---

# IBD segment detection and endpoint refinement

250 papers · 237 validated tool families (46 native, 191 upstream) · 2,461 reviewed uses · 330 pending uses · 215 missing labels.

Original hap-ibd detection from phased genotypes and a genetic map, paper-specific parameter profiles, and native filtering on reported cM. Original ibd-ends quantile and sampled endpoint estimation, cohort-specific mismatch rates, error diagnostics and source-tested effective population size.

**Warnings and required actions**

Supply phased genotypes and a genetic map on the same assembly. Check sample exclusions, chromosomes and the upstream error-rate recommendation. Original study cohort calls and HapNe-IBD demographic inference remain open.

[Command and comparison results](../../ibd-tools.md)

---

# Leiden, Louvain and the Leiden Open Variation Database

250 papers · 235 validated tool families (46 native, 189 upstream) · 2,455 reviewed uses · 332 pending uses · 215 missing labels.

Leiden now supports Constant Potts Model partitions and a warm-started resolution sweep. All 3,500 assignments matched the atlas authors’ function on a public 700-cell blood graph.

**Warnings and required actions**

Check the graph, objective and resolution reported for each study. The chick study gives conflicting Leiden and Louvain attributions. LOVD is a variant database with two distinct curation uses.

[Command and comparison results](../../community-clustering.md)

---

# Classic Visium tissue selections and biopsy barcodes

250 papers · 235 validated tool families (46 native, 189 upstream) · 2,414 reviewed uses · 374 pending uses · 214 missing labels.

Native classic Visium image editor for tissue masks, fiducial refitting and biopsy barcode export. The browser and Java produced identical region files on three public slides.

**Warnings and required actions**

Inspect the slide overlay and scale. Use the original workflow for HD or dual-image CytAssist registration. Reproducing the colorectal study assignments requires its original biopsy boundaries or barcode lists.

[Command and comparison results](../../loupe-tools.md)

---

# FACSDiva saved populations and event replay

250 papers · 234 validated tool families (45 native, 189 upstream) · 2,414 reviewed uses · 374 pending uses · 215 missing labels.

Native Java reads saved FACSDiva tube populations and replays a selected hierarchy of linear scatter gates from FCS. The optional CytoML operation recomputes the complete supported tube gate tree and reports discrepancies with saved counts.

**Warnings and required actions**

Confirm the scatter height/width convention and inspect the saved and recomputed gate counts. Cytometer acquisition and sorting require the original instrument. The 17 paper methods retain their individual attributions.

[Command and comparison results](../../facsdiva.md)

---

# Native BCL-to-FASTQ conversion

250 papers · 233 validated tool families (44 native, 189 upstream) · 2,414 reviewed uses · 374 pending uses · 216 missing labels.

Java converts classic per-tile BCL or four-bin CBCL v1 to untrimmed FASTQ, applies passing filters and demultiplexes one or two literal sample indexes. The twelve paper roles retain their published editions and settings.

**Warnings and required actions**

Confirm the run layout, literal indexes and i5 orientation. Inspect undetermined counts. Adapter trimming, aggregated BCL and historical vendor runs require separate handling. Original bcl2fastq execution remains skipped.

[Command and comparison results](../../bcl-fastq.md)

---

# ArchR single-cell chromatin QC and doublet filtering

250 papers · 232 validated tool families (43 native, 189 upstream) · 2,414 reviewed uses · 374 pending uses · 217 missing labels.

ArchR creates scored human hg38 Arrow files with tile and gene-score matrices. Java filters scored cell metadata with the study-specific QC cutoffs and original per-sample doublet quota.

**Warnings and required actions**

Choose the reproductive paper or notebook thresholds explicitly. Inspect negative or missing doublet scores and use pre-doublet cells in their original order.

[Command and comparison results](../../archr.md)

---

# rtracklayer and GenomicAlignments

250 papers · 231 validated tool families (43 native, 188 upstream) · 2,411 reviewed uses · 376 pending uses · 218 missing labels.

rtracklayer imports BigWig signal and lifts genomic intervals, retaining every result per query. GenomicAlignments counts overlapping intervals for the paper’s native Java pausing-index calculation.

**Warnings and required actions**

Use the specified R editions. Check WARNINGS.md, zero or multiple mappings and repeated rsID joins. Interval counts and signal-weighted coverage answer different questions.

[Command and comparison results](../../rtracklayer.md)

---

# InterProScan protein annotation and GO summaries

250 papers · 229 validated tool families (43 native, 186 upstream) · 2,409 reviewed uses · 377 pending uses · 219 missing labels.

InterProScan 5 annotates crop proteins against member signature databases. Native Java summarizes protein domains, Pfam occurrences and Gene Ontology terms, including the wheat repository's separate score-string selection.

**Warnings and required actions**

Use the matching release and complete signature data. Supply the original protein FASTA to count proteins without matches. Check the run log and named applications before comparing annotation coverage or interpreting missing hits.

[Command and comparison results](../../interproscan.md)

---

# Verkko hybrid assembly and FASTA statistics

250 papers · 228 validated tool families (43 native, 185 upstream) · 2,406 reviewed uses · 380 pending uses · 220 missing labels.

Verkko 1.3.1 and 2.0 hybrid assembly uses HiFi and nanopore reads. The native Java command summarizes scaffolds and gap-split contigs from plain or compressed FASTA.

**Warnings and required actions**

Select the study release and supply distinct HiFi and nanopore libraries. For trio phasing, provide both parental homopolymer-compressed k-mer databases. Inspect assembly coverage, identity and haplotype assignments before biological interpretation.

[Command and comparison results](../../verkko.md)

---

# SyRI assembly comparison and inversion filtering

250 papers · 227 validated tool families (43 native, 184 upstream) · 2,404 reviewed uses · 382 pending uses · 221 missing labels.

SyRI 1.6.3 calls rearrangements and local variation from aligned assemblies. The Java inversion filter converts reference coordinates to BED, calculates union coverage by L1 models and applies recorded review decisions.

**Warnings and required actions**

Supply matching chromosome assemblies or EQX alignments. For inversion filtering, check the reference assembly, repeat-model annotation and manual review decisions before comparing study counts.

[Command and comparison results](../../syri.md)

---

# Jalview alignment conservation and visualization

250 papers · 226 validated tool families (43 native, 183 upstream) · 2,401 reviewed uses · 385 pending uses · 222 missing labels.

Native Java computes Jalview 2.11.3.2 protein conservation and centered window means. The original release renders protein or DNA alignments to SVG for inspection.

**Warnings and required actions**

Use an aligned FASTA. Rendering requires the pinned 2.11.3.2 executable JAR. Supply original alignment inputs and a recorded column mask to reproduce manual curation.

[Command and comparison results](../../jalview.md)

---

# MAJIQ splicing quantification and retained-intron extraction

250 papers · 225 validated tool families (42 native, 183 upstream) · 2,399 reviewed uses · 387 pending uses · 223 missing labels.

Licensed MAJIQ V3 builds splice graphs and quantifies per-sample PSI. Java extracts retained-intron identifiers and PSI following the Geuvadis study script. MAJIQTL and the MAJIQ-CAT portal have separate pending records.

**Warnings and required actions**

Supply a registered private runtime, annotation and sample sheet. Preserve PSI coverage batch membership. PSI stages run with one thread after parallel upstream runs produced incomplete sample columns. Read WARNINGS.md.

[Command and comparison results](../../majiq.md)

---

# Locityper haplotype genotyping and trio concordance

250 papers · 224 validated tool families (42 native, 182 upstream) · 2,395 reviewed uses · 390 pending uses · 222 missing labels.

Original Locityper 0.18.0 indexed-BAM genotyping and panel alignment, original 0.10.9 paired-FASTQ genotyping, and native Java diploid trio concordance using panel edit distances.

**Warnings and required actions**

Use a matching edition, locus panel and sample background. Inspect WARNINGS.md for missing dependencies, discarded reads or incomplete trios. Restore the pinned inputs before repeating the TNNT1 comparison.

[Command and comparison results](../../locityper.md)

---

# ilastik microscopy pixel classification and colocalization

250 papers · 223 validated tool families (42 native, 181 upstream) · 2,392 reviewed uses · 393 pending uses · 223 missing labels.

Run the original ilastik 1.4.0 pixel classifier on supplied images, export class probabilities or labels and refit annotated projects. Java computes directed colocalization on paired registered label masks.

**Warnings and required actions**

Read WARNINGS.md. Supply a matching trained pixel classifier and correctly ordered channels. Retraining requires the original annotated project and training images. Supply masks on the same grid for conditional colocalization.

[Command and comparison results](../../ilastik.md)

---

# Subread featureCounts historical releases and gene-hit tables

250 papers · 222 validated tool families (42 native, 180 upstream) · 2,390 reviewed uses · 395 pending uses · 224 missing labels.

The Subread suite name identifies the featureCounts gene or peak counter in these five papers. The CLI supports historical counting editions and native merging of gene-hit tables.

**Warnings and required actions**

Read WARNINGS.md. Select the reported edition, identify the counting unit and specify strand explicitly. The authors' combined raw table omits 92 ERCC controls present in their individual hit tables.

[Command and comparison results](../../subread-counts.md)

---

# FINEMAP locus searches and QTL consensus

250 papers · 222 validated tool families (42 native, 180 upstream) · 2,385 reviewed uses · 397 pending uses · 225 missing labels.

FINEMAP 1.4 runs the BBJ two-cap and UKB ten-causal-variant searches. FINEMAP 1.3.1 fits supplied QTL statistics and adjusted LD. Java combines same-locus FINEMAP and SuSiE PIPs by variant.

**Warnings and required actions**

Read WARNINGS.md. Install the required private academic edition for fitting. Confirm LD and allele alignment. Select the appropriate BBJ fit. For QTL consensus, supply both PIP tables for the same gene, assay and locus.

[Command and comparison results](../../finemap.md)

---

# bin2cell spatial bin assignment and cell counts

250 papers · 221 validated tool families (42 native, 179 upstream) · 2,385 reviewed uses · 397 pending uses · 226 missing labels.

bin2cell 0.3.2 reconstructs lung cells using H&E and expression masks, volume-ratio expansion and secondary rescue. The 0.3.0 adrenal workflow supplies expanded labels to Java aggregation of the original raw UMIs and mean coordinates per sample.

**Warnings and required actions**

Read WARNINGS.md. The lung profile sums destriped expression. For adrenal data, supply the original sample/barcode/x/y map and raw counts. Check any sample_Cell_NA groups before interpretation. Supplied masks must match the generated image frame.

[Command and comparison results](../../bin2cell.md)

---

# StarDist nuclear segmentation

250 papers · 220 validated tool families (42 native, 178 upstream) · 2,385 reviewed uses · 397 pending uses · 227 missing labels.

Original StarDist 0.9.1 segments prepared H&E and expression images using the study-specific bin2cell releases. It can also fit a 3D model from annotated volumes and apply a supplied model.

**Warnings and required actions**

Read WARNINGS.md. Confirm image resolution and model identity. The adrenal slides use 0.5 microns per pixel and probability 0.01. The lung study uses 0.38 and both thresholds 0.1. Obtain the original custom model for P010 or the in-house classifier for P158 before interpreting study-specific results.

[Command and comparison results](../../stardist.md)

---

# BayesSpace spatial clustering and subspot expression

250 papers · 219 validated tool families (42 native, 177 upstream) · 2,385 reviewed uses · 397 pending uses · 228 missing labels.

BayesSpace 1.5.1 fits joint Harmony-adjusted spatial clusters, six subspots per Visium spot and XGBoost expression predictions. Java computes sample-weighted module means from supplied scores and labels.

**Warnings and required actions**

Read WARNINGS.md. The temporal-cortex article and archived scripts use different iteration counts. Script 29 also attaches marker names in a different order from its flattened expression values. Check the profile and output labels. Skip upstream fits if the private R runtime is unavailable.

[Command and comparison results](../../bayesspace.md)

---

# Space Ranger matrix processing and spatial software

250 papers · 218 validated tool families (42 native, 176 upstream) · 2,385 reviewed uses · 397 pending uses · 229 missing labels.

Java filters classic Visium gene-expression MEX by the recorded tissue calls and feature panel, computes spot QC and image coordinates, and reports per-gene UMI, detection and normalized averages. The licensed FASTQ and image pipeline is skipped.

**Warnings and required actions**

Read WARNINGS.md. P165 reports 3.0.1 while all 32 deposited MEX headers say 2.1.0. P094 names Space Ranger while the linked mapping script invokes Cell Ranger. Original Space Ranger count needs a licensed private Linux installation.

[Command and comparison results](../../visium-matrix.md)

---

# SoftImpute phenotype matrix completion

250 papers · 217 validated tool families (41 native, 176 upstream) · 2,359 reviewed uses · 407 pending uses · 224 missing labels.

The original depression-study ALS wrapper, fivefold and tenfold observed-cell tuning, fixed-penalty R fits, and native Java soft-thresholded SVD are available.

**Warnings and required actions**

Read WARNINGS.md. The study wrapper exports standardized phenotypes. Check the scale, upstream rank warnings and held-out cell counts before association testing. Skip R fits if the dependency cannot be installed.

[Command and comparison results](../../softimpute.md)

---

# AutoComplete and SoftImpute phenotype imputation

250 papers · 216 validated tool families (41 native, 175 upstream) · 2,359 reviewed uses · 407 pending uses · 225 missing labels.

AutoComplete 1.0.0 fits a copy-masked autoencoder on numeric phenotypes. Each bootstrap draw retains its own imputed table and portable model. Java applies the trained model offline.

**Warnings and required actions**

Read WARNINGS.md before interpreting binary scores. Install the pinned private CPU runtime to fit models. If unavailable, skip training. SoftImpute remains pending.

[Command and comparison results](../../autocomplete.md)

---

# HaploReg variant annotation and linkage disequilibrium

250 papers · 215 validated tool families (41 native, 174 upstream) · 2,353 reviewed uses · 410 pending uses · 225 missing labels.

HaploReg v4.2 supplies variant annotations, chromatin states, gene distances and population-specific LD through the Broad service or a verified saved response. Unreported LD pairs retain missing values.

**Warnings and required actions**

Inspect queries.tsv, pairs.tsv and WARNINGS.md. An absent LD pair cannot establish zero correlation. For restricted access use a matching HaploReg snapshot or skip the lookup. bcl2fastq conversion remains skipped.

[Command and comparison results](../../haploreg.md)

---

# Picard variant liftover and alignment workflows

250 papers · 214 validated tool families (41 native, 173 upstream) · 2,351 reviewed uses · 410 pending uses · 226 missing labels.

Picard 3.5.0 sorts alignments, marks or removes duplicates, validates SAM/BAM, and collects alignment summary metrics. Picard 3.1.1 converts VCFs with a source-to-target chain and target FASTA. Optional filters select variants with an unchanged chromosome name or an existing rsID.

**Warnings and required actions**

Inspect rejected.vcf, study-excluded.vcf when requested, and WARNINGS.md before using converted variants. Confirm the chain direction and allele annotations. Obtain the pinned 3.1.1 JAR where installation is permitted, or skip liftover.

[Command and comparison results](../../picard-liftover.md)

---

# Harmony cell integration and high-content imaging

250 papers · 214 validated tool families (41 native, 173 upstream) · 2,319 reviewed uses · 441 pending uses · 226 missing labels.

Python harmonypy 2.1.0 corrects supplied cell embeddings on Linux using one or multiple categorical covariates, optional theta, clusters and iteration settings. The existing R Harmony 2.0.5 command remains available.

**Warnings and required actions**

Match the article’s package, embedding and batch variables. Check WARNINGS.md before using any output. Revvity Harmony microscopy and the optional Harmony-PyTorch classifier require separate software. The Linux Python comparison covers harmonypy 2.1.0.

[Command and comparison results](../../harmony-embeddings.md)

---

# BWA alignment across 42 papers and the separate BWA-meth workflow

250 papers · 214 validated tool families (41 native, 173 upstream) · 2,284 reviewed uses · 474 pending uses · 224 missing labels.

BWA 0.7.17-r1188 and 0.7.19-r1273 support indexed MEM and backtrack alignment. Paired MEM supports a supplied forward–reverse insert distribution, including the liver caQTL study’s -M -I 250,150.

**Warnings and required actions**

Check WARNINGS.md and select the paper’s edition, reference, algorithm and library pairing. Use the separate BWA-meth 0.2.2 index and alignment workflow for converted methylation data. Confirm the unusual release identifiers in P203 and P248 before rerunning them.

[Command and comparisons](../../bwa-pairing.md)

---

# LDstore regional matrices and study reference cohorts

250 papers · 214 validated tool families (41 native, 173 upstream) · 2,244 reviewed uses · 509 pending uses · 223 missing labels.

Native Java extracts ordered, signed regional correlation matrices and allele metadata from existing LDstore 2.0 BCOR v1.1 files. Generating BCOR from imputed dosages remains pending.

**Warnings and required actions**

Check WARNINGS.md for missing correlations. Match the GWAS cohort, variant order and alleles before fine-mapping. If only BGEN is available, supply a matched BCOR or skip the dependent analysis.

[Command and controls](../../ldstore.md)

---

# BEDTools genome coverage and paper methods

250 papers · 213 validated tool families (40 native, 173 upstream) · 2,241 reviewed uses · 512 pending uses · 224 missing labels.

Native Java genomecov produces bedGraph, per-base depth and histograms. Seven papers name genomecov or genomeCoverageBed and an eighth describes per-base depth without naming the subcommand.

**Warnings and required actions**

Confirm the assembly, coordinate convention and scale denominator. Apply the study's alignment filters before calculating depth. Check WARNINGS.md for empty coverage or invalid inputs.

[Command and controls](../../bedtools-genomecov.md)

---

# SAMtools coordinate merge and paper review

250 papers · 213 validated tool families (40 native, 173 upstream) · 2,199 reviewed uses · 553 pending uses · 224 missing labels.

SAMtools 1.24 coordinate merge combines sorted SAM/BAM files and retains read-group and program provenance. Eight papers pooled alignments. One additional paper declares the software edition without identifying a command.

**Warnings and required actions**

List the input files for the intended donor, replicate or cell type. Check reference lengths and coordinate order. Inspect WARNINGS.md for tags dropped by SAMtools because their header entries are missing.

[Command and controls](../../samtools-merge.md)

---

# Prism column normality

250 papers · 213 validated tool families (40 native, 173 upstream) · 2,153 reviewed uses · 598 pending uses · 224 missing labels.

Native Java runs four Prism-style column or residual normality tests. The 47 reviewed papers also report group comparisons, models and plots. Each paper lists its own method and scope.

**Warnings and required actions**

Select the correct independent observations, paired differences or fitted residuals. A greater-than sign in the Lilliefors P column is a bound. Inspect WARNINGS.md and UNAVAILABLE rows for short, constant or numerically unusable groups.

[Command, comparison and paper roles](../../column-normality.md)

---

# scArches label transfer

250 papers · 212 validated tool families (39 native, 173 upstream) · 2,109 reviewed uses · 642 pending uses · 225 missing labels.

Native Java computes scArches weighted labels and Euclidean uncertainty on shared latent coordinates. The paper census distinguishes ArchMap uncertainty from scANVI model predictions and popV online mapping.

**Warnings and required actions**

Supply reference and query coordinates from the same fitted latent space. Check WARNINGS.md for boundary ties and undefined votes. Use the appropriate atlas classifier for model-based predictions.

[Command and paper roles](../../scarches-transfer.md)

---

# DEPICT enrichment

250 papers · 211 validated tool families (38 native, 173 upstream) · 2,106 reviewed uses · 645 pending uses · 226 missing labels.

DEPICT v1 rel194 provides original gene-set and tissue/cell enrichment on prepared GWAS loci. Two papers ran enrichment and one reused annotations. The 49-locus public control covers all 10,968 sets and 209 terms.

**Warnings and required actions**

Exit 3 means skip the dependent analysis and supply the permitted runtime and matched inputs. For exit 2, inspect FAILURE.json and both worker logs, correct the cause, and retry in a new directory. Use completed, verified results. Unseeded background sampling changed the number of gene sets below 1% FDR from 66 to zero between the two public control runs. Preserve the run used for reporting and assess the stability of threshold-based conclusions.

[Commands, paper roles and reference restore](../../depict-tools.md)

---

# GCTB polygenic scoring

250 papers · 210 scoped tool families (38 native, 172 upstream) · 2,103 reviewed uses · 648 pending uses · 227 missing labels.

GCTB 2.05beta sparse and eigen SBayesR estimate SNP weights. GCTB 2.5.5 performs annotated SBayesRC. P140 supplies its sparse model settings in archived code. P141 and P240 leave the author edition unspecified. One original-tool family covers three reviewed uses. The native LD reader and posterior checks are components of these workflows.

**Warnings and required actions**

Exit 3: skip the dependent fit until the permitted Linux runtime and matched inputs are available. Exit 2: inspect FAILURE.json and original worker logs, correct the failure and retry in a new directory. Require successful saved verification. For P140 the public chromosome 22 control has five deficient mixture-count iterations. For P141 the tutorial has an undefined annotation SD. Use the explicit weights-only mode for scoring and exclude the affected parameter estimates from inference.

[Sparse SBayesR](../../gctb-sparse-tools.md) · [R-eigen](../../gctb-tools.md) · [Annotated SBayesRC](../../gctb-rc-tools.md)

---

# Current original Azimuth RNA mapping and marker panels

250 frozen papers;456 labels;495 providers;2751 observations;2100 reviewed uses and651 pending. There are209 scoped families (38 native,171 upstream) and228 missing labels. One Azimuth upstream family is added; all2100 existing reviews remain byte-identical, including its three previously reviewed roles. No new native/helper, primary-review, label or observation credit. Whole-goal completion remains open.

Original Azimuth0.5.1 RNA reference mapping and complete current portal marker-panel membership are available through standalone Java workflows. Six original whole-query jobs and three fresh replay pairs qualify full31021-cell PBMC counts,272867-cell liver counts and31021-cell trusted Seurat-object controls; all669818 query-cell instances remain. Complete native audits check29251468 score entries,1463720 label/maxima and1696295886 other numeric entries; they do not independently fit anchors, SCT, homology or UMAP or invent the missing anchor-to-reference binding. The explicit original Seurat constructor records21 liver feature-name changes per run while every numeric slot and cell remains unchanged. Original namespaces remain unmodified. The native marker workflow preserves all1246 ranked rows/125 classes across five portal levels, including9/9/8-marker source lists and literal spellings. No paper establishes an Azimuth edition or exact reference/panel release. One upstream family adds no native/helper or primary-review credit. Author QC, manual review, label merging, downstream tests and biological reproduction remain open.

**Warnings and required actions:** Use org.jlinalg.cli.AzimuthToolsCli and org.jlinalg.cli.AzimuthMarkersCli; read docs/azimuth-tools.md. Original RNA execution needs the separately prepared exact permitted native Linux R4.6.2/Azimuth0.5.1/Seurat6.0.1/SeuratObject5.4.0 provider. Missing/forbidden or unsupported provider/profile/network capability: SKIP3/exit3; skip dependent analysis and finish separate allowed preparation. Windows supports complete saved native verification and native marker membership. Original RunAzimuth reads its fixed public homologs.rds URL: require explicit allow_reference_network:true and matching locked pre/post reads; these do not authenticate intervening wire bytes. Analysis never installs software. Invalid data, source/integrity, whole-cohort capacity, process or numerical failure: FAIL2/exit2; no completed prefix. Read outer WARNINGS.md/FAILURE.json, worker.stderr, session/original.stderr and all original warnings. Resolve the cause using NEW paths and complete populations. The explicit counts-dgC-original-constructor profile retains original underscore/pipe-to-dash behavior with all supplied/constructed IDs and unchanged count slots recorded. Trusted Seurat RDS bypasses construction. No custom gene repair, rounding, cell/feature/dimension reduction or silent provider fallback. Keep mapping-model classes distinct from portal marker classes, preserve original score-feature-name and model/neighbour warnings, and count unique genes explicitly for panel-wide overlap. No enrichment/background choice is supplied. Require outer COMPLETED.json and identical-producing-JAR --verify. Fresh --replay-original compares all exported numeric values/axes/labels; opaque RDS timestamps/pointers are retained separately. Saved hashes are integrity checks, not execution authentication. Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.

See [current Azimuth catalog scope](../../azimuth-catalog.md). Earlier notices are retained history.

---

# Current minfi1.40 whole-cohort preprocessing and paper roles

250 frozen papers;456 labels;495 providers;2751 observations;2100 reviewed uses and651 pending. There are208 scoped families (38 native,170 upstream) and229 missing labels. One minfi upstream family and three primary source-role reviews are appended; all2097 earlier reviews and every unrelated provider/use remain unchanged. No helper/native, label or observation credit. Whole-goal completion remains open.

Original minfi1.40 methylation-array preprocessing is available through a standalone Java workflow. All six explicit original default profiles run on whole paired-IDAT cohorts: raw, Noob, Illumina-control, quantile, functional and Noob-then-quantile. The complete six-array450K and three-arrayEPIC original controls require24 original production/replay jobs and every exported assay cell; no successful prefix is admitted. The unchanged preprocessCore1.56 source uses its maintainer-supported serial build after the original threaded provider failed; this is an explicit new-analysis choice, not inferred historical build flags. Native Java audits complete axes, population and missing/nonfinite markers and all available source accessors; it does not independently refit normalization or decode IDAT probe mapping. P086 reports1.40.0/Noob; P173 and P185 editions/options remain unreported. One upstream family and three source-role reviews add no helper/native family credit. Author-specific QC recipes, whole-package functionality and biological reproduction remain open.

**Warnings and required actions:** Use org.jlinalg.cli.MinfiToolsCli and docs/minfi-preprocessing.md. Analysis never downloads or installs. Separately prepare an exact allowed Linux Docker/Python3.12 original1.40 provider using a NEW private runtime path and the explicit supported serial dependency build. Missing, forbidden or unsupported prerequisites/profile: SKIP3/exit3; skip dependent analysis and supply the named exact prerequisite or retain the skip. Invalid data, integrity, whole-cohort capacity, process or numerical failure: FAIL2/exit2; no completed prefix. Read outer WARNINGS.md/FAILURE.json, session/ORIGINAL-WARNINGS.txt and original-preprocessing.stderr; correct the cause using NEW paths. The original Noob-to-quantile chain warns preprocessQuantile has only been tested with preprocessRaw; its execution pass does not validate statistical suitability or infer the author chain. Review method choice. Review original embedded-NUL IDAT and inferred-sex warnings and per-assay NA/NaN/Inf counts before downstream inference. No source warning/value is repaired. Portable --verify requires the identical producing JAR; --replay-original executes the complete captured cohort again. Saved hashes are integrity checks, not execution authentication. No silent edition/provider fallback, source patch, sample/probe or PC reduction, sex override or historical author-recipe inference. Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.

See [current minfi1.40 catalog scope](../../minfi-catalog.md). Earlier notices are retained history.

---

# Current BOLT-LMM quantitative workflow and paper roles

250 frozen papers;456 labels;495 providers;2751 observations;2097 reviewed uses and654 pending. There are207 scoped families (38 native,169 upstream) and230 missing labels. One BOLT-LMM upstream family replaces method-overlap status and three primary reviews are appended; all2094 earlier reviews and every unrelated provider/use remain unchanged. No new native/helper, label or observation credit. Whole-goal completion remains open.

Original BOLT-LMM quantitative association is available through a standalone Java workflow with exact Linux2.1 private prebuilt and2.3.4 GNU/OpenBLAS source providers. Nine complete original jobs passed:37385 output rows,26 complete original table comparisons, fresh original replay,43 packaged commands (15 positive,6 SKIP3,22 FAIL2), and native Windows verification of all9 jobs with the identical producing JAR and no original runtime. Explicit infinitesimal, default-CV and forced-mixture modes, PLINK/dosage/IMPUTE2 and the declared2.3.4 BGEN2 profile are covered. Native Java audits complete inputs, sample masks, variant coverage, printed numeric closure and solver traces; it does not independently refit the mixed model. P116 reports2.1 in supporting software lists; P136 reports2.3.4 in the supporting association paragraph; P132 edition and exact flags remain unreported. All three raw primary near-name editions remain null. The100-covariate synthetic control does not reconstruct P132 LOCO expression PCs. Original2.3.4 MKL prebuilt crashed on Ubuntu22.04; the GNU provider is an explicit independent choice, with no silent fallback. One upstream family replaces generic method overlap; native audit helpers earn no extra family credit. Author recipes, BOLT-REML, logistic analyses, whole-package and biological replication remain open.

**Warnings and required actions:** Use org.jlinalg.cli.BoltLmmToolsCli with an assembled producing JAR and docs/bolt-lmm-workflows.md. Analysis never installs or downloads. Separately prepare and bind an exact permitted Linux runtime; use explicit gnu-openblas-source for2.3.4. Windows supports native saved verification, not original execution. Missing, forbidden or unsupported prerequisites/edition/profile: SKIP3/exit3; skip dependent analysis and supply the exact qualified prerequisite. Invalid data, integrity, complete-population capacity, process or numerical failure: FAIL2/exit2; no completed prefix. Original nonconvergence can return0 and still fails Java auditing. Read WARNINGS.md, FAILURE.json, PROCESS.json, all source traces and native diagnostic tables, correct the cause and retry NEW paths. Choose the diagnostic policy explicitly. --verify checks complete captured inputs and native tables without authenticating original execution; --replay-original executes all original jobs again. Retain the identical producing JAR with actual studies. No silent PLINK fallback, source patch, phenotype transformation, identifier repair or historical-version inference. Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.

See [current BOLT-LMM catalog scope](../../bolt-lmm-catalog.md). Earlier notices are retained history.

---

# Current GWAMA cohort workflow and paper roles

250 frozen papers;456 labels;495 providers;2751 observations;2094 reviewed uses and657 pending. There are206 scoped families (38 native,168 upstream) and230 missing labels. One GWAMA adapter family replaces method-overlap status and three primary reviews are appended; all2091 earlier reviews and every unrelated provider/use remain unchanged. No new native/helper, label or observation credit. Whole-goal completion remains open.

Original unmodified GWAMA2.2.2 complete-cohort meta-analysis is available through a standalone Java workflow, with independent complete native input, contribution and numeric audits. It supports explicit quantitative/binary, fixed/random, allele, alias, filter, GC, sex and map options. Windows and Linux each passed22 complete original controls (8836 input rows,12685 numeric cells), fresh full original byte comparisons and28 refusal checks; all22 Windows bundles passed native verification on Linux. The selected2.2.2 runtime matches P074 edition but does not infer its commands or external LDSC/MAF/sensitivity steps. P105 edition/estimator settings remain unreported. P128 explicitly reports2.1: authentic historical2.1 is unresolved and dependent historical analysis is SKIP3, never supplied by the stale2.1 analysis-log label in2.2.2. The existing native mathematical component earns no extra family credit. Author recipes, biological replication and whole-paper validity remain open.

**Warnings and required actions:** Use org.jlinalg.cli.GwamaToolsCli and docs/gwama-workflows.md with the assembled producing JAR. Prepare a permitted exact original runtime separately, bind it and declare every cohort, option and capacity. Analysis never installs or downloads. Missing, forbidden or unsupported prerequisites/edition/profile: SKIP3/exit3; skip dependent analysis and supply the exact qualified prerequisite. P128 historical2.1 remains SKIP3. Invalid data, integrity, complete-population capacity, process or numerical failure: FAIL2/exit2; no completed prefix. Read WARNINGS.md, FAILURE.json, PROCESS.json, all raw traces and both diagnostic/contribution ledgers, correct the cause and retry NEW paths. Choose the source-error policy explicitly. --verify checks captured whole inputs and native tables without reexecuting/authenticating C++; --replay-original executes the complete source cohort and compares11 complete files literally. Retain the identical producing JAR with actual studies. No identifier repair, automatic cohort selection, source patch, zero fill or historical-version substitution. Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.

See [current GWAMA catalog scope](../../gwama-catalog.md). Earlier notices are retained history.

---

# Current original Cluster-Buster workflow and paper roles

250 frozen papers; 456 labels; 495 providers; 2751 observations; 2091 reviewed uses and 660 pending. There are 205 scoped families (38 native,167 upstream) and 230 missing labels. One original Cluster-Buster family and two primary reviews are added; all 2089 earlier reviews and every unrelated use/provider remain unchanged. Whole-package, author-recipe, whole-paper and whole-goal completion remain open. Earlier notices below are retained history.

Original unmodified Cluster-Buster grouped-PWM HMM scanning is available through a standalone Java workflow. Every group is scanned together over all declared sequences; literal first-word names, positional ordinals, omitted no-hit rows and original three-significant-digit printed scores are retained. The native helpers census complete inputs, retain raw original output and verify derived tables; they do not reimplement the HMM or authenticate captured original outputs. Windows and Linux each passed 13 complete original comparisons, all fresh original replays and 19 refusal controls, including a complete 64-group/512-matrix/128-sequence case; both opposite-platform native replays passed. Selected upstream commit 06fee8b is explicit and is not an inferred paper edition. Native helpers earn no extra family credit. SCENIC+ grouping/DMR preparation, cisTarget enrichment, TF-MoDISco discovery/trimming, BEDTools overlap merging, random backgrounds and complete author recipes remain separate.

**Warnings and required actions:** Use org.jlinalg.cli.ClusterBusterToolsCli and docs/cluster-buster.md. Prepare the original private runtime separately under the documented upstream installation terms, then bind the exact executable/build record. Analysis never downloads or installs. Missing, forbidden or unsupported prerequisites/profile/input encoding: SKIP3/exit3; skip dependent assessment and supply the exact supported prerequisite or permitted prepared inputs. Invalid data, integrity, complete-population capacity, execution, interruption or numerical failure: FAIL2/exit2; no completed prefix. Read WARNINGS.md, FAILURE.json, PROCESS.json and original stderr; diagnose and retry NEW paths. Require successful --verify; it checks census/tables against captured output without running the HMM. Use --replay-original for fresh whole-group source execution and byte comparison. Preserve the producing JAR with actual studies. Supply every group, matrix and sequence; never silently rename IDs, zero-fill omitted hits, drop incomplete matrices or substitute invented precision. Keep local WSL disabled, Cell Ranger/ARC excluded and MaxQuant skipped/pending.

See [current Cluster-Buster catalog scope](../../clusterbuster-catalog.md). Earlier notices are retained history.

---

# Current original genomic and native tree SHAP operations

250 frozen papers; 456 labels; 495 providers; 2751 observations; 2089 reviewed uses and 662 pending. There are 204 scoped families (38 native,166 upstream) and 231 missing labels. The existing SHAP family now includes native tree-path attribution and an original genomic workflow for P067/P138. No family, observation or review count increases. Every one of the 2089 reviews, raw source anchors and unrelated providers/uses remains unchanged. Whole-package, author-recipe, whole-paper and whole-goal completion remain open. Earlier notices below are retained history; current genomic availability is stated here and in the selected paper workflows.

Original AvantiShri genomic Deep SHAP fork with 100 repeated dinucleotide shuffles per sequence is available for explicit supported TensorFlow 1.14/Keras 2.2.4 models. Java creates exact references, projects hypothetical scores and averages every supplied model. Complete sets of ten model results for P067 and six results per tissue for P138 are enforced. Windows and Linux each passed four complete synthetic neural comparisons (578544 original and 241872 native values), all four fresh original replays, 14 refusal controls and opposite-platform native saved verification. This adds a second qualified operation to the existing SHAP family, with no new family credit. P003 Akita targets/references, P065 backgrounds of 250 genomic regions, P148 background/shapmat, R kernelshap and shap-hypetune remain pending. No whole author recipe is reproduced.

**Warnings and required actions:** For genomic attribution use org.jlinalg.cli.DeepShapToolsCli and docs/genomic-deep-shap.md. Separately install permitted exact prerequisites and bind the complete private runtime; analysis never downloads or installs. Read WARNINGS.md, FAILURE.json, source/SOURCE-FAILURE.json, PROCESS.json and stderr. Missing, forbidden or unsupported prerequisites/models/operators: SKIP3/exit3; skip dependent assessment and provide the exact supported profile. Invalid data, integrity, complete-population capacity, process, interruption or numerical failure: FAIL2/exit2; no completed prefix; diagnose and retry NEW paths. Require successful --verify. Native verification checks references/projection/means from captured original neural outputs; --replay-original reexecutes TensorFlow and compares every numeric-file byte. Preserve the producing JAR with actual studies. Supply all rows, bases, models and output classes. Do not substitute the native tree game, a different background, a partial model average or repaired scores. Keep local WSL disabled; Cell Ranger/ARC excluded and MaxQuant pending.

See [current SHAP catalog scope](../../genomic-shap-catalog.md). Earlier notices are retained history.

---

# Current native Tree SHAP and source-provider review

250 frozen papers;456 labels;495 providers;2751 observations;2089 reviewed uses and662 pending. There are204 scoped families (38 native,166 upstream) and231 missing labels. This adds one scoped native Tree SHAP family, seven recovered observations, three separately named pending packages and ten primary role reviews. Every earlier review and unrelated observation/provider remains unchanged. Whole-package, author-recipe, whole-paper and whole-goal completion remain open.

Native Java tree-path-dependent Tree SHAP from complete prepared ensembles, training covers and observations. All outputs, feature/row positions, original <= routing, explicit float32 casting and NaN/default branches remain. Nineteen native tests passed on Windows and Linux. Each of four original SHAP0.42.1 reference profiles (Windows/Linux with sklearn1.2.2/1.3.0) compared all29172 values across661 rows and seven complete synthetic controls, including the342-row/37-feature forest; all saved replays passed. Every row of the six smaller controls also passed an independent complete-coalition oracle. The optional fitted-forest exporter preserves all original prepared tree arrays. Native calculation and portable semantic replay require Java only. This qualifies one explicit tree-path-dependent component, not an author recipe or the entire SHAP package. P240 leaves background/perturbation choices unreported. P148 shapmat supplies a background game and has a reported sklearn1.2.2 versus current wrapper ^1.3.0 discrepancy. Genomic DeepSHAP/fork recipes, background/interventional attribution, R kernelshap and shap-hypetune remain pending; helpers add no family credit.

**Warnings and required actions:** Use the standalone org.jlinalg.cli.TreeShapToolsCli public entry point and docs/tree-shap.md. Read WARNINGS.md and FAILURE.json. Missing inputs or unsupported methods/formats: SKIP3/exit3; skip dependent assessment and supply exact prepared inputs or the appropriate upstream operation. Invalid data, integrity, capacity, interruption or numerical failure: FAIL2/exit2; no completed result, diagnose before a NEW output. Require successful --verify, which recomputes every saved value. Do not replace a requested neural/background/R method with the native path game, infer author options, drop observations or classes, relabel probabilities, repair IEEE values or refresh old source bindings. Retain the producing JAR with actual study results. Native execution installs nothing. Keep local WSL disabled. Cell Ranger/ARC remain excluded and MaxQuant remains skipped/pending.

See [catalog scope](../../shap-catalog.md). Earlier notices remain retained history.

---

# Current original scran single-cell workflows

250 frozen papers;453 labels;492 providers;2744 observations;2079 reviewed uses and665 pending. There are203 scoped families (37 native,166 upstream) and229 missing labels. One scoped upstream scran family and three primary role reviews are added; all2076 earlier reviews and unrelated observations/providers remain unchanged. Native selection helpers add no extra family credit. Whole-paper and whole-goal completion remain open.

Scoped original scran1.28.2,1.30.2 and1.34.0 modelGeneVar/getTopHVGs, buildSNNGraph and findMarkers operations. Each exact source is compiled unchanged over pinned R4.4.3 dependencies and239 final original definitions are checked. All42 complete original comparisons and33 intended-cause refusals passed;29 native tests passed on Windows and Linux, and nine complete saved bundles were verified on Windows without R using the identical producing JAR. Comparisons retain all2000 genes/200 cells of the original mockSCE fixture and a separate complete2000-gene/100000-cell sparse assay. All1693725 typed values and48000 metadata curve evaluations were compared. Legitimate missing results and empty HVG selections remain unchanged. Native Java HVG selection adds no extra family credit. P051 reports1.34.0 with patient-blocked variance/HVG selection, Jaccard SNN graph and upregulated markers. P082 code availability reports1.28.2 while its raw Methods near-name version stays null; its exact author design and literal effect threshold remain unresolved. Design selects the original linear-model branch and the source adds group terms; generic Welch testing is not substituted. P087 reports1.30.2 for SNN similarities. Normalization, PCA, Louvain/modularity, AUCell, cluster annotation and manual merges remain separate. No historical author environment, author recipe, whole-tool coverage, biological accuracy or whole paper is claimed.

**Warnings and required actions:** Use scran-tools --help and the guide. Read WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, source/diagnostics.json and original process stderr. Missing, forbidden or unsupported prerequisites: SKIP3/exit3; skip dependent analysis and separately provide the exact permitted Linux x86_64 runtime or whole trusted SCE input. Keep local WSL disabled. Invalid data, integrity, capacity, process or numerical failure: FAIL2/exit2; no completed result, diagnose before a NEW output. Analysis never installs or downloads. Retain original inputs and the real producing JAR for study results. Never repair identifiers/nonfinite values, subset an input to force a pass, infer author settings, substitute editions or refresh old bindings. P082 author-specific ambiguity remains open. Cell Ranger/ARC stay excluded; MaxQuant stays skipped/pending.

See [guide](../../scran-development.md) and [qualification](../scran-editions-validation/QUALIFICATION.json). Earlier notices remain retained history.

---

# Current original GLIMPSE imputation/phasing workflows

250 frozen papers;453 labels;492 providers;2744 observations;2076 reviewed uses and668 pending. There are202 scoped families (37 native,165 upstream) and230 missing labels. One scoped upstream GLIMPSE family and three primary role reviews are added; all2073 preceding reviews and unrelated observations/providers remain unchanged. Native helpers add no extra family credit. Whole-paper and whole-goal completion remain open.

Scoped original GLIMPSE1.1.1 likelihood-based and GLIMPSE2.0.1 read-based genotype imputation/phasing. Whole-source chr22 tutorial comparisons cover all3199 prepared reference samples and929834 reference variants, complete original target likelihoods or the complete original1x BAM, and every ordered output INFO/FORMAT payload bit. GLIMPSE1 produces929834 phased GT plus original ligated GP records; GLIMPSE2 produces928514 records after its source-directed1320 monomorphic-site exclusions. Original missing PL/GL fields remain absent and are warned, rather than filled. Complete input/index/allele-occurrence checks precede external analysis; late-task failures and owned-process limits admit no completed cohort prefix. Native GT/GP association and index helpers add no extra family credit. Whole tutorial execution validates these configurations; other input/model combinations are not represented as author-recipe or biological validation. P078 reports1.1.1 in primary code availability; P071/P092 report generation2 without a patch release. Explicit runtime2.0.1 does not repair those raw fields. AncIBD, Eagle, upstream likelihood calling, historical panels, author datasets and whole-paper reproduction remain separate.

**Warnings and required actions:** Use glimpse-tools --help and the guide. Review WARNINGS.md, FAILURE.json and every original stage log. Missing, forbidden or unsupported prerequisites: SKIP3/exit3; skip dependent analysis and use separate permitted Linux x86_64 AVX2 setup or the exact pinned offline files. Keep local WSL disabled. Invalid inputs, integrity, process, capacity or numerical failures: FAIL2/exit2; no completed prefix, diagnose and retry in a NEW directory. Do not refresh saved bindings, rename biological IDs, repair alleles/counts, normalize probabilities, drop inputs or substitute editions. Unavailable likelihoods and source monomorphic exclusions are explicit warnings, not biological absence. Cell Ranger/ARC remain excluded; MaxQuant remains skipped/pending.

See [guide](../../glimpse-development.md) and [qualification](../glimpse-workflow-validation/QUALIFICATION.json). Earlier notices remain retained history.

---

# Current original WhatsHap phase and haplotag cohorts

250 frozen papers; 453 labels; 492 providers; 2744 observations; 2073 reviewed uses and 671 pending. There are201 scoped families (37 native,164 upstream) and231 missing labels. One scoped upstream WhatsHap family and three source reviews are added; all2070 preceding reviews and every unrelated observation/provider remain unchanged. Native helpers add no extra family credit. Whole-paper and whole-goal completion remain open.

Scoped original WhatsHap2.3/2.4 trusted-GT read-based phase, haplotag and combined execution over complete declared task/VCF/alignment cohorts. All input samples, genotype alleles/ploidy and ordered BAM core/non-phase fields are checked. Original PySAM whole-VCF BGZF/tabix transport preserves decoded bytes; complete mapped index populations and phase/tag tables are checked. Reference policy is explicit: require matching REF or report every mismatch and preserve original alleles. Retain missing-RG/sample zero outcomes and flag-specific original unmapped mapping annotations. Original2.3 fails on the identical whole PacBio CRAM context that2.4 completes; retain its raw refusal and FAIL2/no completed cohort, without patches, conversion or automatic version substitution. P214 names2.4, P247 phase2.3, and P210 does not report an edition. Pedigree/genotype-changing modes, other algorithms, author recipes, biological phase accuracy and whole-paper reproduction are separate. Native integrity helpers add no family credit.

**Warnings and required actions:** Use whatshap-tools --help and the guide. Read root WARNINGS.md, FAILURE.json and all original process logs. Exact prerequisites missing, forbidden or unqualified: SKIP3/exit3, skip dependent analysis and use separate permitted setup or exact offline archives. Keep local WSL disabled. Invalid data, integrity, process or whole-cohort capacity failure: FAIL2/exit2, no completed prefix; preserve inputs/partial outputs and diagnose in a NEW path. Never patch packages, refresh old identities, rename biological IDs, drop input records, silently repair REF or automatically upgrade editions. Source2.3 CRAM refusals and zero results remain explicit; no biological absence or whole-paper/whole-goal completion is inferred. Cell Ranger/ARC remain excluded; MaxQuant remains skipped/pending.

See [guide](../../whatshap-development.md) and [qualification](../whatshap-workflow-validation/QUALIFICATION.json). Earlier notices remain retained history.

---

# Current Bismark and cemba-data/YAP mapping workflows

250 frozen papers; 453 labels; 492 providers; 2744 observations; 2070 reviewed uses and 674 pending. There are 200 scoped families (37 native, 163 upstream) and 232 missing labels. Two scoped upstream mapping families and three source reviews are added. Both existing P061 reviews and the entire P061 observation population remain unchanged. Native helper components receive no extra family credit. Whole-paper and whole-goal completion remain open.

Original Bismark0.16.2/Bowtie2.4.1 WGBS/SE and explicit0.20.0/0.20.1 mapping contexts are qualified. WGBS sample deduplication precedes explicitly declared same-cell-type replicate concatenation and original methylation extraction, with complete native reference/report checks. YAP uses separate R1 PBAT/R2 directional streams, original MAPQ10/coordinate sort and per-end Picard3.0.0 removal, then original ALLCools1.0.8 profiles; two-pass contacts consume pre-Picard ends. Paper0.20/2.3 patches remain unresolved, and deposited two-pass Bowtie1 differs from Methods Bowtie2. Inputs, references, header policy and engine basis are explicit; no preprocessing, biological independence, author settings or whole-paper reproduction is inferred. Native P046/P061 supplied-metric criteria are separate components, without extra family credit.

Scoped original cemba-data/YAP1.6.8 mapping from complete declared already-demultiplexed cell FASTQ cohorts is qualified: source two-Cutadapt stages, one-pass snmC or two-pass snm3C with source-bound native splitting, original Bismark/SAMtools/Picard processing, ALLCools BAM-to-ALLC and one-pass merged-CpG extraction, and the whole unmodified two-pass contact module. Preserve literal names/read-length anchors, strict min_gap, Pandas chromosome-index inference and GNU-sort keys/deduplication. Deposited Bowtie1 versus Methods Bowtie2 is an explicit selection; author patch identities remain unresolved. Demultiplexing/barcode recipes, automatic paper cell QC, broader framework modes, ALLCools dataset/clustering/DMR roles and biological/whole-paper reproduction remain separate. This is one scoped upstream family, with no separate native splitter/criteria credit.

**Warnings and required actions:** Read the main guide, root WARNINGS.md, FAILURE.json and each original process log. Download/install only in separate permitted setup; if forbidden or exact prerequisites are unavailable, report SKIP3/exit3, skip dependent analysis and supply exact offline prerequisites or ask the administrator. Keep local WSL disabled. FAIL2/exit2 means invalid data, integrity, process, numerical or whole-cohort capacity failure; no completed prefix. Preserve original inputs and diagnose in a NEW output path. Never patch source, repair names/nonfinite values, drop external inputs, refresh old identities or silently change scientific parameters. Supply demultiplexed YAP cells and explicit reference/provenance, engine basis and capacities; paper patch versions and biological QC remain separate. Cell Ranger/ARC remain excluded; MaxQuant remains skipped/pending.

See [guide](../../bismark-yap-tools.md) and [qualification](../bismark-yap-workflow-validation/QUALIFICATION.json). Earlier notices remain retained history.

---

# Current Strelka2 workflow and source roles

250 frozen papers;453 labels;492 providers;2744 observations;2067 reviewed uses and677 pending. There are198 scoped families(37native,161upstream) and234 missing labels. This adds one scoped upstream family and two source reviews, with one earlier review and its full observation preserved unchanged. Four contexts cover three uses, including the two distinct P132 definitions. Native components receive no separate family credit. The full250-paper goal remains active.

Unmodified original Strelka2.9.10 somatic calling/scoring provides complete explicit common-reference tumor/control pair cohorts, matched or shared-control roles, whole BAM/CRAM2.1/3.0, original WGS/targeted and empirical-scoring choices, optional complete target/candidate/forced resources and explicit original temporary-file retention. Native Java scans every supplied alignment and complete per-contig indexed population, verifies literal reference/declared M5, validates every original VCF record/finite critical annotation/count tier and independently replays complete output index populations. Original NORMAL/TUMOR columns and all variant/reference-only forced rows remain intact; missing ALT/denominators and absent RG/SM/M5 are unassessed, never repaired. Native supplied-evidence CPLD-CH/CHIP masks preserve distinct source thresholds and exact cohort proportions without inventing binomial, annotation, resource or association semantics. Separate setup copies a whole private Python2.7.15 prefix and binds full original/runtime payloads plus selected host closure. SKIP3 skips unavailable/forbidden/unqualified prerequisites; FAIL2 admits no complete result for data, numerical, integrity, process or complete-capacity failure. No independent caller/random-forest refit, every-subinterval index proof, whole author environment/unreported setting, CancerVision/Polysolver/MuTect/VEP/cohort-association or whole-paper reproduction is claimed.

**Warnings and required actions:** Read docs/strelka2-tools.md, exported SETUP.txt, root/bundle WARNINGS.md, FAILURE.json, failure.stacktrace, source-findings.json and every original process/pyflow log. Supply the pinned official Strelka2.9.10 archive and permitted complete Python2.7.15 source prefix; run separate setup into NEW private paths, never execute/modify a shared source prefix. Where allowed, use explicit --allow-download; otherwise supply exact offline prerequisites or ask the administrator and skip dependent analysis. Preserve all original inputs, raw/partial/failed captures, actual producing JARs/driver classes and required runtimes. Never patch upstream, subset external inputs to pass, repair identifiers/nonfinite values, silently change settings/capacity or refresh old expected identities. Confirm specimen/reference provenance where RG/SM/M5 is absent. Inspect coverage/targets/settings for zero calls or all filtering. Reference-only forced sites retain unavailable fractions. Cell Ranger/ARC remain excluded; MaxQuant remains skipped/pending.

See [guide](../../strelka2-tools.md) and [qualification](../strelka2-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.

---

# Current Mutect2 workflow and source roles

250 frozen papers;453 named labels;492 provider definitions;2744 observations;2065 reviewed uses and679 pending. There are197 scoped families(37native,160upstream) and235 missing labels. This checkpoint adds two new primary-use reviews, expands one already reviewed role without rewriting it and adds one scoped upstream family. Native components receive no separate family credit. The full250-paper goal remains active.

Unchanged original GATK4.7.0.0 Mutect2/FilterMutectCalls provides guarded complete single-individual tumor/normal, tumor-only and single-sample mitochondrial workflows, optional original orientation learning, explicit whole BAM libraries, FASTA, targets and prior resources. Native Java scans all original BAM records and complete per-contig mapped-index populations; checks literal reference/VCF alleles and finite annotations; retains every variant, genotype and preexisting annotation through filtering; and independently replays complete per-contig VCF/index populations. Germline resources require per-alternate finite AF; PoN membership and POPAF are not population allele frequency. Original fitted AF is not replaced by AD ratios. Native supplied-evidence P042/P144 masks preserve inclusive/strict boundaries, missing/unassessable evidence and caller-intersection limits without removing rows. Missing/forbidden/unqualified prerequisites skip with SKIP3; invalid data, nonfinite critical output, numerical/convergence, integrity or capacity failures remain FAIL2. Actual BGZF BAM is required; no SAM/CRAM conversion or remote reference lookup occurs. Original models run upstream; no independent assembly/likelihood/filter refit, every-subinterval index proof, historical4.0/4.1.4.1 parity, circular mitochondrial reconstruction, CancerVision/Strelka/Platypus/in-house caller or whole-paper reproduction is claimed.

**Warnings and required actions:** Read docs/mutect2-tools.md, exported SETUP.txt, root/bundle WARNINGS.md, FAILURE.json, failure.stacktrace, source-findings.json and every original process stdout/stderr/ledger. Reuse the pinned official GATK4.7 JAR and permitted working Java17+; where needed install separately only where allowed, otherwise ask the administrator for the exact offline prerequisite and skip analysis. Bind the complete existing runtime in a NEW report; analysis never installs software. Preserve every whole input, raw/partial/failed output, required runtime and actual producing JAR/driver class. Diagnose before NEW output; never patch upstream, subset external inputs to pass, rename IDs, repair nonfinite values, silently change science/capacity or refresh old identities. Inspect coverage/reference/targets/thresholds for zero calls and original evidence for missing AF. Cell Ranger remains excluded; MaxQuant remains skipped/pending.

See [guide](../../mutect2-tools.md) and [qualification](../mutect2-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.

---

# Current scDblFinder workflow and source roles

250 frozen papers;453 named labels;492 provider definitions;2744 observations;2063 reviewed uses and681 pending. There are196 scoped families(37native,159upstream) and236 missing labels. This checkpoint adds three primary-use reviews and one scoped upstream family. Native numerical components receive no separate family credit. The full250-paper goal remains active.

Unchanged scDblFinder 1.23.4 performs RNA doublet detection on a complete supplied trusted SingleCellExperiment RDS, using original xgb/default processing and split-by-sample behavior. Whole inputs, all observed/artificial result rows, raw RDS/TSV, thresholds, warnings and actual producers are retained. Native Java checks every exported finite score, strict original score>threshold class relation, complete observed-cell identity, inclusive observed/artificial diagnostics, sample-weighted rate summaries and available cluster-pair expectations. Optional explicit KEEP_BELOW and EXCLUDE_ABOVE masks preserve their equality differences and never remove rows or replace original classes. The complete R4.4.3 profile and all81 original ordinary/S4 definitions are checked. P046 reports1.23.4; P049/P228 editions, complete commands and sample assignments remain unreported. Independent classifier/threshold-optimizer/forest reconstruction, raw-RDS decoding, biological error-rate estimation, Cell Ranger/CellBender, downstream Seurat/Harmony and whole-paper reproduction are not established. The source table return does not contain fitted XGBoost forests. Missing/forbidden/unqualified prerequisites skip with SKIP3; invalid data, capacity, numerical/convergence, nonfinite or integrity failure remains FAIL2.

**Warnings and required actions:** Read docs/scdblfinder-tools.md, exported SETUP.md, WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, source/diagnostics.json, effective-arguments.json and process stderr. Install the complete exact private profile only where permitted; otherwise ask the administrator and skip dependent analysis. Supply original complete counts, IDs and explicit sample/cluster choices. Preserve all original/partial/failed results and actual producing JARs/driver classes. Diagnose before NEW output; no upstream patches, external input subsets, identifier/nonfinite repairs, silent settings changes or old saved-identity refreshes. Cell Ranger remains excluded; MaxQuant remains skipped/pending.

See [guide](../../scdblfinder-tools.md) and [qualification](../scdblfinder-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.

---

# Current MungeSumstats workflow and expanded source roles

250 frozen papers;453 named labels;492 provider definitions;2744 observations;2060 reviewed uses and684 pending. There are195 scoped families(37native,158upstream) and237 missing labels. This checkpoint adds one primary-use review and one scoped upstream family; P019 gains its additional formatting/identifier context without a second review credit. Existing P120 review remains unchanged. No separate native-family credit is assigned. The full250-paper objective remains active.

Unchanged MungeSumstats1.10.1 performs complete requested summary-statistic formatting/QC with explicit GRCh37/GRCh38 and dbSNP144/155 references. Original column/ID inference, allele changes, imputation and filters remain source operations with whole original inputs, outputs, indicators and exclusion logs retained. Known premature original-parser reads remain FAIL2 even when a returned table is finite; the original IEU partial capture is retained unreportable. Native Java checks all exported finite critical statistics, requested forced signed-Z relationships and original numerical sample-size/allele-swap controls. Conversion uses complete original bundled Ensembl chains dated2022-11-25 through the unchanged existing-cache branch. Numerical, integrity and whole-capacity failures remain FAIL2; missing/forbidden/unqualified prerequisites skip dependent analysis with SKIP3. Paper versions, reference releases and exact arguments are unreported. Independent full QC/reference-allele reconstruction, raw-RDS decode, downstream TWAS/FUMA, METAL/LDSC, instrument selection/MR and whole-paper reproduction are not established.

**Warnings and required actions:** Read docs/mungesumstats-tools.md, exported SETUP.md, WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, source/PARSER-FAILURE.json, diagnostics.json, original QC/exclusion logs and process stderr. Install complete exact references/runtime only where permitted; otherwise ask the administrator and skip dependent analysis. Invalid data, nonfinite critical output, capacity, numerical or integrity failure admits no complete result. Retain all whole inputs, original/partial models, producing JARs/driver classes and failed attempts. Diagnose before NEW output; no source patches, external input subsets, identifier/nonfinite repairs, silent setting changes or saved-identity refreshes. Inspect original requested QC transformations and zero-P/infinite-Z failures. Cell Ranger remains excluded; MaxQuant remains skipped/pending.

See [guide](../../mungesumstats-tools.md) and [qualification](../mungesumstats-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.

---

# Current Slingshot workflow and corrected source roles

250 frozen papers;453 named labels;492 provider definitions;2744 observations;2059 reviewed uses and685 pending. There are194 scoped families(37native,157upstream) and238 missing labels. This checkpoint adds seven primary-use reviews and one scoped upstream family. One missed P165 Slingshot observation is recovered and one P018 angular Azimuth false hit is explicitly retired, so total observations are unchanged. Azimuth remains pending and receives no implementation credit. The full250-paper objective remains active.

Unchanged Slingshot2.10.0/TrajectoryUtils1.10.1/princurve2.1.6 fits whole-input lineages and simultaneous principal curves. Java verifies complete finite mean centers, covariances, simple/diagonal/full cluster distances, original positive-distance floor, overlapping initial lineage weights, typed missing-pseudotime assignments and the original convergence objective/stopping rule. Independent unchanged whole-prefix and exact prior-weight default-spline calls establish convergence without hiding the original silent spline fallback. Original iteration-limit, singular, invalid and capacity failures remain failed. Zero total lineage mass makes the original global rank normalizer nonfinite and receives FAIL2; that earlier finite-looking model is retained unreportable. Ordinary per-lineage structural NA remains preserved. Mean modes only; full-covariance Java reciprocal1-norm condition>=1e-10. Original internal weight-mask rules and curve approximation are retained. Only P073 reports Slingshot2.10.0; other editions/commands are unreported. No independent MST/spline refit, raw-RDS/plot-pixel decode, tradeSeq, downstream dynamic-expression tests, biological accuracy or whole-paper equivalence is certified. Three Azimuth source uses are reviewed but its runtime remains pending; P018 azimuth was an angular coordinate.

**Warnings and required actions:** Read docs/slingshot-tools.md, WARNINGS.md, input-view.json, all original-stage diagnostics, convergence.json and process stderr. Missing/forbidden/unqualified prerequisites: SKIP3/exit3; skip dependent analysis and prepare a permitted exact private profile using exported setup. Warm graphics/font caches only in a NEW UNBOUND runtime before first binding. Invalid, capacity, numerical/integrity failure or unproven convergence: FAIL2/exit2; no complete requested result. Preserve every original input, failed/partial model and actual producing JAR/driver class. Diagnose before NEW output without source patches, external input subsets, identifier/nonfinite-input repairs, silent parameter changes or old-identity refreshes. Original structural pseudotime NA and weight-update mask rules remain explicit. Cell Ranger is excluded; MaxQuant is skipped/pending.

See [guide](../../slingshot-tools.md) and [qualification](../slingshot-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.

---

# Current original Milo workflows and source reviews

250 frozen papers;453 named labels;492 provider definitions;2744 observations;2052 reviewed uses and692 pending. There are193 scoped families(37native,156upstream) and239 missing labels. This checkpoint adds four primary-use reviews, one explicitly recovered P087 MiloR observation and one scoped upstream family, with no separate native-family credit. The full250-paper objective remains active.

Unchanged miloR1.8.1/2.0.0 whole-SCE graph construction, refined centre sampling, sample counts, additive fixed-effect NB/QL abundance, optional sample-aggregated logcounts group markers and plots. Java checks every complete exported binary neighbourhood, sample count, annotation, expression mean and all four source spatial-FDR weightings. Complete500x500 and100x900 original inputs and1024x1200 authored sparse controls remain intact. Library-adjusted k30/prop0.3 existing35-dimensional controls preserve all dimensions for original neighbour-distance FDR while graph/local distances use30. P008 reports no edition and imports a separate precomputed cross-species matching table; that matching is not qualified. Original dense aggregated marker failures remain failed. Raw original sparse marker leaves match the whole function without NA/Inf assignments. No native PCA/UMAP/NB/QL/marker refit, GLMM, exact author environment, biological accuracy or whole-paper equivalence is certified.

**Warnings and required actions:** Read docs/milo-tools.md, WARNINGS.md, input-view.json, original stage diagnostics, marker-leaf witness and process logs. Missing/forbidden/unqualified prerequisites: SKIP3/exit3 and skip dependent analysis; prepare a permitted exact private runtime using exported setup. Invalid, capacity, numerical/convergence/rank or integrity failures: FAIL2/exit2 and no complete requested result. Preserve all original/failed inputs, outputs, runtimes and actual producing JARs/driver classes. Diagnose before NEW output without upstream patches, external cell/gene subsets, ID/NaN repairs, silent fit changes or old-identity refresh. Original reciprocal-weight assignments and marker NA/Inf assignments are disclosed; requested markers needing numerical assignments are withheld. Cell Ranger remains excluded; MaxQuant remains skipped/pending.

See [guide](../../milo-tools.md) and [qualification](../milo-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.

---

# Current CellTypist source reviews and CPU workflow

250 frozen papers;453 named labels;492 provider definitions;2743 observations;2048 reviewed uses and695 pending. There are192 scoped families(37native,155upstream) and240 missing labels. This checkpoint adds three source-use reviews and one scoped upstream family, with no separate native-family credit. The full250-paper objective remains active.

Original unmodified CellTypist1.6.0/1.6.3 CPU custom training, two-pass top-gene feature selection, ordinary/fast annotation, heuristic/supplied over-clustering, majority voting, original dotplots and annotated H5AD. Java independently checks every complete exported query cell, scaler/margin/independent sigmoid, threshold label, majority vote and dotplot statistic. Complete original2000x18950 training and400x18950 query controls remain intact. P008 did not report an edition; P093 reports1.6.0 in popV and P094 reports1.6.3 label transfer. The inspected popV0.2.2 confidence caller stores maximum sigmoid although the paper describes vote purity. Standalone controls explicitly use n_jobs1 rather than that caller n_jobs10/reference subsample. No full popV, native optimizer/Leiden refit, independent H5AD/pixel interpretation, biological accuracy or whole-paper equivalence is certified.

**Warnings and required actions:** Read docs/celltypist-tools.md, WARNINGS.md, source warnings, input-view.json and process logs. Missing/forbidden exact prerequisites: SKIP3/exit3, dependent analysis skipped; prepare a permitted runtime separately. Invalid, numerical/convergence, integrity, requested-vote or whole-capacity failure: FAIL2/exit2, no complete requested result. Preserve all whole original/failed inputs, models, outputs, runtimes and actual producing JARs/driver classes. Diagnose before NEW output without source patches, cell/gene subsets, ID/NaN repair, silent setting changes or old-identity refresh. Independent sigmoids, vote purity and original truncated Unassigned labels remain distinct. Cell Ranger stays excluded; MaxQuant stays skipped/pending.

See [guide](../../celltypist-tools.md) and [qualification](../celltypist-workflow-validation/QUALIFICATION.json). Earlier checkpoints remain retained history.

---

# Current original Juicer CPU workflow

250 frozen papers;453 named labels;492 provider definitions;2743 observations;2045 reviewed uses and698 pending. There are191 scoped families(37native,154upstream) and241 missing labels. This checkpoint adds one scoped upstream family and zero new source-review or native-family credit. The full250-paper objective remains active.

Scoped complete unmodified original Juicer CPU1.6 FASTQ-to-base-pair-map workflow with classic BWA0.7.17-r1188, original Tools1.19.02 and separate Java8. Explicit raw and normalized operations retain the whole read/reference population, original default grids and every source output. Native Java checks every reference/packed-index base, full FASTQ/SAM identity/order/quality/CIGAR/NM/MD/multiplicity, source restriction coordinate, normal-contact duplicate decision and raw map cell. Complete original500000-pair/236-contig and independent generated726000-pair/two-contig controls remain intact. Unavailable source normalization remains FAIL2/unreportable; an explicit new raw analysis certifies raw maps only and never relabels a failed normalized analysis. Complete .hic source/native witnesses preserve every matrix/expected/vector bit and all four source codecs. Historical1.5, author-unreported editions, explicit CPU HiCCUPS, SCALE downstream callers, chimeric/collision interpretation, native normalization refitting/convergence and whole-paper biological QC remain separately qualified or pending.

**Warnings and required actions:** Read docs/juicer-tools.md, WARNINGS.md, analysis-status.json, every original process log and native-audit/*/normalizations.json. Choose explicit raw or normalized scope before analysis. Missing/forbidden prerequisites or unqualified requested branches: SKIP3/exit3; skip dependent analysis and prepare a permitted exact runtime separately. Invalid data, integrity/resource failure, empty maps or unavailable requested normalization: FAIL2/exit2, no complete result for that operation. Raw success never admits unavailable normalized views. Default GPU HiCCUPS is explicitly skipped in this CPU profile; original Arrowhead can report sparse maps without domains. Retain all original/failed inputs, outputs, runtimes, exact producing JARs and actual scientific driver classes. Diagnose before NEW output without source patches, input/reference subsets, identifier/NaN repairs, silent scientific setting changes or old-identity refresh. Cell Ranger remains excluded; MaxQuant remains skipped/pending.

See [qualification](../juicer-workflow-validation/QUALIFICATION.json) and [guide](../../juicer-tools.md). Earlier checkpoint notes remain retained history. The effective registry identifies current scoped availability.

---

# Current Juicer reviews and native map-resolution QC component

250 frozen papers;453 labels;492 provider definitions;2743 observations;2045 reviewed uses and698 pending. There remain190 scoped families (37 native,153 upstream) and242 missing labels. Four reviews and a native QC component add zero tool-family credit. The full250-paper objective remains active.

Four Juicer source-use reviews cover all eight named primary paragraphs. CPU1.6, historical1.5 and unreported pipeline editions remain distinct from Juicer Tools1.19.02. The native Java map-resolution QC component preserves complete endpoint multiplicities, source coordinate/fragment filters, cached duplicate rows, floor thresholds and the actual search path. The exact original fixed-genome search agrees at313650bp over320 evaluations on all8004 generated coverage rows on Windows/Linux; all2004 fresh generated contacts match the original AWK coverage. Sparse original shell errors and zero thresholds withhold estimates. The explicit reference-size profile is a native extension. Complete Juicer processing and downstream Tools remain pending.

**Warnings and required actions:** Read docs/juicer-map-resolution.md, WARNINGS.md, FAILURE.json and any search-trace.json. The original script fixes its genome size to hg19 even though P195 reports GRCh38; author changes are unestablished. Do not certify the paper QC thresholds from this component, silently change assemblies/coordinates, replace empty AWK output with zero, subset inputs, refresh old identities or infer full Juicer/Arrowhead/HiCCUPS/Pearsons implementation. Unsupported analysis modes mean SKIP3/exit3 with dependent analysis skipped. Invalid, numerical, integrity and capacity failures mean FAIL2/exit2 with no completed estimate. Preserve all original/failed evidence and exact producing JARs. This checkpoint adds zero tool-family credit; Cell Ranger remains excluded and MaxQuant runtime remains skipped/pending.

See [qualification](../juicer-qc-component-validation/QUALIFICATION.json), [reviewed roles](../juicer-reviewed-source-audit/ROLES.json) and [guide](../../juicer-map-resolution.md). Earlier checkpoints below are historical.

---

# Current original HiC-Pro workflow and reviewed paper uses

250 frozen papers;453 labels;492 provider definitions;2743 observations;2041 reviewed uses and702 pending;190 scoped families(37native,153upstream);242 missing labels. This checkpoint adds four primary-use reviews and one scoped upstream family; no additional native-family credit. The full objective remains active.

Scoped complete standalone original HiC-Pro3.1.0 FASTQ-to-ICE execution with original source/dependency pins, whole-reference indexing, every supplied sample/library and native Java complete read-ID, class, interaction-BAM/CT, duplicate-key and raw-map audits. Full original restriction/DNase controls each retain500000pairs and the236-contig reference; Windows/Linux audits agree. Three of four original control ICE fits did not converge: exact original API replays retain all original matrix/bias bytes and withholding. The complete original restriction CLI correctly returns FAIL2. A separate generated two-sample/three-library432-pair control has four converged exact API replays and complete immutable verification on both hosts. Setup export/binding never refreshes old reports. Source coordinate-only fragment equality, strict ties, BED tail overruns, NaN biases, omitted ICE tails and DNase ignoring GET_PROCESS_SAM remain explicit. No native ICE refit, optimal mapping, historical/embedded-source interchangeability or whole-paper reproduction is claimed.

**Warnings and required actions:** Read WARNINGS.md, FAILURE.json, original process stderr, native-full-audit.json and normalization/SUMMARY.json. Missing/forbidden prerequisites or unqualified requested branches mean SKIP3/exit3 and dependent analysis skipped; prepare permitted exact setup separately. Invalid input/source/integrity/capacity or any nonconverged requested normalization means FAIL2/exit2 and no complete result. Retain all original inputs, runtimes, source outputs, failed fits and exact producing JARs. Resolve the named cause before NEW output; never subset data/reference, repair names/NaN/source rows, change scientific thresholds or refresh saved identities to force passing. Original DNase supplies no interaction BAM; use its class TSVs/native reports. Source review does not establish author commands, embedded-source equivalence or whole-paper reproduction.

See [qualification](../hicpro-workflow-validation/QUALIFICATION.json), [reviewed roles](../hicpro-reviewed-source-audit/ROLES.json), and [guide](../../hicpro-tools.md). Original extracted version fields remain retained; reviewed version statements are separate. Earlier availability notes remain history; the effective registry is current.

---

# Current FINEMAP source-use reviews

250 frozen paper identities; 453 labels; 492 provider definitions; 2743 observations; 2037 reviewed uses and 706 pending. There are 189 scoped families (37 native, 152 upstream) and 243 missing labels. This checkpoint adds 3 source reviews and 0 tool-family credit. The full 250-paper objective remains active.

Three complete primary-source FINEMAP usage reviews cover nine named paragraphs, the explicitly reported 1.3.1/1.4 editions, Japanese/UKB dosage LD, in-sample covariate-adjusted LD, same-trait-participant LD and reported causal-count settings. SuSiE consensus, CLPP, external GTEx reuse, author enrichment zero-filling and adaptive locus QC remain distinct. Only source facts are admitted. FINEMAP remains missing for implementation accounting; no original binary was downloaded, installed or executed.

**Warnings and required actions:** Read each paper-specific scope note. Do not infer unreported seeds, adaptive-refit triggers, commands, genome/allele preparation or LD/sample correspondence. Do not substitute native SuSiE or later FINEMAP for the reported program editions, or fill ordinary FINEMAP omissions with zero. Runtime setup/analysis requires a separate permitted unmodified runtime and acceptance of the original licence, including its indemnification and copying/transfer restrictions; that decision is pending. Missing/forbidden dependencies mean SKIP3 with the dependent analysis skipped; invalid input/process/numerical/integrity/capacity failures mean FAIL2 with no complete result. Preserve all original source, failed attempts and exact producers. Cell Ranger stays excluded and MaxQuant runtime stays skipped/pending. No complete FINEMAP family, full paper, release or literature Pages deployment is admitted here.

See [reviewed roles](../finemap-reviewed-source-audit/ROLES.json) and [source profile](../finemap-reviewed-source-audit/SOURCE-PROFILE.json). Earlier checkpoints below are historical.

---

# Current scoped SAIGE-GENE workflow

250 frozen papers;453 named labels;492 provider definitions;2743 observations;2034 reviewed uses and709 pending;189 scoped families(37native,152upstream);243missing labels. One scoped SAIGE-GENE family added; zero paper/source-review or additional native-family credit.

Scoped original SAIGE1.5.2 gene burden/SKAT-O execution on complete diploid-autosomal PLINK inputs and qualified whole typed null models, with native Java literal gene-file grammar, complete cohort/member/mask/omission ledgers, source-ordered marker identities, post-imputation gene QC, weighted per-person MAX ultra-rare collapse, rare/ultra-rare counts and canonical withholding. Five original full/sparse binary/quantitative/beta/equal/custom-positive source profiles cover474rows;104rows are unreportable and withheld, including all100quantitative-sparse rows after77PCG failures and two infinite-SE masks plus their dependent summaries. Five whole-input source replays and Windows/Linux native verification preserve every original output byte. SKAT/SKAT-O/Cauchy/SPA/PCG, mixed-model estimation and effects remain upstream; no independent estimator/calibration or historical/full-paper equivalence is claimed. P106 compares SAIGE-GENE+ against Meta-SAIGE across UKB binary/continuous traits; P141 uses gene burden/SKAT-O selection for rare-variant PRS. Neither paper established its exact software version. Meta-SAIGE, PRS training, source author data/annotations/settings, conditional/dosage/nonautosomal/signed-weight and tied-position profiles remain separate. Native helpers earn no additional family credit.

**Warnings and required actions:** Read WARNINGS.md, gene-result-audit.tsv and every original log. Missing/forbidden/changed original runtime dependencies mean SKIP3/exit3 and the dependent analysis is skipped; permitted installation is a separate explicit setup command. FAIL2/exit2 admits no complete result after invalid input/source/process/integrity/capacity failure. Explicit non_estimable retention withholds P/effect/SE fields, preserves original rows and can yield no reportable associations; missing statistics are not zero/null evidence. Known original sparse-triangle storage does not certify valid covariance; assess numerical/calibration suitability and do not repair stored matrices silently. Retain complete original inputs/models/outputs, failed attempts and exact producing JARs. Resolve the named cause before NEW output; never subset data, repair IDs, change expected source results or refresh saved identities to pass.

See [qualification](../saige-gene-workflow-validation/QUALIFICATION.json), [current source-role coverage](saige-gene-workflow-coverage.json) and [guide](../../saige-gene-tools.md). Frozen paper/review bytes and earlier pending-implementation notes are retained as history; the effective registry gives current availability.

---

# Current scoped BWA-MEM2 workflow

250 frozen papers;453 named labels;492 provider definitions;2743 observations;2034 reviewed uses and709 pending;188 scoped families(37native,151upstream);244missing labels. One scoped BWA-MEM2 family added; zero paper/source-review or additional native-family credit.

Scoped original BWA-MEM2 2.2.1/2.3 Linux x86_64 complete-reference indexing and single/paired FASTQ alignment, with native Java full FASTA/ANN/AMB/PAC/both-strand0123, original read/mate/quality/clip/order and SAM/CIGAR/NM/MD audits. Four full original index profiles and16 alignment profiles passed independent original-source comparisons and Linux/Windows immutable native verification; four whole-input replays passed strict component/SAM-data-byte comparisons. Original2.3 retains a2.2.1 banner and SAM version; all original payload identities select the release. The generated fixtures are not author biological data. Original unknown-reference seed11 filler, any-terminal-/digit name projection, secondary missing SEQ/QUAL and AS/XS/SA/MAPQ confidence scope remain explicit. P0332.2.1-Y sex-specific hg38/T2T references, P0652.2.1 augmented hg38 ATAC/ChIP and P1712.3 Kronos/LUSH roles are preserved. Author reference construction, historical settings, trimming/filtering/downstream pipelines, unqualified parameter combinations and whole papers remain outside scope. Native components receive zero extra family credit.

**Warnings and required actions:** Inspect WARNINGS.md, FAILURE.json, complete original stderr and native reports. Missing/forbidden exact prerequisites are SKIP3/exit3: skip the dependent analysis and prepare the exact permitted complete runtime separately. Invalid input, source, integrity or capacity failure is FAIL2/exit2 with no complete result. Retain all original inputs, outputs, failed attempts and exact producing JARs; resolve the named cause before NEW output. Never reduce references/indexes/reads, repair identifiers or version banners, replace unknown bases, refresh saved identities or alter expected results to pass. Unknown-reference filler is not biological sequence; unmapped/unreported fields give no negative biological evidence. Native audits do not recompute alignment confidence or prove optimal/unique mapping.

See [qualification](../bwa-mem2-workflow-validation/QUALIFICATION.json), [current source-role coverage](bwa-mem2-workflow-coverage.json) and [guide](../../bwa-mem2-tools.md). Frozen paper/review bytes and earlier pending-implementation notes are retained as history; the effective registry gives current availability.

---

# Current scoped STARsolo workflow

250 frozen papers;453 named labels;492 provider definitions;2743 observations;2034 reviewed uses and709 pending;187 scoped families(37native,150upstream);245missing labels. This admission adds one scoped original STARsolo family and zero paper/source-review credit.

Scoped original STAR2.7.11b Linux x86_64 CB_UMI_Simple integration with native Java complete-input, whitelist/VCF, MEX, filtered-value and SAM/BAM audits;9 qualified source profiles, immutable Linux/Windows native verification and genuine whole-input replay. A final source-path preflight-only change received a fresh whole-input run and both host checks; original profile producer identities remain retained. Qualified profiles cover Gene/GeneFull/Velocyto, None/TopCells source calling, source whitelist conversion, directional UMI deduplication, Uniform/EM fractional counts, both embedded-barcode mates, original WASP BAM tagging and all9 reads across two gzip lanes on a FIFO-capable Linux filesystem. Source TopCells rank/tie and invalid-whitelist quirks, nonfinite descriptive QC and absent/failing WASP tags remain prominent. Historical releases, unresolved author settings, full paper pipelines and unqualified parameter combinations remain outside this scope.

**Warnings and required actions:** Inspect each run's WARNINGS.md and complete original input/source/native evidence. Missing/forbidden exact prerequisites are SKIP3: skip the dependent analysis and supply the permitted prerequisite separately. Invalid input, source, integrity, numerical or capacity failures are FAIL2: retain originals and failed evidence, resolve the named cause and use NEW output. Never discard reads, rename identifiers, subset the index/VCF, force cell cardinality, replace NaN/Inf or change expected results to pass. WASP requires original BAM and VCF column10; missing vW is unassessable. Historical paper versions/recipes remain separate gaps.

See [qualification](../starsolo-workflow-validation/QUALIFICATION.json) and [workflow guide](../../starsolo-tools.md). Earlier checkpoint sections below are historical, including their then-missing STARsolo status; use the current JSON, registry and workflow qualification for present coverage.

---

# Current STAR and STARsolo source audit

250 frozen papers;453 named labels;492 provider definitions;2743 observations;2034 reviewed uses and709 pending;186 scoped families(37native,149upstream);246missing labels. STAR source correction adds48 reviews and zero implementations;3 recovered observations,2 relabels and1 gene-homonym exclusion yield a net2 additional observations.

All50 current STAR paper-family observations have source-reviewed roles. Existing STAR2.7.11b typed bulk alignment/index/GeneCounts and two-pass qualification remains unchanged. Roles include standalone bulk/full-length reads, embedded Cell Ranger/Space Ranger alignments, personalized genomes, cohort junction reuse and distinct chimeric pipelines. STARsolo barcode/UMI counting, historical executables/settings and whole-paper pipelines are not established by bulk alignment.

All8 current STARsolo observations have source-reviewed roles, including STAR solo/STARSolo/STARSOLO spelling recovery. Barcode/UMI counting, GeneFull, spliced/unspliced/ambiguous matrices, cell filtering and built-in WASP require a genuine separate STARsolo integration; the existing bulk STAR adapter does not supply them. STARsolo remains missing and receives zero integration credit.

**Warnings and required actions:** Read each paper-specific role and scope. P024/P104 name STAR solo and are reclassified from bulk STAR; P160/P161/P192 add3 STARsolo observations; P117 names the steroidogenic STAR gene and is excluded from software counts. Keep P192 bulk and single-nucleus cohorts/assemblies/releases separate. Never replace P160's unresolved %s parameter, transfer host releases to aligners, infer unreported barcode designs or equate expression/fusion/variant workflows with bulk GeneCounts. Exact unavailable or forbidden prerequisites are SKIP3; source/integrity/numerical/capacity failures are FAIL2 with no complete result. Preserve original inputs and failed evidence.

See [source qualification](../star-source-review/QUALIFICATION.json) and [current paper roles](../../star-paper-uses.md). All earlier checkpoints and original extraction tables below are historical; use the current papers.json, tool-inventory.json and role guide for corrected memberships.

---

# Current UMAP paper-use audit

250 frozen papers;453 named labels;492 provider definitions;2741 observations;1986 reviewed uses and755 pending;186 scoped families(37native,149upstream);246missing labels. This source-only UMAP audit adds46 reviews and zero implementations or observations.

Existing umap-learn0.5.12 adapter for supplied PCA coordinates remains scoped and unchanged. All47 currently observed UMAP paper uses now have source-reviewed summaries, including46 newly checked uses. Inputs include genomic MDS, cell expression, methylomes, network TOMs, protein data, supplied graphs and reused coordinates. Hosted Seurat/Scanpy/Pegasus/FlowJo and R umap releases, PAGA/WNN/UMAT graphs, original settings and coordinate reproduction remain separate. No additional implementation family or original runtime qualification is credited.

**Warnings and required actions:** Read each paper-specific use and scope note. Do not assign host releases or clustering/model parameters to UMAP, infer a fresh fit from reused coordinates, replace a supplied graph with a feature matrix, or rename UMAT. P053 genome-mappability tracks are a separately named source/data candidate, not manifold embeddings. Existing software availability does not establish an author recipe or whole-paper reproduction. Missing exact permitted dependencies remain SKIP3; input, integrity, numerical or capacity failures remain FAIL2 with no complete result. Keep original inputs and failed evidence.

See [source qualification](../umap-source-review/QUALIFICATION.json) and [guide](../../umap-paper-uses.md). Earlier checkpoints below are historical.

---

# Current native CADD consequence hierarchy

250 frozen papers;453 named labels and492 provider definitions;186 scoped families(37 native,149 upstream),1940 reviewed uses and801 pending uses across2741 observations;246 missing labels. This native CADD hierarchy expansion earns zero additional family, source-review or observation credit. Full implementation and review remain open.

Existing CADD1.6 lookup, preparation, calibration and complete linear-model components remain qualified. A new native Java library implements original consequence-tier selection, literal consecutive groups, first ties, GPS borrowing and all-annotation score propagation, with complete-stream capacities and explicit nonfinite counts. All168 original option/input cases retain116 successes and52 refusals with byte-identical output on Windows and Linux. The native linear, hierarchy and PHRED chain matches all published fields in both full original examples,30 annotation rows with every original feature. Full raw-VCF annotation/prediction, other CADD releases, clinical interpretation and author-specific recipes remain separately unqualified. No additional family, observation or review credit.

**Warnings and required actions:** Read docs/cadd-consequence-hierarchy.md and the native linear-model numerical envelope. Supply complete source-scored annotation rows in original order and explicit whole-stream/group capacities. Nonfinite rows remain unassessable. FAIL2 admits no complete result, including any already-written prefix: retain diagnostics, correct the named cause and retry NEW output. SKIP3 skips dependent analysis when exact permitted prerequisites are missing. Never reduce rows/models/references, relax runtime guards or restart live/indeterminate jobs. The entire official GRCh38 annotation archive is checksum-verified; full extraction, resource binding and actual workflow execution remain pending. Preserve its active installation and original archive/parts. Cell Ranger remains excluded; MaxQuant remains pending with runtime skipped.

See [guide](../../cadd-consequence-hierarchy.md), [qualification](../cadd-hierarchy-validation/QUALIFICATION.json) and [handover](../cadd-hierarchy-validation/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current original pbmm2 mapping workflows

250 frozen papers;453 named labels and492 provider definitions;186 scoped families(37 native,149 upstream),1940 reviewed uses and801 pending uses across2741 observations;246 missing labels. pbmm2 adds one scoped upstream family and four source-role reviews, with no duplicate native-family or recovered-observation credit. Full implementation and source-semantic review remain open.

Exact original pbmm21.13.1/1.17.0 INDEX/ALIGN workflows over complete explicit regular-file input roots, source presets/options and native BAM/FASTA/FASTQ/FOFN/XML/JSON inputs. Literal resource locators and identifiers are retained through owned original-path namespaces; every output is captured. Native Java checks complete output BAM CIGAR arithmetic and available identity/concordance tags, with portable verification and whole-input replay. Full109-case controls per edition retain three1.17 legacy expectation failures; all500 native/container BAMs match in record order and all29808 records/tags. No complete newer binary/source closure, private-runner/C++-suite, independent all-tag/reference-fit/index-construction, methylation/variant or whole-paper accuracy claim. P214 TableS5 parameters and unresolved author references/recipes remain separate.

**Warnings and required actions:** Require COMPLETED.json and successful --verify; read version warnings and original process diagnostics. SKIP3 skips analysis until exact permitted prerequisites/capabilities exist: install separately where allowed or keep skipped. FAIL2 admits no result: retain every failure, correct the named source/input/runtime/process/numerical/capacity cause and use NEW paths. Never restart a live or indeterminate job, subset a reference/read population, repair identifiers/alleles, change an original expected result or substitute an edition. Symbolic links are explicitly skipped by this snapshot profile. Cell Ranger remains excluded; MaxQuant is pending with runtime skipped. Full CADD annotation is separately pending and its live transfer must be preserved. No release or literature Pages deployment is requested.

See [guide](../../pbmm2.md), [primary roles](../pbmm2-source-audit/ROLES.json) and [qualification](../pbmm2-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

---

# Current native CADD linear model component

250 frozen papers;453 named labels and492 provider definitions;185 scoped families(37 native,148 upstream),1936 reviewed uses and805 pending uses across2741 observations;247 missing labels. This expands the already counted CADD family with a native linear-model operation and earns zero new family, observation or source-review credit. Full implementation and source-semantic review remain open.

Existing complete CADD1.6 native lookup/preparation/calibration components remain qualified. A new Java library component evaluates both complete original linear models after complete original annotation and feature imputation, preserving float32 scaling and exposing an explicit FP64 accumulation envelope. Both full original annotated examples, all model features, every source annotation row and dense/edge/failure controls are retained; published fields match after unchanged original hierarchy/calibration. This is a model operation, not complete raw-VCF prediction. External model/assembly/order must be bound by the caller; licensed parameters remain private. Full original annotation/reference workflow, other CADD releases, CADD-SV, dbNSFP/VEP author recipes and clinical masks remain separately unqualified. No extra family or review credit is earned.

**Warnings and required actions:** For native linear scoring supply the complete exact original assembly-specific model and feature vector in source order, never inferred zeros or shortened data. Read the model guide and numerical envelope; do not infer a probability or clinical class. Nonfinite data and overflow return no complete prediction; workflows must surface FAIL2. Missing exact permitted prerequisites require SKIP3 and skipped dependent analysis. The full original annotation archive is still downloading; do not run an incomplete raw-VCF workflow, restart live/indeterminate transfers, relax source/runtime guards or reduce models/references/input to pass. Preserve diagnostics and retry NEW output after correcting a named cause. Cell Ranger remains excluded; MaxQuant remains pending with runtime skipped.

See [guide](../../cadd-linear-scoring.md), [qualification](../cadd-linear-validation/QUALIFICATION.json) and [handover](../cadd-linear-validation/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current original SpliceAI prediction workflows

250 frozen papers;453 named labels and492 provider definitions;185 scoped families(37 native,148 upstream),1936 reviewed uses and805 pending uses across2741 observations;247 missing labels. Three genuine SpliceAI applications missed by the original extractor were recovered without changing the paper cohort. SpliceAI adds one scoped upstream family and12 new reviews, and expands one existing review without duplicate credit. Full implementation and semantic review remain open.

Original unmodified SpliceAI1.3 five-model CPU prediction with complete declared GRCh37/GRCh38 FASTA/index and bundled GENCODE24lift37/24 or complete explicit seven-column gene annotations; portable native Java canonical VCF ledgers retain all rows, ALT alleles, duplicate gene contexts, source serialization differences and literal missing/nonfinite/signed-zero values. Both whole original tests and the complete ten-variant published GRCh37 example match unchanged original source; full GRCh38 synthetic controls compare all source fields for masked, unmasked, distance-zero and explicit complete custom annotation cases. Exact private runtime/source/host closure and owned workers are checked, and portable saved verification recomputes every native ledger without external resources or prediction execution. This is one scoped upstream family; native VCF components do not earn duplicate family credit. GENCODE39 BRaVa inputs, VEP plugins, clinical/author masks, transcript reconstruction and whole-paper recipes remain unqualified.

**Warnings and required actions:** Require exact permitted source/models/runtime, complete declared reference/index and annotation, explicit distance/mask, exit0, results_admitted=true and fresh --verify. Read WARNINGS.md, raw VCFs, every count and original worker logs. SKIP3 skips dependent analysis: restore the exact missing permitted prerequisite or keep skipped. FAIL2 admits no complete result: preserve diagnostics, correct the named input/hash/runtime/process/numerical/capacity cause and retry NEW output. No dataset/model/window reduction, edition fallback, chromosome/allele repair, missing-to-zero conversion or inferred clinical mask. Bundled GENCODE24 is not39; two-decimal zeros are not biological absence. Cell Ranger stays excluded and MaxQuant pending with runtime skipped. No release or literature Pages deployment is admitted.

See [guide](../../spliceai-tools.md), [source roles](../spliceai-source-audit/ROLES.json) and [handover](../spliceai-validation/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current native CADD score-component workflows

250 frozen papers;453 named labels and492 provider definitions;184 scoped families(37 native,147 upstream),1924 reviewed uses and814 pending uses across2738 observations;247 missing labels. Four genuine CADD observations missed by the original extractor were recovered from primary results/discussion sections, without changing the paper cohort. CADD adds one scoped native component family and18 new reviews, and expands one existing review without duplicate credit. Full implementation and semantic review remain open.

Native Java CADD1.6 score components: complete SHA256-bound local BGZF/tabix six-column tables, literal per-allele lookup with every hit from the first explicitly matching table, opt-in original VCF2vepVCF representation and its original-variant ledger, and complete declared conversion-table raw-to-PHRED calibration. Full original GRCh37/GRCh38 conversion tables and complete six-variant upstream examples were compared with unchanged original source, alongside full synthetic controls. All original fields, duplicate observations/hits, absent scores and nonfinite states are retained; saved verification recomputes every ledger using captured query candidates without external tables. This is one scoped native component family, not complete CADD prediction. Genome-wide reference intake is active and separately unqualified. Raw-score generation, CADD1.4/1.7, CADD-SV, dbNSFP/VEP integration, clinical cutoffs and whole-paper recipes remain unqualified.

**Warnings and required actions:** Use cadd-tools only with complete explicit permitted source data and exact assembly/version labels. Require exit0, results_admitted=true and fresh --verify; read WARNINGS.md, analysis-status.json and all counts. SKIP3 skips dependent analysis: restore the named exact permitted input/resource or retain skip. FAIL2 admits no complete result: preserve diagnostics, fix the named data/hash/index/schema/capacity cause and retry NEW output. Unmatched, source-omitted or nonfinite alleles remain unassessable; never fill with zero/benign scores, alias contigs, swap alleles, change releases, reduce data to pass or replace CADD-SV with SNV PHRED conversion. Cell Ranger remains excluded; MaxQuant remains pending with runtime skipped. No release or literature Pages deployment is admitted.

See [guide](../../cadd-tools.md), [source roles](../cadd-source-audit/ROLES.json) and [handover](../cadd-validation/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current source-bound VEP105 and native CSQ workflows

250 frozen papers; 453 labels and 492 provider definitions; 183 scoped families (36 native, 147 upstream), 1,906 reviewed uses and 828 pending uses. There are 2,734 observations and 247 missing labels. VEP adds one scoped family and 37 new source reviews, and expands one existing review without duplicate credit. The full implementation and semantic-review goal remains open.

Original Ensembl VEP105.0/API105 on its exact private Linux x86_64 host/runtime closure: complete supplied GTF/GFF or whole original Ensembl105 human GRCh38 indexed cache/primary-assembly FASTA; explicit transcript selection, HGVS, canonical/MANE/SIFT/PolyPhen/frequency/regulatory and local VCF/BED/BigWig options within the closed request. Native Java retains every literal VCF/CSQ field, genotype and variant-allele-gene group, with original API105 consequence facts. GTF/GFF source basenames, all multiple consequences, blank summary assignments and missing impacts remain preserved. Whole resources and complete inputs/results are retained; saved verification recomputes all five native ledgers without Perl or cache deserialization. Native components add no duplicate family credit. The older LOFTEE host profile is unchanged. Other editions, RefSeq/merged caches, arbitrary plugins, author masks/transcript fallbacks and complete paper workflows remain separately unqualified.

**Warnings and required actions:** Use vep-tools with explicit complete inputs and exact permitted original prerequisites, or portable native CSQ extraction. Require exit0, results_admitted=true and a fresh --verify; read WARNINGS.md, analysis-status.json and every original log/warning. SKIP3 skips dependent analysis: restore the named exact permitted prerequisite or retain skip. FAIL2 admits no complete result: preserve diagnostics, correct the named input/REF/integrity/process/capacity cause and retry NEW paths. Do not swap alleles, infer missing ALLELE_NUM/IMPACT, replace versions/caches, reduce data to pass, or treat absent annotation as benign. Cell Ranger stays excluded; MaxQuant stays pending with runtime skipped. No release or literature Pages deployment is admitted.

See [guide](../../vep-tools.md), [source roles](../vep-source-audit/ROLES.json) and [handover](../vep-validation/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current source-bound WGCNA workflows

250 frozen papers; 453 labels and 492 provider definitions; 182 scoped families (36 native,146 upstream), 1,869 reviewed uses and 865 pending uses. There are 2,734 observations and 247 missing labels. This adds one WGCNA family and five source reviews; native components do not earn duplicate family credit. The full implementation and semantic-review goal remains open.

Original R WGCNA1.72-1 on the explicit private R4.2.3 Linux profile: prepared one-block network fitting, module labels/eigengenes, signedKME, adjacency, intramodularConnectivity and rankPvalue including original qvalue calls/errors. Native Java implements the scoped deterministic rankPvalue p-values and source intramodularConnectivity rules. The adapter checks exact versions, 214 files in five core packages and eight original body/formal guards before/after execution. It retains original objects/TOMs/RNG/warnings and complete inputs/results. Native results are recomputed during R-free verification; original R captures receive integrity/intake/structure checks without independent refitting or RDS decoding. The full135-sample/3600-probe original liver control is not an author-paper reproduction. PyWGCNA, hdWGCNA, referenced robust rWGCNA, sample-QC recipes and manual module edits remain distinct.

**Warnings and required actions:** Use wgcna-tools with explicit prepared inputs and exact permitted runtime bindings for original R, or the qualified native operations. Read WARNINGS.md, analysis-status.json, worker/report.json and original console/warnings. Require exit0, results_admitted=true and fresh --verify. SKIP3 skips dependent analysis: restore the named exact permitted prerequisite or retain the skip. FAIL2 admits no complete result: preserve evidence, correct the named data/model/process/integrity/capacity cause and retry NEW paths. Do not infer author arguments/editions, replace qvalue with BH, repair missingness or reduce data to pass. An original qvalue pi0 failure remains a failure. Cell Ranger stays excluded; MaxQuant runtime stays skipped/pending. No whole-paper result, release or literature Pages deployment is admitted.

See [guide](../../wgcna-tools.md), [source roles](../wgcna-source-audit/ROLES.json) and [handover](../wgcna-validation/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current nf-core source-use reviews

250 frozen papers; 453 labels and 492 provider definitions; 181 scoped families (36 native, 145 upstream), 1,864 reviewed uses and 870 pending uses. There are 2,734 observations and 247 missing labels. This checkpoint adds six source reviews and zero tool-family credit. The full 250-paper implementation and semantic-review goal remains open.

Six primary-source nf-core usage reviews span eleven paragraphs and ten workflow branches. Capture mapping, pathogen screening and ancestry eager workflows remain distinct; rnasplice, ChIP, ATAC and Hi-C roles preserve reported versions, defaults, references, thresholds and unreported settings. Downstream statistical/visualization steps are identified separately. Only source facts are admitted by this checkpoint. The nf-core family remains missing for implementation accounting; existing separately qualified components and the original RNA execution trial do not establish every workflow or author recipe.

**Warnings and required actions:** Read each paper-specific scope note. Do not infer unreported editions, substitute the reported ATAQ-SEQ/bwa2/Picard semantics, reconcile source/paper version discrepancies silently, replace raw P with FDR, or turn unassessable screening reads into negatives. Runtime use requires its own exact permitted prerequisites, inputs, source/profile and complete validation. Missing/forbidden prerequisites mean SKIP3: skip dependent analysis and complete permitted setup or retain the skip. Invalid/changed input, numerical/process/capacity failures mean FAIL2: preserve evidence and admit no complete result. Cell Ranger stays excluded; MaxQuant runtimes remain skipped/pending. No whole-paper result, complete nf-core family, release or literature Pages deployment is admitted here.

See [reviewed roles](../nfcore-reviewed-source-audit/ROLES.json) and [handover](../nfcore-source-review/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current original tensorQTL workflows

250 frozen papers; 453 labels and 492 provider definitions; 181 scoped families (36 native, 145 upstream), 1,858 reviewed uses and 876 pending uses. There are 2,734 observations and 247 missing labels. This adds one tensorQTL workflow family and four source reviews. The cited 2022 auxiliary paper adds zero cohort papers. The full implementation and semantic review goal remains open.

Original tensorQTL 1.0.5/1.0.9 prepared-matrix workflows on explicit Python/Torch/R Linux profiles: cis nominal/permutation, grouped conditional discoveries, supplied-table independent mapping, qvalues, trans/interactions and modern original SuSiE hosting. Mapping preserves source float32 arithmetic, version-specific missing/MAF rules, explicit project seeds, original optimizer/model/RNG objects and exact critical source/runtime file guards. CPU and actual CUDA have separate evidence. Failed optimizers, nonconvergence, unexpected nonfinite outputs and original errors admit no complete result; beta_approx=false retains the five source-defined undefined beta fields. R/Python-free saved verification audits integrity, literal intake, journal boundaries and exported structure/bounds without unpickling or statistical refitting. This is a selected software workflow, not an executed author recipe or whole-paper reproduction. The source 1.0.9 dense-trans interaction shape error remains a refused branch; it is never silently rewritten or converted to sparse output.

**Warnings and required actions:** Build current source and use tensorqtl-tools with explicit permitted exact Python/source/R/device bindings; see docs/tensorqtl-tools.md and the synthetic example. Read WARNINGS.md, analysis-status.json and original worker reports/logs; require exit0, results_admitted=true and fresh --verify. SKIP3 skips the dependent analysis: restore the named exact permitted prerequisite or retain the skip. FAIL2 admits no partial result: preserve original inputs/objects/diagnostics, correct the named data/design/numerical/convergence/integrity/process/capacity cause and retry NEW paths. Do not infer author versions, seeds, half-window widths, defaults or CUDA execution; relabel interaction t-tests as likelihood-ratio tests; execute/redistribute unlicensed author programs; repair nonfinite values; or replace tensorQTL-hosted SuSiE with standalone susieR. Original 1.0.9 dense trans interaction fails on the qualified fixture and remains unavailable for admitted results. No release, whole-paper or literature Pages publication is qualified.

See [guide](../../tensorqtl-tools.md) and [qualification/handover](../tensorqtl-validation/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current original SVA factor workflows

250 frozen papers; 453 labels and 492 provider definitions; 180 scoped families (36 native, 144 upstream), 1,854 reviewed uses and 880 pending uses. There are 2,734 observations and 247 missing labels. This adds one SVA factor-workflow family and zero source reviews. The P108 sva provider mention receives no extra ComBat credit. The full 250-paper implementation and semantic review remain open.

Original sva3.46.0 factor-workflow adapter on the explicit private R4.2.3 Linux profile: sva, svaseq and num.sv; IRW/two-step/supervised; explicit or original BE/Leek factor counts; original vfilter ties/repeated filtering, fractional normalized counts and zero-factor shapes. Core package file hashes, original body/formals, RNG states, original RDS, console/warnings and pre/post file fingerprints are retained. R-free verification audits complete saved integrity, literal intake and exported structure/norms/probabilities without refitting. This selected software workflow does not establish a paper recipe, historical-version equivalence or biological reproduction. Generic native Java SVA stays method-overlap. Continuous ComBat, ComBat_seq and longitudinal mixed models remain distinct.

**Warnings and required actions:** Build current source and use sva-tools with explicit permitted Rscript/libraries and the exact licensed source archive; see docs/sva-tools.md. Run the original runtime inside the qualified Linux environment. Windows supports R-free saved verification; a Windows original-R profile is not qualified. Read WARNINGS.md, analysis-status.json, original report/warnings and console logs; require exit0, results_admitted=true and fresh --verify. SKIP3 skips the dependent analysis; restore the named exact permitted prerequisite/profile or retain the skip. FAIL2 admits no partial result: preserve all original inputs/objects/diagnostics, fix the named data/design/numerical/integrity/process/capacity cause and retry NEW paths. Do not infer P176 author package version or complete design, or P185 function/count estimator/seed/outcome. Never execute or redistribute the unlicensed author script. Do not substitute this workflow for P086 count ComBat or P128 longitudinal ComBat. No release, whole-paper or literature Pages publication is qualified.

See [current guide](../../sva-tools.md) and [qualification/handover](../sva346-validation/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current native ComBat revision2

250 frozen papers; 453 labels and 492 provider definitions; 179 scoped families (36 native, 143 upstream), 1,854 reviewed uses and 880 pending uses. There are 2,734 observations and 247 missing labels. The continuous-ComBat addition contributes one total native family. This forward correction adds zero extra families or reviews and gives zero extra credit to its sva provider label. Current revision2 matches16 complete finite R controls and both complete source undefined masks on Windows/Linux. The full implementation goal remains open.

Current native continuous ComBat, sva3.46.0 rules, implementation revision2. Parametric/nonparametric, mean-only, reference-batch and numeric keep-design operations retain signed stopping, global missing-data sample variance, constant/numerically-zero row exclusion, unavailable-variance likelihood sums and complete zero-times-missing batch-product propagation. Every native result file is freshly recomputed from captured literal inputs. Native conditioning/capacity guards and explicit Java encoding of derived R NA/NaN remain disclosed. Counts, longitudinal mixed models, SVA factor estimation, exact author inputs/flags and whole-paper reproduction remain separate/unqualified.

**Warnings and required actions:** Build current source and use combat-native; no R runtime is needed. Require exit0 and analysis-status.json result_admitted=true, inspect WARNINGS.md and freshly --verify into NEW paths. SKIP3 skips missing/forbidden prerequisites or unsupported models; supply/select the named permitted prerequisite/profile and retry NEW paths. FAIL2 admits no partial result; retain failed inputs/raw outputs, fix the named input/order/design, numerical, convergence, integrity, cancellation or capacity cause and retry NEW paths. Supplied NA stays NA; derived R NA/NaN share Java Double.NaN and export as NaN, with the complete source nonfinite mask retained and refused. Do not substitute this model for P086 ComBat_seq or P128 longitudinal ComBat, infer P185 SVA settings, stabilize undefined likelihoods or refresh old seals. Version1 source/qualifications remain historical and have matching retained source/producer contexts.

See [current command](../../combat-native.md) and [qualification and handover](../combat346-revision2-validation/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current native continuous ComBat checkpoint

250 frozen papers; 453 labels and 492 provider definitions; 179 scoped families (36 native, 143 upstream), 1,854 reviewed uses and 880 pending uses. There are 2,734 observations and 247 missing labels. One native continuous-ComBat family replaces a method-overlap classification; there are zero additional source reviews. P108 names ComBat and its sva provider for the same operation, with zero extra namespace credit. Count-based ComBat_seq, longitudinal ComBat, SVA factor procedures and the full implementation goal remain open.

Native Java continuous ComBat following sva3.46.0 rules, with explicit parametric/nonparametric, mean-only, reference-batch and numeric keep-design settings. Original signed stopping, global missing-data sample variance, constant-row handling and direct likelihood underflow are retained. Complete literal inputs, every result file and exact defining code/profile support fresh native recomputation. Conditioning and explicit caller capacities may refuse inputs an R implementation could fit. This is one scoped continuous-ComBat family; ComBat_seq, longitudinal mixed models and surrogate-variable estimation remain separate and unqualified by this profile. Exact author flags/data and whole-paper reproduction are not established.

**Warnings and required actions:** Build current source and use combat-native with declared continuous units. Require exit0 and analysis-status.json result_admitted=true, inspect WARNINGS.md, then freshly --verify into NEW output. SKIP3 skips missing/forbidden prerequisites or unsupported requested models; restore/select the named permitted prerequisite/profile and retry NEW paths. FAIL2 admits no partial result; retain diagnostics and raw undefined output, correct the named input/design, integrity, numerical, convergence, cancellation or capacity cause and retry NEW paths. No R runtime is needed. Do not stabilize undefined likelihoods, reinterpret input units, or substitute this model for P086 ComBat_seq or P128 longitudinal ComBat. P185 does not specify its SVA function/count estimator.

See [native command and complete example](../../combat-native.md) and [qualification](../combat346-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

---

# Current SVA and ComBat source corrections

250 frozen papers; 453 labels and 492 provider definitions; 178 scoped families (35 native, 143 upstream), 1,854 reviewed uses and 880 pending uses. There are 2,734 observations and 247 missing labels. Six SVA/ComBat observations are individually reviewed. P206 is removed as a retrotransposon false positive; the previously missed P086 ComBat_seq spelling is recovered. This correction adds zero implementation credit. The full implementation goal remains open.

**Warnings and required actions:** P086 names ComBat_seq but attributes it to DESeq2 and describes transformed/z-scored inputs. Preserve the discrepancy; obtain actual count inputs and author command before analysis. Do not round, invert or substitute continuous ComBat. P128 needs longitudinal subject-aware harmonization, not ordinary ComBat. P185 does not identify its SVA function/count estimator. Missing/forbidden prerequisites: SKIP3 and skip dependent analysis; supply the named permitted source/runtime/input and retry NEW paths. Changed/invalid evidence or failed analysis: FAIL2, no partial result admitted; fix the named cause and retain failed evidence. No new runtime is installed or analysis admitted by this source audit.

See [source decisions and next implementation work](../sva-combat-source-audit/HANDOVER.md). Earlier checkpoints below are historical.

---

# Current original FlashPCA genetic-PCA checkpoint

250 frozen papers; 453 labels and 492 provider definitions; 178 scoped families (35 native, 143 upstream), 1,848 individually reviewed uses and 886 pending uses. FlashPCA replaces an earlier generic method-overlap label with one original-runtime family; 247 labels remain missing. Four distinct primary roles and cited method families are reviewed. Only P240 explicitly reports2.0; other exact author versions remain unresolved. This is source-build qualification, not a released binary, website deployment or completion of the full goal.

**Warnings and required actions:** Require COMPLETED.json and successful fresh flashpca-tools --verify; inspect WARNINGS.md, input/output audits, original logs and failures. SKIP3: supply or install the named permitted prerequisite, then retry NEW paths; dependent analysis is skipped. FAIL2: fix the named source/runtime/input, numerical, capacity or cancellation cause and retry NEW paths; no partial result admitted. Commands install nothing. Official static downloads crashed on the qualified host; tested unchanged-source builds are separate private runtimes. Native matrix residual checks are not a formal global top-k certificate. Preserve producing JARs, bindings, source, inputs and failed attempts.

See [workflow guide](../../flashpca-tools.md), [all four source roles](../flashpca-source-audit/ROLES.json) and [qualification](../flashpca-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

---

# Current native MatrixEQTL additive checkpoint

250 frozen papers; 453 named labels and 492 provider definitions; 177 scoped families (35 native, 142 upstream), 1,844 individually reviewed uses and 890 pending uses. MatrixEQTL adds one bounded native additive family by replacing an earlier method-overlap label; the missing-label count remains 247. Four primary-paper roles are reviewed without claiming whole-paper reproduction. This is source-build qualification, not a released binary, website deployment or completion of the full goal.

**Warnings and required actions:** Require analysis-status.json result_admitted=true and inspect WARNINGS.md. SKIP3: supply the named permitted prerequisite or allow execution and retry NEW output; dependent work is skipped. FAIL2: fix the named input, integrity, numerical, cancellation or capacity cause and retry NEW output; no partial result admitted. Native analysis needs no R installation. Keep producing JARs, captured inputs and failed attempts. Package BH is not author permutation FDR; stratum populations, counted allele, PEER/PC preparation and block-permutation plans must be explicit.

See [workflow guide](../../matrixeqtl-native.md), [all four source roles](../matrixeqtl-source-audit/ROLES.json) and [qualification](../matrixeqtl-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

---

# Current GraphTyper joint-calling checkpoint

250 papers, 453 named labels, 492 providers and 2,734 observations; 1,840 reviewed / 894 pending uses. 176 scoped families: 34 native +142 upstream. GraphTyper adds one scoped upstream joint-calling family and four reviewed source roles, with no new observations or extra native-family credit. 247 labels remain missing. The full goal remains active.

**Warnings and required actions:** WARNINGS AND REQUIRED ACTION: require COMPLETED.json and exact-producer fresh replay; inspect every original log, warning and native reference/alignment/index/VCF audit. Missing/forbidden prerequisites produce SKIP3 and skip dependent analysis: supply/install where permitted and retry NEW paths. Invalid/changed source, reference, indexes, samples, data or runtime, failed calling/QC, cancellation or capacity exhaustion produce FAIL2 with no complete result. Preserve all attempts and exact producing JARs. Do not repair sample/contig identities, silently reinterpret reported HQ criteria, reconstruct raw quality features from rounded VCF values, or substitute sorted merge for a failing no-sort policy without an explicit choice. The v1.4 internal version and fixed human header lengths remain retained. Cell Ranger stays excluded; MaxQuant stays pending with runtime analyses skipped. Literature HTMLs remain withheld from Pages.

See [workflow guide](../../graphtyper-tools.md), [all four source roles](../graphtyper-source-audit/ROLES.json) and [qualification](../graphtyper-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

---

# Current velocyto counting checkpoint

250 papers, 453 named labels, 492 providers and 2,734 observations; 1,836 reviewed / 898 pending uses. 175 scoped families: 34 native +141 upstream. Velocyto adds one scoped upstream counting family and four reviewed source roles, with no new observations or extra native-family credit. 248 labels remain missing. The full goal remains active.

**Warnings and required actions:** WARNINGS AND REQUIRED ACTION: require completed capture and exact-producer fresh replay; inspect original logs and input/reference/mask/count audits. Missing/forbidden prerequisites produce SKIP3 and skip dependent analysis: supply/install where permitted and retry NEW paths. Invalid/changed data/source/runtime, failed model/QC, cancellation or capacity exhaustion produce FAIL2 with no complete result. Preserve every attempt. Do not drop cells/reads to fit uint16, repair CB/reference identities, patch original peek or repeat parsing, or substitute S+U+A for S+U. Review explicit Counter API uint64 as different integer behavior. Preserve exact JARs and effective runtime roots/symlink targets. Cell Ranger remains excluded; MaxQuant pending with runtime analyses skipped. Literature HTMLs remain withheld from Pages.

See [workflow guide](../../velocyto-tools.md), [all four source roles](../velocyto-source-audit/ROLES.json) and [qualification](../velocyto-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

---

# Current Popcorn workflow checkpoint

250 papers, 453 named labels, 492 providers and 2,734 observations; 1,832 reviewed / 902 pending uses. 174 scoped families: 34 native +140 upstream. Popcorn adds one scoped hybrid upstream family and five reviewed source roles, including one recovered uppercase observation. 249 labels remain missing. The full goal remains active.

**Warnings and required actions:** WARNINGS AND REQUIRED ACTION: inspect original logs, full input/output audits and failure files. Require completed capture plus exact-producer fresh replay. Missing/forbidden prerequisites produce SKIP3 and skip dependent analysis: supply/install only where permitted and retry NEW paths. Invalid/changed data/source/runtime, failed model/QC, cancellation or capacity exhaustion produce FAIL2 with no complete result. Preserve all attempts. Do not clamp rho, repair identifiers, change score M, collapse effect/impact mode or substitute a null-zero test/bootstrap for original null-one/jackknife. Reference compute requires explicit single-chromosome ordered consistent panels. Keep exact JARs and effective runtime roots/symlink targets. Literature HTMLs remain withheld from Pages. RFMix SIS-dependent work remains skipped, Cell Ranger excluded and MaxQuant pending with runtime analyses skipped.

See [workflow guide](../../popcorn-tools.md), [all five source roles](../popcorn-source-audit/ROLES.json) and [qualification](../popcorn-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

---

# Current standalone WASP workflow checkpoint

250 papers, 453 named labels, 492 providers and 2,733 observations; 1,827 reviewed / 906 pending uses. 173 scoped families: 34 native + 139 upstream. WASP adds one scoped original mapping family; 250 labels remain missing. The full goal remains active.

**Warnings and required actions:** WARNINGS AND REQUIRED ACTION: inspect all original logs and input/output audits, require completion plus exact-producer fresh replay, and retain every attempt. Missing/forbidden prerequisites produce SKIP3 and skip dependent analysis; supply/install the named software or input only where permitted and retry NEW paths. Invalid/changed bytes, QC/native disagreement, cancellation or resource exhaustion produce FAIL2 and no complete result. Native BAM audits retain records/maps in JVM memory; declared capacities do not reserve heap or establish whole-genome scale. Source quality/orientation conventions, unordered paired CIGAR comparison and partial-GT masking remain explicit; lossy converter truncation and retained wrong-chromosome matches fail admission. Empty final BAM skips downstream analysis. RFMix SIS-dependent analysis remains SKIPPED; legacy RFMix1.5.4 remains unavailable and v2 is not a substitute. Cell Ranger remains excluded; MaxQuant remains pending with runtime analyses skipped. ConstructASCATFiles/PREASCAT permission remains pending. Literature HTMLs remain withheld from Pages.

See [WASP workflow guide](../../wasp-tools.md), [source roles](../wasp-source-audit/ROLES.json) and [qualification](../wasp-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

---

# Current RFMix workflow checkpoint

250 papers, 453 named labels, 492 providers and 2,733 observations; 1,825 reviewed / 908 pending uses. 172 scoped families: 34 native + 138 upstream. RFMix adds one scoped original-v2 upstream family; 251 labels remain missing. The full goal remains active.

**Warnings and required actions:** SIS-dependent analysis SKIPPED: inspect original logs and output audits; require exact-producer fresh replay before using MSP/FB/Q. P041 reports v1.5.4, whose original runtime remains unavailable/skipped; v2 is not a substitute. Supply a permitted provenance-backed v1.5.4 archive or retain that skip. P142 version remains unreported. P229 reported 0.2 cM windows differ from inspected current 50/5 SNP defaults: declare actual settings and never infer author equivalence. Missing/forbidden prerequisites produce SKIP3; install only where permitted or supply the named input/runtime/helper/index. Invalid/changed data, runtime, producer, model/QC, cancellation or resource exhaustion produce FAIL2 with no complete result; preserve attempts, correct the cause and retry NEW paths. Original upstream academic-use terms apply. Cell Ranger remains excluded; MaxQuant remains pending with runtime analyses skipped. ConstructASCATFiles/PREASCAT code-use permission remains pending. Literature HTMLs remain withheld from Pages.

See [RFMix workflow guide](../../rfmix-tools.md) and [qualification](../rfmix-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

---

# Current supplementary PDF evidence checkpoint

250 papers, 453 named tool labels, 492 providers and 2,733 observations; 1,821 reviewed / 912 pending uses. 171 scoped families remain: 34 native + 137 upstream. ConstructASCATFiles and PREASCAT are now canonical supplement-backed observations; neither receives implementation credit. 252 labels remain missing. The full goal remains active.

**Warnings and required actions:** SKIP3: ConstructASCATFiles/PREASCAT runtime analyses are skipped pending applicable license or permission from their own analysis-code rights holders. Obtain that permission before preparing and validating a private runtime, or retain the skip. Neither was installed, executed or redistributed. A bundled third-party license does not cover the authors' own code. Paper versions are unreported; inspected repository commits are not asserted author versions. The PDF parser reports a cross-reference table correction; original PDF bytes are unchanged, and the diagnostic identities/counts are retained. Raw PDFs/page text remain private. Missing permitted PDF/XML/parser prerequisites skip source validation (exit 3); changed evidence fails (exit 2). Restore the exact source/parser or correct a new reviewed locator in NEW paths; do not refresh old seals. Cell Ranger remains excluded; MaxQuant runtime remains skipped/pending. Literature HTMLs remain withheld from Pages.

See [PDF evidence guide](../SUPPLEMENTARY_PDF_EVIDENCE.md). Earlier status checkpoints below are historical.

---

# Current ASCAT catalog checkpoint

250 papers, 451 primary registry labels, 490 providers and 2,731 observations; 1,819 reviewed / 912 pending uses. 171 scoped families: 34 native + 137 upstream, 174 including three existing adapters; 250 primary labels missing, 13 method overlaps and five validated aliases. This admission adds one ASCAT upstream family and four source reviews, with no new primary paper/observation/provider. Two newly identified supplement tools are cataloged separately pending canonical evidence integration;451 is not a discovery ceiling. The full goal remains open.

Original ASCAT3.2.0/R4.6.2 and ASCAT2.5.2/R4.0.2 matrix workflows; current original alleleCounter4.3.0 HTS/CRAM and targeted20-normal preparation; explicit correction, genotype prediction, separate or weighted joint segmentation, manual states, purity/ploidy fitting, complete per-locus/segment outputs, QC and plots. Both complete original100-sample examples match direct upstream model objects. Eight qualified captures have complete fresh binary/numerical replay. Java audits complete populations and original segment/objective functions; original R code fits models. One scoped upstream family; existing native helpers receive no extra family credit. Historical author recipes, ascatNgs, imported-estimate execution, whole-package equivalence and full-paper reproduction remain unqualified.

**Warnings and required actions:** Require COMPLETED.json, inspect WARNINGS.md, OUTPUT-AUDIT.json, original warnings/logs, complete locus/sample states and plots, then use ascat-tools --verify with NEW scratch, exact producing JAR and unchanged permitted Linux runtime. SKIP3 skips dependent analysis when a prerequisite is unavailable/forbidden; supply it only where permitted or retain the skip. FAIL2 admits no complete result: preserve the attempt, correct the named data/runtime/model/QC/resource/cancellation cause and retry NEW paths. High goodness of fit alone did not establish correct recovery in a retained regular-count synthetic experiment. Targeted qualification retained50,136 original min/max warnings from a directly diagnosed zero-homozygote empty-stretch branch; NA stretch bounds are skipped by original code and all25,068 final states match independent truth. Inspect warnings in each actual run; do not assume the same cause. A legacy GC singleton hit a directly reproduced original-source error; an initial tumor-only experiment had no optimum. These failed/unqualified cases are retained without automatic version/source/data repairs. ConstructASCATFiles/PREASCAT are additional supplement-cataloged tools with runtime SKIP3 pending applicable permission; they are outside the current primary counts. MaxQuant remains skipped/pending; Cell Ranger remains excluded. Raw articles, runtimes, processes and cleanup traces remain private; literature HTMLs remain withheld from Pages. Earlier0.4.1 release downloads predate this source-built command.

See [ASCAT guide](../../ascat-tools.md) and [supplement source audit](../ascat-source-audit-v2/README.md).

---

Earlier checkpoints below are historical.

# Current DiffBind catalog checkpoint

250 papers, 451 labels, 490 provider definitions and 2,731 observations; 1,815 reviewed / 916 pending uses. 170 scoped families (34 native + 136 upstream), 173 including three existing adapters; 251 missing labels, 13 method overlaps and five validated aliases. This admission adds one DiffBind upstream family and three source reviews, expanding the existing P163 review. No paper, observation or provider is added. Native helpers receive no duplicate family credit. The full goal remains open.

Complete BAM/BED consensus counting through original summarizeOverlaps, explicit LIB/RLE/TMM normalization and full/peak library sizes, additive source-factor contrasts with DESeq2 or edgeR, complete reports including source NULL selection, PCA and uniquely labeled correlation heatmaps through original DiffBind 3.24.0 / R 4.6.2. Single-end, paired-end and shared-control workflows are qualified. Java validates complete input BAM/BED populations and projects fitted DESeq2 rows against the full original namespace; upstream code fits and shrinks models. Complete model/count RDS, reports and PNGs are freshly replayed byte-for-byte. One scoped upstream family; native helpers receive no extra family credit. Historical author editions, inferred formulas/defaults, arbitrary R expressions or input RDS, custom GoodpeaksScript, randomized-pair generation, whole-package equivalence and full-paper reproduction remain unqualified.

**Warnings and required actions:** Require COMPLETED.json, read WARNINGS.md and OUTPUT-AUDIT.json and all original source warnings/logs, then run diffbind-tools --verify with NEW scratch, the exact producing JAR and unchanged bound Linux runtime. Missing or forbidden prerequisites give SKIP3 and skip dependent analysis; supply/install exact prerequisites only where permitted, otherwise retain the skip and required action. FAIL2 admits no complete result: preserve the attempt, correct changed/invalid data/runtime, model failure, capacity exhaustion or cancellation and retry NEW paths. External JVM termination may return a signal exit code; interrupted captures remain incomplete. Original NULL selected reports and their warnings are preserved as valid empty selections, separate from failed models. test_fold changes the original hypothesis test AND report filter; it is not a post-hoc view-only cutoff. Repeated report headers remain ordinal columns. MaxQuant runtime stays skipped and MaxQuant/Andromeda/MaxDIA pending; Cell Ranger remains excluded. Raw XML/process/runtime/cleanup evidence stay private; literature HTMLs remain withheld from Pages. Existing 0.4.1 release downloads predate this source-built command.

See [DiffBind guide](../../diffbind-tools.md).

---

Earlier checkpoints below are historical.

# Current Merqury catalog checkpoint

250 papers, 451 labels, 490 provider definitions and 2,731 observations; 1,812 reviewed / 919 pending uses. 169 scoped families (34 native + 135 upstream), 172 including three existing adapters; 252 missing labels, 13 method overlaps and five validated aliases. This admission adds one Merqury upstream family and three source reviews, expanding the existing P164 review. No paper, observation or provider is added. Native helpers receive no duplicate family credit. The full goal remains open.

Complete ordinary k-mer counting, assembly QV/completeness/copy and assembly spectra, per-sequence QV/error tracks, optional defined source false duplication, and parental hap-mer construction through explicitly bound Merqury/Meryl workflows. Original1.1/1.3 controls remain separate from explicitly selected current1.4.1 native-boundary/palette mode. Java checks complete count populations, every position track and source equations; original binary databases are freshly decoded on admission and replay. Legacy1.1 TDF datasets are fully compared with deterministic coverage reconstructed from validated BED/FAI. This is one scoped upstream family with native helpers receiving no extra family credit. Homopolymer compression, full trio phasing, assembler execution, inferred author parameters, whole-package equivalence and full-paper reproduction remain unqualified.

**Warnings and required actions:** Require COMPLETED.json, read WARNINGS.md and OUTPUT-AUDIT.json, and run merqury-tools --verify with a NEW scratch path, the exact producing JAR and unchanged bound Linux runtime. Missing/forbidden prerequisites give SKIP3 and skip dependent analyses; supply/install exact prerequisites only where permitted, otherwise retain the skip. FAIL2 admits no complete result: preserve the attempt, correct the named data/runtime, original-process, capacity, cancellation, undefined-rate or consistency failure and retry NEW paths. Original shell exit0 is insufficient; low-k-mer lookup and plotting failures remain retained. Inf/NaN and source1.1 21-base BED conventions remain explicit. Native first-depth output is not a repaired full ploidy report. No source fallback or source-version/compression inference occurs. MaxQuant runtime stays skipped and MaxQuant/Andromeda/MaxDIA pending; Cell Ranger remains excluded. Raw contexts/process/runtime/cleanup evidence stay private, literature HTMLs remain withheld from Pages, and earlier0.4.1 release downloads predate this source-built command.

See [Merqury guide](../../MERQURY_TOOLS.md).

---

Earlier checkpoints below are historical.

# Current native ALLCools posterior catalog checkpoint

250 papers, 451 labels, 490 provider definitions and 2,731 observations; 1,809 reviewed / 922 pending uses. 168 scoped families (34 native + 134 upstream), 171 including three existing adapters. 253 labels remain missing, 13 method overlaps and five validated aliases. This checkpoint adds one scoped native ALLCools family and zero papers, observations, providers or source reviews. P047/P053 have a prepared posterior subset available; P060/P061 author roles remain pending. The full goal remains open.

Native Java ALLCools 1.0.8 prepared-count posterior fractions and M-value transforms, with complete contiguous float64 feature axes per cell/type, population variance, unmodified moment priors, explicit NumPy/xarray clipping, complete count/prior/output accounting, exact producer capture and portable numerical replay. The xarray branch can replace NaN with the clip value; raw posteriors and replacements remain visible. Near-zero normalized-M divisors have an explicit numerical refusal; no automatic rescaling or fallback occurs. This is one scoped native family. Raw ALLC/Tabix/Zarr IO, tensor/Dask layouts, dataset construction, feature selection, clustering, pseudobulk merging, SeuratIntegration, label transfer, BaseDS and DMS/DMR workflows remain separate. A selected comparison tag does not authenticate an author commit.

**Warnings and required actions:** Inspect WARNINGS.md, OUTPUT-AUDIT.json and outputs/priors.tsv, especially zero coverage, degenerate priors, NaN/Inf values and xarray NaN-to-clip replacements. Require COMPLETED.json and saved verification with the exact producing JAR. FAIL2 admits no complete result: preserve the attempt, correct the named input, dimensions, capacity, cancellation, numeric or consistency problem and retry NEW paths. SKIP3 means the dependent analysis was skipped because a permitted prerequisite is unavailable; supply it where allowed or retain the skip. The native command needs no upstream runtime. Do not repair priors, impute counts or refresh old seals. MaxQuant runtime stays skipped; MaxQuant/Andromeda/MaxDIA remain pending. Cell Ranger remains excluded. Raw evidence stays private; literature reports remain withheld from Pages.

See [ALLCools posterior guide](../ALLCOOLS_POSTERIOR.md).

---

Earlier checkpoints below are historical.

# Current native contact-insulation catalog checkpoint

250 papers, 451 labels, 490 provider definitions and 2,731 observations; 1,809 reviewed / 922 pending uses. 167 scoped families (33 native + 134 upstream), 170 including three existing adapters. 254 labels remain missing, 13 method overlaps and five validated aliases. This checkpoint adds one native insulation family, seven source-role reviews and an expanded existing ALLCools review, with zero new papers, observations or providers. The full goal remains open.

Native Java prepared weighted cis-map insulation and fixed numeric boundary strengths using the shared selected cooltools 0.5.1/0.5.4 numerical behavior. Complete typed bins/pixels, supplied weights, explicit settings, per-region median normalization, global per-window eligibility, source masks/prominence/order, full input/producer capture and portable numerical replay. One scoped native family. Raw Cooler IO/balancing, automatic thresholds, eigenvectors, dots, ALLCools and full author pipelines remain separate. A selected comparison tag does not authenticate an author commit.

**Warnings and required actions:** SKIP3: the dependent analysis was skipped because a named permitted source, executable or installation prerequisite is unavailable. Supply it where permitted, or retain the skip. FAIL2: no complete result was admitted; preserve the attempt, correct the named input, resource, cancellation, arithmetic or consistency problem and retry NEW paths. Read WARNINGS.md and OUTPUT-AUDIT.json and require COMPLETED.json plus saved verification with the exact producing JAR. Native insulation uses >=; P053 reports >0.1 and that strict author rule is not silently substituted. Missing source score/strength markers are counted explicitly. ALLCools remains pending. MaxQuant runtime stays skipped at the user request; MaxQuant/Andromeda/MaxDIA remain pending. Cell Ranger remains excluded. Raw evidence stays private and literature reports remain withheld from Pages.

See [contact-insulation workflow guide](../CONTACT_INSULATION.md).

---

Earlier checkpoint text is historical.

# Current original DIA-NN catalog checkpoint

250 papers, 451 labels, 490 provider definitions and 2,731 observations; 1,802 reviewed / 929 pending uses. 166 scoped families (32 native + 134 upstream), 169 including three existing adapters. 255 labels remain missing, 13 method overlaps and five validated aliases. This checkpoint adds one bounded original DIA-NN upstream family and zero papers, observations, provider definitions or source reviews.

Original separately permitted Linux x86_64 DIA-NN1.8/1.8.1/2.0.2 local library-free protein quantification, with explicit UniProt FASTA, tryptic C/UniMod4 and M/UniMod35 candidates, complete requested raw-run capture, fresh original prediction and raw fitting, original MBR/normalization and separately tested1.8RobustLC, supported full report/matrix/statistics consistency and exact-producer Windows/Linux saved readback. One scoped upstream family. Full execution controls use two complete distinct Bruker TDF runs and a limited1704-record reference; they do not reproduce a historical paper, whole-human database, every format or every DIA-NN mode.

**Warnings and required actions:** SKIP3 skips a dependent analysis when its named permitted input/platform/runtime/install/access prerequisite is unavailable; supply it separately where allowed or retain the skip. FAIL2 admits no complete result for invalid/changed data, process, numerical, resource, cancellation or consistency failure. Keep all attempts and use NEW paths after correction. Read WARNINGS.md, OUTPUT-AUDIT.json and original logs; require COMPLETED.json and successful saved readback with the EXACT producing JAR. Original fragmentless-candidate omissions can include targets and decoys and remain visible. QuantUMS with fewer than six runs retains its optimization limitation; do not duplicate or silently change the cohort. MaxQuant runtime analyses stay skipped at the user request, with MaxQuant/Andromeda/MaxDIA pending. Cell Ranger remains excluded. Raw scientific/process/runtime evidence stays private; literature HTML reports remain withheld from Pages. The full 250-paper goal remains active.

See [DIA-NN workflow guide](../DIA_NN.md).

---

Earlier checkpoint text is historical.

# Current iq and proteomics catalog checkpoint

250 papers, 451 labels, 490 provider definitions and 2,731 observations; 1,802 reviewed/929 pending uses. 165 scoped families (32 native + 133 upstream), 168 including three existing adapters. 256 labels remain missing, 13 method-overlap and five validated aliases. This checkpoint adds one native iq family, four newly named providers, five positive observations and 16 source-role reviews. Andromeda, MaxDIA and MACS iQ View remain missing; DIA-NN/MaxQuant remain missing. No duplicate family credit.

Native Java iq2.3.0 fast_MaxLFQ aggregation of complete prepared normalized-log2 ion tables; source duplicate-cell linear sums, sample-pair medians, connected-component scaling/annotations, convergence and independent residual checks, complete rows/identities and exact-producer Windows/Linux capture/replay. One scoped native family. No raw MS search, FDR filtering, normalization, imputation, streaming iq format, complete iq package or historical paper reproduction is claimed.

**Warnings and required actions:** SKIP3: dependent analysis skipped when the named permitted prerequisite is unavailable; supply it or retain the skip. MaxQuant registration requires identity, CAPTCHA and licence acceptance; no licensed archive was supplied; the user requested skipping runtime analyses while keeping MaxQuant pending. Andromeda/MaxDIA are bundled components of that pending workflow, without additional family credit. DIA-NN raw-search integration remains unqualified despite private executable/library-generation pilots. MACS iQ View is a distinct pending imaging application. FAIL2: no complete result for invalid/changed data, capacity, cancellation, arithmetic, nonconvergence or finalization failures. Read capture warnings/audits and retain every attempt; correct the cause using NEW paths. Native iq requires already-normalized log2 quantities and a source-built JAR. Old releases predate it. Cell Ranger remains excluded, raw evidence/runtimes remain private, literature HTMLs remain withheld from Pages, and the full 250-paper goal stays open.

See [native iq workflow guide](../IQ_MAXLFQ_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current MetaXcan catalog checkpoint

250 papers, 447 labels, 486 provider definitions and 2,726 observations; 1,786 reviewed/940 pending uses. 164 scoped families (31 native + 133 upstream), 167 including three existing adapters; 253 missing and13 method-overlap, with five validated alias labels excluded from extra credit. This checkpoint adds one native summary family, two aliases and two missing PredictDB training observations.

Native Java S-PrediXcan and S-MulTiXcan summary association from complete PredictDB SQLite, GWAS, covariance and explicit joint model-product inputs. Source-compatible float32 GWAS Z, exact/swap alleles, used-SNP variance, explicit key/first-row b38 policy, optional additional statistics and phi calibration, all four explicit joint cutoffs, complete exclusion ledgers and exact-producer numerical replay on Windows/Linux. One scoped native family; PrediXcan and MultiXcan are aliases without extra family credit. No model training, individual prediction/association adapter, unreported author setting inference, complete package equivalence or historical study reproduction is claimed.

PredictDB transcriptome model training remains a separate missing integration. A SQLite reader and generic elastic-net kernel do not implement nested CV, training QC, export or the author workflow. Obtain exact licensed training sources and corrected author inputs before training; selected tutorial license template establishes no grant. Keep P074 literal v7 and unreported editions unresolved.

**Warnings and required actions:** SKIP3: dependent analysis skipped when the named permitted prerequisite is unavailable; supply it where allowed or retain the skip. FAIL2: no complete result for invalid/changed input, numerical, capacity or finalization failure. Read WARNINGS.md, OUTPUT-AUDIT.json and every disposition; preserve attempts and use NEW paths after correcting the cause. The deposited MESA wrapper selects absent SNP_ID and its R trainer fails parsing; neither was patched. Source-build required; old release downloads predate the command. Exact producer JARs and raw evidence stay private. Cell Ranger remains excluded; unfinished literature HTMLs remain withheld from Pages. Full250-paper goal remains open.

See [workflow guide](../METAXCAN_WORKFLOWS.md) and [paper roles](../METAXCAN_PAPER_ROLES.md).

---

Earlier checkpoint text is historical.

# Current GEMMA catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,724 observations; 1,776 reviewed/948 pending uses. 163 scoped families (30 native + 133 upstream), 166 including three existing adapters; 253 missing and 15 method-overlap. This admission adds one GEMMA upstream family and four source-role reviews. Its Java kinship component receives no duplicate native-family credit. The full goal remains unfinished.

Java PLINK hard-call centered/standardized kinship and SNP quality filtering, plus original unmodified GEMMA 0.98.1/0.98.3/0.98.5 Linux x86_64 univariate LMM1 Wald, LMM2 likelihood-ratio, LMM3 score and LMM4 all-tests fitting through gemma-tools. Explicit phenotype, covariates, sample-order sidecars, external kinship, QC, genome declaration and capacities are required. Complete inputs and all sample/SNP/output populations remain captured; exact-producer portable verification works on Windows and Linux. This is one scoped upstream family with a native component receiving no additional family credit. No source-version inference, PanGEMMA fallback, LOCO, multivariate/BSLMM model, phenotype BLUP derivation, imputation, pruning, optimizer convergence certificate, complete package equivalence or full paper reproduction is claimed.

P102 reports 0.98.1, Wald trait GWAS and SV-eQTL, with first-three-PC adjustment in GWAS; its author IBS wording does not identify a -gk flag. P171 reports 0.98.3 and explicitly -gk 2; association modes are unreported. P176 literally reports 0.983 in both method paragraphs: the exact edition remains unresolved and is not silently mapped to 0.98.3. P248 reports 0.98.5 and precomputed BLUP phenotypes with first-three-PC adjustment; this does not establish GEMMA BSLMM/BLUP training. Author input formats and unreported settings remain unqualified.

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED when the exact permitted platform, runtime, installation, download, access or monitoring prerequisite is unavailable. Supply the named exact prerequisite through separate authorized setup, or retain the skip; analysis never installs software. FAIL2: NO COMPLETE RESULT for invalid/changing input/runtime, process/resource, cancellation, nonfinite/degenerate or inconsistent output, or finalization failure. Read WARNINGS.md, FAILURE.json, every QC.jsonl disposition, original logs and process stderr. Preserve all attempts and correct the cause using NEW paths. Original exit0 can accompany nan p-values; constant/covariate-explained phenotypes are refused. Original 0.98.1/0.98.3 score-mode logl_H1 zeros are uncomputed placeholders, not fitted likelihoods; 0.98.5 omits that column. Review lambda boundaries and retained near-zero-eigenvalue warnings. Keep exact producers and private evidence; never refresh historical seals. Earlier 0.4.1 release downloads predate this source-built command. Cell Ranger remains excluded. Unfinished literature HTMLs remain withheld from Pages. Hashes establish integrity, not authenticity or biological accuracy.

See [workflow and source-role guide](../GEMMA_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current CrossMap catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,724 observations; 1,772 reviewed/952 pending uses. 162 scoped families (30 native + 132 upstream), 165 including three existing adapters; 253 missing and 16 method-overlap. This admission adds one CrossMap upstream family and three reviews, refining the existing P242 review without duplicate credit. The full implementation goal remains unfinished.

Original CrossMap 0.5.2/0.6.3 BED, VCF and BigWig coordinate conversion through crossmap-tools, with a separate pinned private Linux CPython3.12.3 runtime. Original sources perform mapping, allele handling and signal merging; Java captures complete inputs and source outcomes, checks every record witness, independently regenerates the target FASTA index/checks mapped REF bases, and reads every raw BigWig interval. Exact-producer saved verification works on Windows and Linux. This is one scoped upstream family; the related native basic chain mapper receives no additional credit. No BAM/GFF/MAF support, unreported author edition/format/flags, author Python3.7 environment, phasing, imputation, downstream QC/statistical workflow or complete paper reproduction is claimed.

P003: BigWig hg19-to-hg38, version0.5.2. P072: GWAS harmonization to hg19, edition/format unreported and Python3.7 reported. P108: typed genotypes to GRCh38, version0.6.3, format unreported; availability of VCF conversion does not establish author VCF use. P242: DHS intervals hg38-to-hg19 with a UCSC chain; subsequent GenomicRanges SNP overlap is separate. The UCSC directory link is a chain-data source, not evidence of UCSC liftOver execution.

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED when the exact permitted platform, interpreter, runtime, Linux helper or named capability is unavailable. Download/private installation is allowed where the environment permits; otherwise retain the skip and supply the named exact prerequisite. FAIL2: NO COMPLETE RESULT for changed/invalid input/runtime, process/capacity, source output or finalization failure. Read WARNINGS.md, FAILURE.json/BRIDGE-FAILURE.json, source stderr and the complete OUTPUT-LEDGER.jsonl. Preserve originals and failed/partial results; correct the cause and use NEW paths. Original indel, BED20, reverse BED12, signal-discard/summation and empty-track limitations remain visible. Keep the exact producer JAR and private runtime/evidence; never refresh historical seals. Released0.4.1 assets predate this source-built command. Cell Ranger remains excluded. The unfinished literature reports remain withheld from Pages.

See [workflow and source-role guide](../CROSSMAP_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current PRSice catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,724 observations; 1,769 reviewed/955 pending uses. 161 scoped families (30 native + 131 upstream), 164 including three existing adapters; 254 missing and 16 method-overlap. This admission adds one PRSice upstream family and four reviews, refining the existing P150 review without duplicate credit. Historical editions and exact paper analyses remain unqualified; the full goal is unfinished.

Original pinned PRSice 2.3.5 (source 9dbf55e3f7f3ede2c1b1b6a334c676163e0cbe34) through the source-built prsice-tools Java adapter: single-Base autosomal diploid SNP-major BED target/reference clumping, cumulative/noncumulative threshold scores, prepared-weight scoring and quantitative/binary association with explicit covariates and permutations. Original haplotype LD clumping and regressions execute upstream; Java independently reconstructs exported hard-call scores by streaming BED rows. Explicit source founder, allele, missingness and standardization conventions remain visible. Fresh VERIFY/REPLAY compute new original results; saved inspection checks captured products without refitting regression. No automatic meta-analysis, fold construction, LD-panel/model selection, posterior-weight estimation, held-out accuracy, historical patch equivalence, source convergence certificate or original paper reanalysis.

P076 keeps LD-panel selection and GWAS/meta-analysis separate. P115 keeps tenfold GWAS regeneration and external INFO>0.9/MAF>0.05 eligibility explicit: original CLI minimum filters are inclusive, so strict inequalities require explicit preselection. P128 distinguishes ancestry-specific C&T from scoring posterior weights; the prose without clumping parameters does not establish exact historical flags. P147 keeps target/nontarget cross-validation and pleiotropy evaluation separate. P150 is an additional comparison with unresolved supplement-level choices, not the main PRS-CS workflow. Literal generic major-version contexts and null raw fields are retained; no paper is assigned patch2.3.5 merely because that runtime is available.

**Warnings and required actions:** SKIP3: dependent analysis skipped when the exact permitted runtime, producer, input or qualified capability is unavailable. Install/stage only where allowed; if installation or execution is forbidden, retain the skip. FAIL2: no complete result. Preserve partial/original/nonfinite output, inspect FAILURE.md, WARNINGS.md, scientific-audit.json, sample/variant ledgers and original logs, correct the named cause and retry NEW output. REFERENCE frequencies are unavailable with inactive original reference QC (MAF 0 / missingness 1): the source skips its reference-count cache and can fall back to target counts. The adapter skips rather than silently changing the requested panel or QC. Quantitative -9 is observed. Original standardization can include rows excluded from fitted complete cases; control standardization can include unknown outcomes. Read sample ledgers and explicit policies. Original GLM convergence is not exposed; finite fields are not a convergence certificate. Exact producer JARs and immutable source contexts must be retained; never refresh old hashes. Current release 0.4.1 assets lack this source-built adapter. Keep genotype/phenotype captures and raw traces private. Cell Ranger remains excluded.

See [workflow and source-role guide](../PRSICE_CATALOG_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current GenomicSEM catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,724 observations; 1,765 reviewed/959 pending uses. 160 scoped families (30 native + 130 upstream), 163 including three existing adapters; 254 missing and 17 method-overlap. This admission adds one GenomicSEM upstream family and five source reviews. Exact historical editions and whole-paper analyses remain unqualified; the full goal is unfinished.

Original pinned GenomicSEM preparation and prepared fitting through source-built genomicsem-prep and genomicsem-tools Java adapters: munge, full multivariate ldsc, sumstats, read_fusion, s_ldsc, enrich, commonfactor, usermodel, commonfactorGWAS and userGWAS including TWAS mode. Revision da95d431a4709693d07eae55e172ade55526948b (DESCRIPTION 0.0.5, README 0.0.5c), private Windows x86_64 R4.6.1/Matrix1.7-5/lavaan0.6-19 and independently pinned optional Rmpfr/GMP. One multivariate call supplies complete joint V; original source transformations, typed fields, warnings and unavailable values remain retained. Fresh VERIFY/REPLAY recompute original calls; saved inspection reads typed exports and never decodes opaque RDS or independently refits the optimizer. No historical paper-edition equivalence, full package/optimizer/convergence certification, original paper reanalysis or whole-paper/biological qualification.

P035 reports literal 0.5.0, not current DESCRIPTION 0.0.5; EFA is separately stats::factanal, and manuscript GC wording does not establish exact historical arguments. P125 describes paired-subtype conditional regressions rather than a generic single-factor fit. P131 preserves 0.0.5 contexts for higher-order models/TSEM without borrowing FUSION or ACAT versions. P140: 0.0.3f/R4.3.2 Cholesky subtraction is not replaced by current source and is distinct from PCA-based GWAS. P150: 0.0.5 parallel-analysis wording does not establish use of the newer paLDSC API. Raw near-name versions stay null for the first four observations and0.0.5 for P150. Historical settings and separate methods remain explicit in each role.

**Warnings and required actions:** SKIP3: dependent analysis skipped when an exact permitted runtime, input, add-on or qualified edition is unavailable. Install/stage dependencies only by a method allowed in your environment; if installation is forbidden, retain the skip. FAIL2: no complete admitted result. Preserve partial/original/nonfinite output, read FAILURE.md, WARNINGS.md, scientific-audit.json, row/annotation status tables and original logs; resolve the named cause and retry NEW output. Never silently replace a historical edition with current software or a native overlap, infer study ancestry/build/prevalences, repair identifiers, clip source endpoints or assemble full joint V from pairwise fits. Original enrichment P values are one-sided upper tails for enrichment above1. Original import/build warnings remain visible; pinned Rmpfr/GMP BuiltR4.6.2 arithmetic is narrowly checked under unchanged R4.6.1. Exact producer JARs and original source contexts must be retained; never refresh old hashes. Current release assets lack this source-built workflow. Cell Ranger remains excluded.

See [workflow and source-role guide](../GENOMICSEM_CATALOG_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current FastQTL catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,724 observations; 1,760 reviewed/964 pending uses. 159 scoped families (30 native + 129 upstream), 162 including three existing adapters; 254 missing and 18 method-overlap. This admission adds one bounded FastQTL upstream family and five source reviews. Historical 2.165 and complete paper analyses remain unqualified; the full goal is unfinished.

Prepared nominal and fixed/adaptive permutation passes through the source-built Java fastqtl-tools adapter to pinned Ubuntu 2.184+v7+dfsg-4build3 (v2.184_gtex), including its declared distribution patches. Linux x86_64/WSL execution; one-chromosome biallelic-SNV BGZF VCF/BED with paired TBI checks, exact sample-ID sets and optional finite numeric covariates. Original DS-before-GT selection, float arithmetic, mean imputation, normal transformation, covariate correction, rounded-dosage MAF, empirical and beta-adjusted P values remain upstream. Fresh original VERIFY/REPLAY and read-only derived-audit inspection are separate. No historical 2.165 equivalence, indel/SV/multiallelic support, automatic preprocessing/PEER/TSS/peak-center construction, FDR/q-values, conditional mapping, whole-tool/paper or biological qualification.

Five roles preserve raw near-name versions (all unreported). P019 selects the yield closest to 95% of maximum, not a first-above-threshold rule; ties and yield unit remain unresolved. P157 reports 2.165 in Code availability, repeated in Associated Data; Ubuntu 2.184/GTEx is not substituted. P170 mapping Q<0.05 differs from profile prioritization Q<0.10; nominal-Q wording remains literal. P187 uses distinct peak-center and TSS windows, covariates and BH adjustment of beta P values. P212 reuses public islet results without establishing a new local FastQTL run; APEX conditional analyses concern other tissues.

**Warnings and required actions:** SKIP3: dependent analysis skipped when its exact required edition, permitted runtime, original prepared inputs or qualified capability is unavailable. Install/stage the pinned Linux/WSL runtime only by an allowed method; if installation is prohibited, keep the analysis skipped. Exact 2.165 remains unqualified. FAIL2: no complete result; preserve raw/partial/nonfinite/failed output, fix the named cause and retry NEW output. Read WARNINGS.md, FAILURE.md, result-audit.tsv and scientific-audit.json. Do not repair IDs, replace beta P with FDR, infer coordinates or double-correct residualized phenotypes. Printed nonfinite statistics remain unadmitted; no-cis rows mean no result. Keep exact historical producer JARs and physical source contexts; never refresh old hashes. Current release assets lack this source workflow. Cell Ranger remains excluded.

See [workflow and source-role guide](../FASTQTL_CATALOG_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current cytometry catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,724 observations; 1,755 reviewed/969 pending uses. 158 scoped families (30 native + 128 upstream), 161 including three existing adapters; 254 missing and 19 method-overlap. One bounded native FlowJo family and 41 new reviews are admitted; three prior cytometry reviews are enriched. FACSDiva remains missing. The full goal is unfinished.

Native Java flowjo-tools GATE for FlowJo 10.x workspace format 20.0 with the explicit FlowKit 1.3.2 interpretation: complete sample-local gate memberships/counts, captured FCS/WSP and explicit biex tables; SUMMARIZE adds complete unweighted unbinned amplifier or saved-WSP-compensated measurement summaries with explicit R type-7 quantiles. Fresh memberships and saved-count metadata are checked. Exact producer replay and integrity-only verification are separate. No vendor runtime is installed or required. Saved vendor-count differences remain visible. No vendor-binned statistics/off-scale Robust SD equivalence, FlowJo 9, acquisition/sorting, cell-cycle fits, clustering plugins, image-event import, vendor figures, inferred MFI definition, whole-tool/paper or biological qualification.

FACSDiva source roles are reviewed; its instrument acquisition/sorting and unresolved jointly attributed analysis are not implemented. Offline native FCS/workspace computation is a separate capability and does not replace the instrument software. No native/upstream integration credit is assigned to FACSDiva.

Forty-four roles cover 27 FlowJo and 17 FACSDiva paper/tool pairs. P032/P084 intensity statistics remain distinct from unbinned summaries; P084 vendor binning/off-scale rules are unresolved. P051 FlowSOM, UMAP and ClusterExplorer plugins/image-event import remain gaps. P121 reports FlowJo 9; P122 Dean-Jett-Fox and P228 Watson Pragmatic fits are not gate counts. P031/P052 jointly attribute analysis without a package-specific split. P119 retains FlowJo 10 OR FCS Express 7. P082 FACSDiva is a software-only declaration; P064 literal FACSDiva 8.02 remains unchanged. Reported versions are source summaries; raw near-name captures remain unmodified. No paper cohort or original vendor analysis is reproduced.

**Warnings and required actions:** SKIP3: skip the dependent paper analysis when original permitted FCS/WSP, explicit calibration/measurement settings or a required supported method are unavailable. Supply exact inputs/settings or implement/qualify the missing model/plugin; do not substitute native unbinned statistics for vendor-binned results or FlowJo 10 for version 9. FACSDiva acquisition/sorting remains unavailable here. FAIL2: no complete result; retain original/partial/failed evidence, fix the named integrity, numerical, capacity or saved-count cause and retry NEW output. Define MFI and measurement domain explicitly. Keep null/undefined statuses, all source events and numerical discrepancies; no clipping, zero snapping or nonpositive-event removal. Read WARNINGS.md and analysis.json. Preserve exact producer JARs and historical evidence. Cell Ranger remains excluded.

See [workflow and source-role guide](../CYTOMETRY_CATALOG_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current IMPUTE catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,724 positive observations; 1,714 reviewed/1,010 pending uses. There are 157 scoped families (29 native + 128 upstream), 160 including three existing adapters; 255 missing and 19 method-overlap. This admission adds one bounded IMPUTE2 upstream profile, seven source reviews and a missed P116 software-use declaration. IMPUTE4/5 and unresolved historical-paper analyses remain pending; the full goal is unfinished.

Pinned original IMPUTE2 v2.3.2 private unmodified academic Linux x86_64 runtime through the source-built Java impute-tools adapter. Four prepared autosomal-diploid Oxford-format operations: PREPHASE, IMPUTE_GENOTYPES, IMPUTE_PREPHASED and MERGE_REFERENCE; the Java merge output is also tested as a subsequent imputation input. Actual RUN, fresh original VERIFY/REPLAY and saved-closure inspection are qualified. Native Java captures literal inputs, audits source fields and provides explicitly conditional unit-mass/zero-censor probability bounds. Source GEN values, missing codes, INFO, warnings and undefined fields remain unchanged. No native imputation estimator, BGEN conversion, automatic reference/QC/identity/strand selection, chromosome X/PAR, other ploidy, IMPUTE2 v2.3.1, IMPUTE4/5, exact historical flags, whole-tool/paper, biological or authentication qualification.

Seven roles are reviewed without assigning unspecified commands. P076/P084 report IMPUTE2 with unknown minor editions. P084 source MAC>100 removal and the Minimac r2 label remain literal, not repaired or relabeled. P116 explicitly declares IMPUTE2 v2.3.1 software use in Code Availability, but no local operation is established. P136 reports v2.3.2 for autosomal reference merging and separate ToMMo imputation; X merging uses BEAGLE4.1 and BGEN conversion is separate. P140 explicitly reports IMPUTE4.1.2_r300.3 in primary context, while its raw near-name extraction stays null. P149 contains an HMM analogy and a separate v2.3.1 software declaration, not an identified IMPUTE2 call. P180 uses IMPUTE5 in a masked Armenian-genome comparison, not v2.3.2. Unknown or unavailable exact editions and unresolved local operations remain skipped/pending, without version substitution.

**Warnings and required actions:** SKIP3: skip the dependent paper analysis if its permitted exact edition, prepared inputs, references, identity/ploidy/strand review or complete producer are unavailable. The available v2.3.2 profile does not execute v2.3.1, IMPUTE4 or IMPUTE5. Source declaration review does not establish local execution. FAIL2: no complete result; preserve raw/partial/failed/superseded evidence, correct the named cause and retry NEW output. Read WARNINGS.md, OUTCOME-WARNINGS.md, scientific-audit.json and unreportable-genotypes.tsv. Conditional bounds require independently justified unit mass and quantization; GEN tokens do not establish those premises. No wrapper normalization or repair, INFO/Rsq substitution, allele1-to-genome-ALT assumption or inferred participant IDs. Keep accepted original runtime and raw vendor traces private. On Windows use Linux Java in WSL. Keep exact historical producer JARs; do not refresh saved hashes. Cell Ranger remains excluded.

See [workflow guide](../IMPUTE_CATALOG_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current SCENIC+ catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,723 positive observations; 1,707 reviewed/1,016 pending uses. There are 156 scoped families (29 native + 127 upstream), 159 including three existing adapters; 256 missing and 19 method-overlap. This admission adds one bounded upstream family, five new source reviews and the missed P153 observation, and expands the existing P061 review. Six roles are covered. The full goal remains unfinished.

Pinned original SCENIC+ v1.0a2 private, unmodified internal-academic Linux Python runtime; source-built Java scenicplus-tools adapter. Four explicit profiles support unpaired same-label random metacells, prepared cisTarget/DEM and cistromes, region-to-gene GBM/correlation, and prepared TF2G/R2G/eGRN/activity inference. Actual main-command RUN, fresh VERIFY, REPLAY and metadata-only inspection are tested. Inputs, references, normalization and search-space candidates are explicit. Original nonfinite values, warnings, omitted statistics and source failures remain visible. Paired preparation, annotation/search-space generation and genome scanning are outside these profiles. No whole-tool, historical/unknown-edition, author-environment, whole-paper, biological, authenticity or OS-containment qualification.

Six roles are reviewed individually. P008 uses random same-label unpaired metacells and a reported 150 kb window. P021 compares published eRegulons, with no local SCENIC+ fit established. P047 uses TF annotations and motif-cluster resources; P047/P061 ClusterBuster scanning remains SKIP3. P061 also uses cisTarget NES > 3 and leading-edge assignment. P094 uses externally prepared SEACells metacells (target 75 cells, 15 initial eigenvalues), not random metacells, with a 2 Mbp upstream/downstream search space. P153 is a benchmark with pinned author R2G calls; author analysis v1.2 is not a SCENIC+ edition. Both 1 Mbp/150 kb author branches remain distinct. SCENIC+ editions and author seeds remain unreported. Source-role review is distinct from successful reproduction of each paper analysis.

**Warnings and required actions:** SKIP3: dependent analysis skipped. Supply/install the named permitted exact runtime, input/reference and producer JAR, or retain the skip. ClusterBuster scanning needs confirmed permission for its exact runtime; prepared motif enrichment is a separate supported operation. Exact author-edition reproduction remains skipped where edition/settings/inputs are unavailable. FAIL2: no complete result. Preserve raw, partial, failed and undefined evidence, fix the named cause and retry NEW output. Read analysis-status.json, WARNINGS.md, source-warnings.json and field ledgers; require full VERIFY for fresh scientific comparison. Keep NaN/Inf and eligibility flags. Original masked-array/empty-cistrome failures remain failures; unbalanced DEM may ignore a cap, so inspect actual counts. Keep the accepted unmodified academic runtime, trusted objects and source-bearing traces private; check permission before transfers or WSL exports. Use exact producer JARs for old captures; do not refresh historical hashes. Cell Ranger remains excluded.

See [workflow guide](../SCENICPLUS_CATALOG_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current SCENIC catalog checkpoint

250 papers,446 labels,485 provider definitions and2,722 positive observations;1,702 reviewed/1,020 pending uses. There are155 scoped families (29 native +126 upstream),158 including three existing adapters;257 missing and19 method-overlap. One upstream SCENIC family is added; its native AUCell component receives no separate family credit. The full goal remains unfinished.

Pinned pySCENIC0.12.1/Arboreto0.1.6/ctxcore0.2.0 Linux x86_64 Python3.10.22 upstream adapter plus native Java AUCell. Global scenic-tools RUN, full original GRN/CTX and native activity recomputation VERIFY, actual REPLAY and metadata-only inspection. Prepared literal matrices, explicit TFs/motif rankings/annotations, separate fitting/activity populations, original GRNBoost2 or GENIE3, complete target/module task ledgers and bounded batched cell scoring. No automatic sampling, normalization, filtering, ID repair or reference selection. Only activity fields flagged eligible are numerically admitted; explicit empty/unreportable policies do not repair undefined fields. No earlier-edition equivalence, author environment, whole-tool/paper/biological reproduction, authenticity or OS containment is established.

Five RNA-only roles are individually reviewed. P058 uses raw Seurat counts, mouse resources and NES2.5/min_genes10; its edition is unreported. P070 reports0.10.3: exact historical analysis is SKIP3 under the available0.12.1 profile; do not substitute editions. P100 reports0.12.1,5percent per-broad-cell-type fitting downsampling, dropout masking and v9/mc9nr promoter resources. P145 reports0.12.1 with20,000 normalized/log-transformed fitting nuclei, full-dataset activity and distinct v10 resources. P225 is an orthogonal comparator with unreported edition/options. Preserve unknown raw near-name editions, unreported seeds and missing exact resource bytes. Downstream scaling, RSS, Wilcoxon, motif-assignment harmonization and visualization are separate. SCENIC+ and missed P153 remain pending.

**Warnings and required actions:** SKIP3: dependent analysis skipped. Supply/install the named permitted exact Linux runtime, matching inputs and exact producer JAR; otherwise retain the skip. P070 historical0.10.3 is unsupported by this profile. FAIL2: no complete result. Preserve raw/partial/failed/undefined evidence, correct the stated input, source, numerical, resource, deadline or integrity cause and retry NEW output. Read WARNINGS.md, analysis-status.json, every task ledger and per-field eligibility. Require full VERIFY for fresh scientific recomputation; inspect checks metadata only. Never replace NA/NaN/Inf, repair IDs or refresh historical hashes. Cell Ranger remains excluded. Privately transfer required runtimes, exact JARs and original evidence.

See [workflow guide](../SCENIC_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current smartpca catalog checkpoint

250 papers,446 labels,485 provider definitions and2,722 positive observations;1,697 reviewed/1,025 pending uses. There are154 scoped families (29 native +125 upstream),157 including three existing adapters;258 missing,19 method-overlap and three aliases without extra family credit. The full250-paper implementation and semantic-review goal remains unfinished.

Native Java source-specific EIG7.2.1 smartpca program16000 PCA/outlier/perturbation-shrinkage and population FST/inbreeding profiles, commit4f7e9f0bf7c85f45ad27d895e1dd7d28a86ec3d1. Global smartpca-tools RUN, complete scientific recomputation VERIFY and actual child REPLAY. Prepared strict EIGENSTRAT text, explicit population selection, bounded resources and exact producer/source binding. Source marker/pair contributions, global block weights, position-unit inference and weighted jackknife are retained. Negative finite FST is not clamped. Undefined/one-block ordinary diagnostics retain false field eligibility; original inbreeding with at most one block is refused. No original EIGENSOFT installation is needed for native analysis. No whole upstream package, author environment, historical-version equivalence, whole-paper/biological reproduction, authenticity or OS-containment claim.

Six individual paper roles are reviewed. P019 MVP EIGENSOFTv6 is separate from ROSMAP reference projection with unreported edition. P041 reports7.2.1; P045/P071 editions remain unreported. P045 r2thresh0.7 does not establish killr2. P071 Eurasian/East Asian reference panels stay distinct. P180 PCA7.2.0, its100,000-SNP cutoff and LSQ/outlier settings are separate from its fstonly call whose edition/defaults/uncertainty are not restated. P229 program13050 is not a package edition or qualified program16000. Available native7.2.1 does not replace paper-reported or unreported versions. LD pruning, imputation, ancestry masking and other packages remain separate.

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED. Supply/install the named permitted input, Java17+ or exact complete producer JAR; otherwise retain the skip. FAIL2: NO COMPLETE RESULT. Keep raw/partial/failed/undefined/superseded evidence, fix the named input/numerical/resource/deadline/integrity cause and retry NEW output. Read WARNINGS.md, analysis-status.json and per-field flags; require completion and passing VERIFY. Never repair IDs, replace NA/NaN/Inf, clamp negative FST or refresh historical hashes. Explicit diagnostic retention does not grant scientific eligibility. Retain the original one-block inbreeding abort/checker failure and the corrected final qualification separately. Native analysis requires no R/Python/EIGENSOFT runtime. Cell Ranger remains excluded. Private runtimes/JARs/full evidence require private transfer; restricted histories remain local.

See [current workflow guide](../SMARTPCA_TOOLS.md).

---

Earlier checkpoint text is historical.

# Current MR-PRESSO catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,722 positive observations; 1,691 reviewed/1,031 pending uses. There are 153 scoped families (28 native +125 upstream), 156 including three existing adapters; 258 missing, 20 method-overlap and three aliases without extra family credit. The full250-paper implementation and semantic-review goal remains unfinished.

Native Java MRPRESSO1.0 original-profile global/outlier/distortion and conditional corrected estimates through mrpresso-tools RUN, full native-recomputation VERIFY and actual REPLAY. Pinned source commit 3e3c92d7eda6dce0d1d66077373ec0f7ff4f7e87; explicit R-compatible MT/Inversion and Rounding/Rejection streams. Prepared one-outcome/one-or-more-exposure associations, finite full-rank profile and bounded resources. Original probability bounds, multivariable recycling, exact IDs/complete-case mappings and typed undefined fields remain. Invalid/perfect-fit inference and original distortion values above1 are retained without clamping and not admitted. The older analytic/multiple-outcome PRESSO-style methods remain separate. R is not a native runtime prerequisite. No whole upstream package/paper, author environment, biological calibration, data authentication or OS containment claim.

Six individual source roles are reviewed; editions, seeds and simulation counts remain unreported. P105 outlier correction is separate from weak-instrument filtering; P125 sensitivity is separate from SIMEX/Egger. P135 uses multiple height/BMI exposures with one fracture outcome, not the older multiple-outcome diagnostic. P150 conditional method reporting, its325-outcome Bonferroni correction and decision tree remain separate. P189 nonsignificant global tests do not prove absence of pleiotropy or causality; corrected NA is conditional. P224 is a comparator to primary MR-RAPS analyses. P177 only recommends the method; execution is not established.

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED. Provide/install the named permitted input, Java17+ and exact complete producer JAR; otherwise retain the skip. FAIL2: NO COMPLETE RESULT. Keep original/raw/partial/failed/undefined/superseded evidence, fix the named input/numerical/resource/deadline/integrity cause and retry NEW output. Require completion and passing VERIFY; read WARNINGS.md, analysis-status.json and per-field admission. Do not repair IDs, replace NA/NaN/Inf, clamp original probabilities above1, add Monte Carlo pseudocounts or replace source upper bounds by zero. Explicit diagnostic retention does not make invalid fields valid inference. Use the qualified af72b8cc... producer; the7b9bedea... tiny-unit verifier,0e44e460... perfect-fit guard and 86bcb46c... missing-marker classification failures remain retained. Cell Ranger remains excluded. Private runtimes/JARs/full evidence need separate transfer; previously rejected historical exports remain local.

See [current workflow guide](../MRPRESSO_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current Squidpy catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,722 positive observations; 1,685 reviewed/1,037 pending uses. There are 152 scoped families (27 native+125 upstream), 155 including three existing adapters; 258 missing, 21 method-overlap and three aliases without extra family credit. The complete 250-paper implementation/semantic-review objective remains unfinished.

Original Squidpy1.1.2/1.2.2/1.8.4 Linux CPU spatial-neighbor, weighted supplied-graph autocorrelation, local-pair ligand-receptor and source-available Nanostring workflows through squidpy-tools RUN/VERIFY/REPLAY. Typed original exports, H5AD transport where applicable, source/dependency/input fingerprints, explicit undefined/tainted-probability admission and safe observed-process ownership are retained. Windows21/25 support packaged component tests and offline verification; original Python fits are Linux tests. Supplementary native Java weighted-CSR Moran/Geary remains separately qualified. No silent native fallback, whole upstream package/paper reproduction, author full environment reconstruction, biological calibration, opaque-H5AD interpretation by saved readers, host authentication or OS RAM/job-containment claim.

Six source uses are reviewed with explicit unknown caller/edition boundaries. P008 does not identify an exact function. P009 broader provenance reports1.1.2/Python3.8.13 while its near-name extraction remains unknown; compatible3.8.20 tests do not establish the reported full environment. P010 needs the intended captured interaction snapshot. P024 requires per-sample30-neighbor inputs. P094 uses1.2.2 Moran statistics; its custom ranking is separate. P161 radius units and FOV/sample boundaries must be supplied; read.nanostring is a validated available interface, not an established historical caller. Unreported settings remain unreported; custom GNN/image/temporal/ranking methods are separate.

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED. Provide/install the exact named permitted local runtime/input, or retain the skip when unavailable or prohibited. FAIL2: NO COMPLETE RESULT. Keep original/raw/partial/failed/undefined/superseded evidence, correct the stated cause and retry NEW output. Read WARNINGS.md, analysis-status.json and per-row admission; require completion and successful VERIFY. Preserve IDs, source editions/options, NA/NaN/Inf and zero probabilities. Historical development float32 MatrixMarket exports containing NUL bytes are invalidated for transport qualification and retained unchanged; never strip padding or use them as qualified results. Use the corrected producer. Cell Ranger remains excluded. Transfer private runtimes/JARs/full evidence separately; historical sensitive exports stay withheld. Use current birth-checked process ownership; never stop unrelated processes.

See [workflow guide](../SQUIDPY_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current FUSION catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,722 positive paper-tool observations; 1,679 reviewed uses and 1,043 pending. There are 151 scoped families (27 native +124 upstream), 154 including three existing adapters; 258 missing, 22 method-overlap and three aliases without extra family credit. One false-positive cohort observation is retained separately. The full 250-paper implementation and semantic-completeness objective remains unfinished.

Original FUSION TRAIN/ASSOCIATE/POSTPROCESS through fusion-tools RUN, saved offline VERIFY and real REPLAY. Pinned revision9346c1222bffbb34499fa7a8e23c1b701b55cb05 with exact original scripts/license, declared R/package/tool versions, original inputs/exports, raw source TWAS.P and exact formatted main/MHC reconstruction. Training, prepared-weight TWAS, fixed-ridge missing-Z imputation, COLOC/SuSiE colocalization, permutation, conditional/omnibus/correlation/LDSC postprocessing, reports and original plots are scoped by recorded cases. Windows21/25 association, Linux21 association/training, Windows21 postprocessing/plots. Native prepared-model Java association is also available. Current runtime is not an established historical paper edition; no independent training refit, complete upstream-tool or paper reproduction, biological calibration, opaque-RDS interpretation by the offline reader, host attestation or OS memory-containment claim.

Six positive software-analysis/comparator reviews; P212 is removed from positive uses and retained in the exclusion audit as a FUSION study-cohort homonym. P108 is retained as a FUSION-labelled method-baseline description, not added as an original-software use: its archived v1.0.0 manuscript scripts import isoTWAS and call univariate elastic-net/BLUP/SuSiE functions. Original FUSION command execution is unestablished. P183 includes prediction training and association for lncRNAs/PCGs, explicitly not circRNAs. P131 includes FUSION colocalization; Genomic SEM0.0.5 is a separate package. P181 coloc follow-up is separately named; P238 distinguishes shared algorithm from its LeafCutter/FUSION comparator. Unreported editions/options stay unknown; no paper runtime is inferred from current availability.

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED. Supply the exact named permitted input, R/package or tool edition, installing privately where allowed; otherwise retain the skip and explain the missing prerequisite and remedy. FAIL2: NO COMPLETE RESULT. Preserve original/raw/partial/failed/null/superseded evidence, correct the stated input/protocol/numeric/resource/time/process cause and retry NEW output. Read WARNINGS.md and require a valid COMPLETED.json and successful VERIFY. Preserve IDs, NA/NaN/Inf, zero p-values, source thresholds and stochastic differences. GEMMA output routing, modern-GCTA startup and differing replay admission require explicit recorded opt-in. Original compact plots can have overlapping labels. Use current birth-checked worker ownership; pre-fix worker producers remain unsafe. Transfer private runtimes/JARs/full evidence separately; historical sensitive branch exports remain withheld. Cell Ranger remains excluded. Hashes give integrity, not authenticated provenance.

See [workflow guide](../FUSION_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current g:Profiler catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2,723 observations; 1,673 reviewed uses and 1,050 pending. There are 150 scoped families (27 native + 123 upstream), 153 including three existing adapters; 258 missing, 23 method-overlap and three aliases without extra credit. The full 250-paper implementation objective remains unfinished.

Original g:GOSt service through gprofiler-tools RUN, offline VERIFY and offline REPLAY: explicit ranked/unranked, named/combined, over/under-representation, custom backgrounds, correction and GO driver settings. Exact full-build/organism metadata preflight precedes gene submission. Original requests, responses, mapping/normalization, absence sentinels and errors are retained; complete closed-inventory admission and response-derived reports are checked. Statistics/mapping/highlighting execute upstream. Windows Java21 original-service controls; Linux Java21 saved verification/replay. Reference service e114_eg62_p19_9dc92ac8 is not substituted for paper editions. No original R-client plotting, complete package/paper reproduction, independent refit or biological calibration.

Seven new source reviews, no changed prior review or observation identities. P052 reports e111_eg58_p18_30541362, but the inspected archive returns e111_eg58_p18_28c0ce60: retain SKIP3 for that exact historical build. Preserve its unusual protein-filter wording. P088 uses Ensembl110 background, separately from FUMA. P090/P227 report R client0.2.3/0.2.1, not full server builds. P096/P088 calendar dates do not identify complete archives. Preserve ranked/custom-background P208 and HPO under-representation P227; its separate regression correction does not establish the g:Profiler correction. Unreported options remain unknown. Public evidence copies redact cookie values explicitly; originals and all scientific payloads are retained unchanged.

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED. Restore permitted HTTPS access to biit.cs.ut.ee and the exact full build named in request.json/wire trace, or retain the skipped dependent analysis. Never substitute another archive or weaken TLS. FAIL2: NO COMPLETE RESULT. Preserve raw, failed, partial, null, superseded and invalidated attempts; fix the named input, protocol, capacity or timeout cause and retry NEW output. Read WARNINGS.md and require a valid COMPLETED.json and successful VERIFY. Original headers can contain Set-Cookie: keep raw traces private and publish only declared redacted copies while retaining originals. No IDs, probabilities or settings are silently repaired. Use current source builds for worker execution; pre-fix worker JARs remain unsafe. Private evidence/runtimes require separate transfer. Cell Ranger remains excluded; unfinished reports remain off Pages. Integrity checks do not authenticate coordinated replacements.

See [workflow guide](../GPROFILER_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# Current GenomicRanges catalog checkpoint

250 papers, 446 labels, 485 provider definitions and 2723 observations; 1666 reviewed uses and 1057 pending. There are 149 scoped families (27 native + 122 upstream), 152 including three existing adapters; 258 missing, 24 method-overlap and three aliases without extra family credit. The full 250-paper implementation goal remains unfinished.

Original GenomicRanges prepared GRanges RDS operations through genomicranges-tools RUN/VERIFY/REPLAY: find/subset overlaps, nearest, distance-to-nearest, promoters, internal boundary indices, reduce and disjoin. Explicit Windows x86_64 Java21 reference profiles cover GenomicRanges1.44.0/R4.1.0 and 1.58.0 or1.60.0/R4.6.1 with their pinned private dependencies. RUN retains full original RDS, metadata, seqinfo, warnings and failures; VERIFY checks saved integrity/core fields; REPLAY requires a new physical output. One upstream family, not eight operations or an additional native geometry family. No complete package, paper pipeline or Linux R qualification.

Five new source reviews; existing P094/P242 review identities, summaries and evidence anchors are preserved while their scope notes are updated. P051 names no function; reduce/disjoin are not attributed to it. Nearest-within-distance is not all-pairs-within-distance. Unknown editions, ties, strand choices and prepared-range construction remain explicit. Linked P094 Part3 output records Linux R4.4.2/GenomicRanges1.58.0/IRanges2.40.0; the tested Windows profiles differ and do not establish the executed paper commit. Preserve both single-base and POS-through-POS+1 source range constructions. P039 has an unattributed function mention and receives no provider observation or credit.

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED. Supply the exact named permitted Rscript, private package profile and prepared input. Download/install privately where allowed; if prohibited, keep the skip and state the unavailable analysis and exact prerequisite. FAIL2: NO COMPLETE RESULT. Preserve raw, failed, null, partial, superseded and invalidated attempts. Fix the named input, source/integrity, capacity, numerical or process cause and retry NEW output. Only admitted/result.rds from a complete admitted capture with successful VERIFY is a result. Read WARNINGS.md. Never silently repair IDs, NA/NaN/Inf, endpoints or unreported settings. Use the corrected source build: pre-fix external-worker JARs may terminate unrelated processes. Compile with JDK21. Offline verification is not RDS interpretation, refitting or authenticated provenance. Private evidence/runtimes need separate transfer. Cell Ranger stays excluded; unfinished reports stay off Pages.

See [qualified workflow guide](../GENOMICRANGES_WORKFLOWS.md).

---

Earlier checkpoint text is historical.

# 250-paper omics and GWAS toolbox catalog

## Original SKAT2.2.5 prepared workflows

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED. Supply the exact permitted named input,R4.6.1 executable and declared SKAT2.2.5 package profile. Download/install privately where allowed;if prohibited,retain the skip and identify the affected analysis and prerequisite. FAIL2: NO COMPLETE RESULT. Preserve raw,null,failed,partial,superseded and invalidated evidence;fix the named input,numerical,capacity,process or integrity cause and retry NEW output. Only admitted/p-values.tsv with results_admitted=true and successful complete verification is a final export. Original results/p-values.tsv can remain after failure. Untested sets and retained zero bounds export NA. Offline verification is integrity/relationship checking,not RDS interpretation,refitting,authenticated provenance or a convergence certificate. Do not use the retained invalidated matrix4 constant-outcome result. Never silently repair IDs,NaN/Inf,endpoints,weights,unknown options or historical hashes. Read WARNINGS.md first. Private runtimes,JARs and complete historical evidence need separate transfer. Cell Ranger remains excluded;unfinished reports remain off Pages.

250 papers,446 labels,485 provider definitions and2723 observations;1661 reviewed uses and1062 pending. There are148 scoped families(27 native+121 upstream),151 including three existing adapters,258 missing labels,25 method-overlap labels and three aliases without extra family credit. This transition adds one upstream SKAT family and one SKAT-O alias,with no new reviews or observations. The full250-paper implementation goal remains unfinished.

Original SKAT R2.2.5 prepared autosomal continuous/binary matrix workflows through skat-tools RUN, offline VERIFY and fresh REPLAY. Explicit null model,method,kernel,seed,ordered variants/sets,weights,imputation,complete cases and admission policies. Qualified Windows x86_64 Java21/R4.6.1 profile with pinned private packages;reported R4.6.2 binary-build warnings remain visible. SKAT-O in this provider is an operation/alias,not another family. No SSD,sex-chromosome,author-binary,whole-tool or whole-paper equivalence is claimed.

All15 existing reviewed SKAT/SKAT-O observations stay unchanged. P246 explicitly names original R2.2.5,but supplementary PDF/workbook review does not establish method/rho,kernel weights,imputation or small-null choices. Do not invent a matched command. Meta-SAIGE,SAIGE-GENE+,REGENIE,REMETA,SEAK and COAST contexts remain distinct;P090 is comparator-only. The newly available original SKAT provider does not reproduce those workflows. Six extra zero-resampling controls preserve original behavior,including binary perturbation refusal.

Read [the qualified integration scope](../SKAT225_CATALOG_INTEGRATION.md).

<details><summary>Before standalone SKAT admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## ACAT component and22 reviewed ACAT/SKAT roles

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED. Supply the exact named permitted executable, Java/R library, index, source XML/PDF or audit dependency. Download/private installation is authorized where permitted; if installation is prohibited, retain the skip and identify the affected analysis and exact prerequisite. FAIL2: NO COMPLETE RESULT. Preserve raw, null, partial, failed and superseded evidence and logs; resolve the named input, numerical, capacity, source/integrity or process cause and retry NEW output. Never repair NaN/Inf, endpoints, weights or identifiers silently, guess unknown paper options, refresh historical hashes or overwrite evidence. Read analysis-status.json and WARNINGS.md; one unadmitted ACAT column withholds the batch export. VERIFY may confirm failed-capture consistency without admitting its result. Private runtimes, JARs, primary text and complete failed evidence require a separate checksummed transfer before machine retirement. Cell Ranger remains excluded; both unfinished reports stay off Pages.

250 papers, 446 labels and 485 provider definitions; 2723 observations, 1661 reviewed uses and 1062 pending. There are 147 scoped families (27 native + 120 upstream), 150 including three existing adapters, 258 missing and 27 method-overlap labels. Two aliases receive no duplicate credit. Only the qualified native ACAT component receives one new family; a standalone SKAT adapter remains pending. The full 250-paper objective is unfinished.

One native ACAT family covers checked ACAT 0.91 prepared matrix-column p-value combination and acat-tools RUN/VERIFY/REPLAY. It does not qualify ACAT-V/null fitting, ACAT-O, REGENIE, REMETA, isoTWAS, SKAT/SKAT-O or paper pipelines. Existing native ACAT methods remain separate numerical/model profiles, without additional family credit.

22 individual reviews comprise 21 previously pending observations and one recovered P127 SKATO observation. Comparator-only P090, provider-specific methods, reused summaries and explicit versus unknown editions stay distinct. P127 rho-grid ACAT differs from minimum-p SKAT-O. P131 explicitly reports ACAT 0.91; P246 explicitly reports SKAT R 2.2.5 but omits SKAT-O method arguments. P220 SAIGE 1.1.9 is separate from bibliography 45 and from downloaded AoU/Genebass results. Three Cauchy-only papers do not establish a named ACAT package. P210 CDF wording is retained as a tail discrepancy. No full-paper completeness or executed author build is claimed.

Read [the source crosswalk](../ACAT_SKAT_CATALOG_INTEGRATION.md).

<details><summary>Before ACAT admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## QTLtools: one scoped family and nine new source reviews

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED. Supply the exact permitted missing executable,libraries,input,index,Linux/WSL/Python utility or named source-audit dependency. Download/private installation is authorized where allowed; if installation is prohibited,retain the skip and identify the affected analysis and exact required item. FAIL2: NO COMPLETE RESULT. Preserve raw/null/partial/failed evidence,logs,signal/exit and ownership/cleanup receipts;correct the named data,numerical,capacity,source/integrity or process cause and retry NEW output. Completed null results carry warnings and are not positive findings. Read analysis-status.json and WARNINGS.md. Preserve original1.1 MBV integer fractions,edition-specific trans-null columns and fdensity input-order guards. Never infer unknown paper settings,repair nonfinite values,overwrite failed evidence or substitute an edition. Cell Ranger remains excluded. Both unfinished reports remain off Pages. Private runtimes,JARs,full text and complete failed evidence need a separate checksummed transfer before machine retirement.

250 papers,446 named labels,485 definitions and2722 observations are preserved. There are1639 reviewed uses and1083 pending,146 scoped families(26 native Java+120 upstream),149 including three existing adapters,258 missing and28 method-overlap labels. Two aliases receive no duplicate family credit. This transition adds nine reviews and one upstream family from the former method-overlap row. The full250-paper implementation objective remains unfinished.

Global qtltools-tools supplies typed RUN, offline VERIFY and actual REPLAY for ten prepared-input operations: nominal/permutation/conditional cis, nominal/permutation/sample/adjust trans, MBV, quan and fdensity. Exact measured original1.1/1.2/1.3.1 Linux builds are qualified; native Java supplies selected1.3.1 fdensity. One upstream family is credited; the native helper adds no duplicate family. Inputs,edition,seed,settings and capacities remain explicit. Not every declared input-format combination is qualified.

Nine newly reviewed QTLtools observations retain their distinct roles and operation-specific edition boundaries. P073 bare--grp is unresolved; P074 mapping mode is unknown; P104 neighborhood wording and annotation/QTL count semantics are not silently equated; P108 HCP selection is separate. P190 publisher supplement explicitly establishes grouped QTLtools execution,without an edition; its adaptive wording remains distinct from fixed-count inspected code. P201 also leaves edition/adaptive behavior unresolved. P203 literal match is retained without an invented historical MBV command. P219 quan edition remains unknown while mapping is explicitly1.2,with distinct residual construction and allele-orientation requirements. P227 reports1.2 followed by citation27,not1.2.27. No author binary/commit,whole-tool or whole-paper reproduction is claimed.

Read [the source crosswalk](../QTLTOOLS_CATALOG_INTEGRATION.md).

<details><summary>Before QTLtools admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## Monocle: one scoped family and nine existing role updates

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED; supply the named exact permitted runtime, profile, input or path, or retain the skip. Downloads/private installation are authorized where the operating environment permits them; absence alone is not a prohibition. If installation is disallowed, name the affected analysis, reason and exact item the user must supply. FAIL2: NO COMPLETE RESULT; preserve raw/original/null/failed/partial evidence and logs, correct the named data/design, rank, numerical, source/integrity, capacity or process cause, and retry NEW output. Do not silently repair IDs, drop cells/genes, replace nonfinite values, infer roots or substitute editions/providers. Read the selected stage WARNINGS.md, completion and admission flags; preparation/graph/weights do not admit a gene test. Retain finite original R inference from unresolved rounding residuals as source evidence; native refuses the affected complete testing family. Keep numeric-zero probabilities with log-p. Cell Ranger remains excluded. Both unfinished reports remain off Pages. Ignored runtimes, JARs, full text, private author source and complete private evidence require a separate checksummed transfer before machine retirement.

250 papers, 446 named labels and 2,722 observations remain unchanged, with 1,630 reviewed uses and 1,092 pending. There are 145 scoped integrations (26 native Java + 119 upstream), two zero-credit aliases, 258 missing and 29 method-overlap labels; 148 include three existing adapters. This adds one Monocle family, updates nine existing Monocle scopes and corrects one related py-monocle policy note, with zero duplicate review credit. Full implementation and paper-wide semantic completeness remain unfinished.

One scoped Monocle upstream family exposes exact original 1.0.0 graph/neighbors, 1.3.1 models, 1.3.3 graphs, 1.3.7/Batchelor 1.20 alignment, selected Monocle2 2.26.0 differential tests and selected 1.4.27 workflows through monocle-tools. Native supplied-graph ordering, 1.0.0 weights, explicit response/metadata/design preparation and residual-Moran helpers add no second family credit. Each operation requires its own complete declared input, edition, settings, roots and admission flags. No automatic provider, edition, root, assay or covariate substitution is made.

Nine existing Monocle source-role scopes and one related P024 py-monocle policy note are updated; no observations or review records are added. Four reported package editions have qualified component controls; unreported paper patches/settings and executed commits remain unknown. P021 reports UMAT and a modified test; the author fork was not executed. Native whole-family numerical/self-arc refusal differs from author per-gene FAIL/OK-only BH handling. P024 uses separate unqualified py-monocle; the recorded research/nonprofit use category is already answered. P043 is Cicero platform context, not a trajectory run. Cicero and Batchelor already have separate scoped rows and gain no extra credit here. P051 exact 1.3.7/Batchelor 1.20 and P085 exact 1.3.1 runtime controls now exist; older skip/source-candidate notes are historical. P085 original t/grouped-Holm behavior and paper Wald/FDR/documentation BH wording remain distinct. P099 patch/formulas/units are unresolved; source-family failures are unadmitted. P117 settings/root choices, P134 protein activity and P233 separate FD/WT objects remain explicit. Source-build availability and synthetic original controls do not establish whole-tool, whole-paper or biological reproduction.

Read [the source crosswalk](../MONOCLE_CATALOG_INTEGRATION.md).

<details><summary>Before Monocle admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## TwoSampleMR: one original-workflow family and14 reviewed roles

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED; supply the named exact permitted runtime, package/profile, PLINK or input, or retain the skip. Downloads/private installation are authorized when allowed; absence is not an installation prohibition. If actually disallowed, name the affected analysis and what the user must supply. FAIL2: NO COMPLETE RESULT; preserve raw/original/null/partial/failed evidence, original errors and logs, correct the named data/design, numerical, integrity, capacity or process cause and retry NEW output. Never silently repair IDs, populations, allele/trait order, thresholds, versions, estimators/providers or nonfinite values. Read WARNINGS.md,analysis-status.json,worker/report.json and source logs. Singleton clumping may bypass reference/significance checks; a complete empty selection or MV preparation supplies no MR estimate. Old source/startup configuration stays private. Cell Ranger remains excluded. Both literature reports remain off Pages. Ignored exact runtimes/JARs/full text and complete private evidence require a separate checksummed transfer.

250 papers, 446 named labels, 2,722 observations, 1,630 individually reviewed uses and 1,092 pending. There are 144 scoped integrations (26 native Java + 118 upstream), two zero-credit validated aliases, 259 missing and 29 method-overlap labels; 147 integrations include three existing adapters. All 1,616 earlier reviews remain exact. Full implementation and paper-wide semantic completeness remain unfinished.

Global twosamplemr-tools provides exact-profile original-package RUN, offline VERIFY and REPLAY. Prepared MR, harmonization, sensitivity and MV preparation are qualified for 0.7.14 and tagged 0.4.9/0.5.6/0.5.7/0.6.8; historical FORMAT and original 0.7.14/0.6.8 local clumping are available with explicit runtime/input/seed/capacities. Complete original returns/errors/RNG and typed exports are retained. VERIFY checks saved integrity, source projections and selected native statistics, not every provider refit or coordinated replacement authentication. REPLAY preserves parents.

One upstream TwoSampleMR family is credited. Its native deterministic Java helpers add no second family credit. Fourteen source roles are reviewed, not fourteen executed author pipelines. Unreported editions remain unknown; release tags and present-day dependencies do not establish paper execution commits or historical dependency eras. The 0.4.9 reference build omits only broken man documentation, preserving all scientific/namespace/data bytes. Older 0.4.9/0.5.6/0.5.7 API clumping, remote reference/authentication, optional/provider scopes and complete author preparation remain unqualified. P157 archived bidirectional harmonise_data/mr attribution is static; P177 IVW is explicitly a separate MendelianRandomization provider, median/mode attribution is an inference, and TEMR/Egger gaps remain explicit. Preserve P112 trait counts, P150 MAF wording, P211 Steiger thresholds and P224 separate MVMR/F. Original R execution is Windows 4.6.1; Linux qualification verifies saved captures. Build current source; released 0.4.0 predates this command.

Read [the source crosswalk](../TWOSAMPLEMR_CATALOG_INTEGRATION.md).

<details><summary>Before TwoSampleMR admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## PEER: one original-runtime family and 18 reviewed roles

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED; supply the named exact permitted source, input, runtime/package or environment and retry NEW output, or retain the skip if unavailable. Downloads and private installation are authorized where the environment permits; absence is not an installation prohibition. If installation is prohibited, name the affected analysis and exact prerequisite and skip it. FAIL2: NO COMPLETE RESULT; preserve raw inputs, initial/fitted/null/partial objects, histories, warnings and failed attempts, resolve the named data/design, numerical/convergence, source/integrity, capacity or process cause and retry NEW output. Never silently repair identifiers, populations, thresholds, editions, estimators or nonfinite values. Read analysis-status.json, WARNINGS.md and original logs. Inspect only the recorded owned process group if cleanup fails. Unknown editions are not substituted; interrupted runs without final status are incomplete. CMake and g++ are needed to build the private runtime; Windows WSL transport additionally needs Python3 in the explicit distribution. Cell Ranger stays excluded. Both literature reports stay withheld from Pages. Ignored exact runtimes, JARs, full text and complete private evidence need a separate checksummed transfer.

250 papers, 446 named tool labels, 2,720 observations, 1,616 individually reviewed positive uses and 1,104 pending. There are 143 scoped integrations (26 native Java and 117 upstream), two validated family aliases with zero extra credit, 259 missing and 30 method-overlap labels; 146 integrations include three existing adapters. All 1,598 earlier reviews remain exact. Full implementation and paper-wide semantic completeness remain unfinished.

Global peer-tools and standalone PeerWorkflowCli expose RUN, offline VERIFY and REPLAY through the unchanged original dense PMBio PEER 1.3 source at 40bc4b2cd92459ce42f44dfe279717436395f3f6, with FP32 matrices and an owned observer. Explicit prepared matrices, known covariates, measurement variance, priors, initialization, seed and stopping options retain original model states, warnings, histories and failures. VERIFY checks inventory, source/input bindings, structural and selected arithmetic invariants and exports without refitting or authenticating. REPLAY preserves parent bytes and lineage.

PEER receives one upstream family credit. The separate legacy native Java Peer API remains unchanged and has no stock-output qualification: FP64, Java random initialization and the initial second moment differ from the original core. No native fallback or second family credit. Eighteen paper roles include supplied GTEx factors and sensitivity-only use; they are not eighteen newly executed fitting pipelines. Only P212 explicitly reports 1.3; no paper-executed commit is established. Preserve P213 four-versus-six PCs, P219 distinct BMI/LMM residual definitions, P203 higher-BIC wording and P249 unresolved logistically corrected wording. Author normalization, factor-count/QTL search, downstream models, sparse prior-guided PEER, older editions and whole-paper reproduction remain unqualified. Build current source; released 0.4.0 predates peer-tools.

Read [the source crosswalk](../PEER_CATALOG_INTEGRATION.md).

<details><summary>Before PEER admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## Limma/voom: one credited family and 23 reviewed labels

**Warnings and required actions:** SKIP3: DEPENDENT ANALYSIS SKIPPED; supply the named exact permitted source, input, runtime or package and retry NEW output, or retain the skip if it cannot be supplied. Downloads and private installation remain authorized where the environment permits; absence is not an installation prohibition. FAIL2: NO COMPLETE RESULT; preserve raw inputs, original model/null/partial objects, warnings and failed attempts, resolve the named source/data/design, numerical/convergence, integrity, capacity or process cause and retry NEW output. Never silently repair identifiers, populations, thresholds, editions, estimators or nonfinite values. Retain valid infinite prior df and negative unconstrained variance components. All three exact R packages are required by this profile; no generic fallback. Original-R Linux execution is not claimed. Cell Ranger stays excluded. Both literature reports stay withheld from Pages. Ignored exact runtimes, JARs, full text and complete private evidence need a separate checksummed transfer.

250 papers, 446 named tool labels, 2,717 observations, 1,598 individually reviewed positive uses and 1,119 pending. There are 142 scoped integrations (26 native Java and 116 upstream), two validated family aliases with zero extra credit, 259 missing and 31 method-overlap labels; 145 integrations include three existing adapters. All 1,575 earlier reviews remain exact. Full implementation and paper-wide semantic completeness remain unfinished.

Global limma-tools and standalone LimmaWorkflowCli expose prepared-data LM, VOOM, EDGER_VOOM_LMFIT, BATCH, NORMALIZE and CAMERAPR through the exact original limma 3.68.5 / edgeR 4.10.7 / statmod 1.5.2 / R 4.6.1 profile. RUN retains literal inputs, model/null/partial objects, warnings and original failures; VERIFY checks saved integrity and declared structural/selected arithmetic invariants without refitting or authenticating; REPLAY preserves parent lineage. Native Java variance components cover qualified fitFDist, legacy nonrobust squeezeVar, supplied-prior posterior, inverse-trigamma and logmdigamma operations. They add no second family credit.

Limma is one credited upstream family. Voom is a validated-family-alias of limma with zero additional integration credit; COJO remains the separate GCTA alias. The 23 reviewed labels across 18 papers describe source roles, not whole author workflows. Older editions, dreamlet mixed models, ProStaR preparation, standalone voom-only transformation/custom residualization and paper-executed linked commits remain unqualified. P086 retains both methylation editions; P195 retains the reported 3.44 label without an invented patch. P228 retains the author-reported voomLmFit/lmfit spelling and unresolved provider attribution. P203 quantile normalization belongs to preprocessCore, not limma. P059 historical stock limma is excluded from positive use; retain scrattch. P237 remains edgeR-only. Generic native differential/VoomTrend APIs are unchanged and are not stock limma qualifications. Build current source; released 0.4.0 predates limma-tools.

Read [the source crosswalk](../LIMMA_CATALOG_INTEGRATION.md).

<details><summary>Before limma admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## GCTA/COJO: one credited family and 27 reviewed labels

**Warnings and required actions:** SKIP3: dependent analysis skipped; supply the named exact permitted source, input, runtime or package, or retain the skip if installation is forbidden. FAIL2: NO COMPLETE RESULT; preserve raw inputs, original model/null objects, partials and logs, correct the named source/data/design, numerical, convergence, integrity, capacity or process cause and retry NEW output. Never silently repair IDs, alleles, populations, thresholds, nonfinite values, editions or algorithms. Retain valid unconstrained variance/h2 outside 0..1. GCTA 1.94.1 mtCOJO has no liability conversion; original GSMR can exit 0 and write NaN, and those results are refused. Read analysis-status.json, WARNINGS.md, manifest.json and every original worker log. Original-model VERIFY does not refit or authenticate. Cell Ranger stays excluded. Both literature reports remain withheld from Pages. Ignored exact runtimes, JARs, full text and complete private evidence need a separate checksummed transfer.

250 papers, 446 named tool labels, 2,715 observations, 1,575 individually reviewed positive uses and 1,140 pending. There are 141 scoped integrations (26 native Java and 115 upstream), one validated family alias with zero extra credit, 259 missing and 33 method-overlap labels; 144 integrations include three existing adapters. All 1,548 earlier reviews remain exact. Full implementation and paper-wide semantic completeness remain unfinished.

Global gcta-tools and standalone GctaWorkflowCli expose exact GCTA 1.94.1 original Windows/Linux GRM, PCA, COJO selection/joint/conditioning, constrained/unconstrained/multi-GRM REML, LD scores, sparse GRM, binary fastGWA and GSMR/supplied-effect mtCOJO on explicitly prepared complete inputs. Native Java components cover source-qualified hard-call GRM,sparse conversion and prepared-parameter conditional equations. RUN captures inputs and raw model/null/partial/error objects; VERIFY checks saved integrity and declared invariants, and REPLAY preserves parent lineage. Native components add no second family credit.

GCTA is the single credited upstream family; COJO is its validated-family-alias with zero additional integration credit. The 27 reviewed labels across 19 executed papers distinguish operations, reported editions and unresolved author preparation. Add P112/P169 and remove only P127 comparison-only COJO with exact-before retention. Older 1.92.4/1.93.2/1.93.0 and P140 1.91.7beta/fastGWA, panel correspondence in P169, wheat ploidy in P171, P135 uppercase --MAF and P248 formula/cutoff remain unresolved. The qualified 1.94.1 source does not substitute for those editions or complete author workflows. Build current source; the released 0.4.0 binary predates gcta-tools.

Read [the source crosswalk](../GCTA_CATALOG_INTEGRATION.md).

<details><summary>Before GCTA admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## Native Broad GSEA and 28 reviewed ranked-enrichment roles

**Warnings and required actions:** SKIP3: the affected analysis is skipped; supply the named exact permitted input, source profile, runtime or package, or retain the skip when unavailable or installation is forbidden. Native Broad execution needs no external GSEA installation; an unknown author executor/edition is not silently mapped to a supported profile. FAIL2: NO COMPLETE RESULT; preserve raw inputs, null/model objects, conditions, partials and diagnostics, resolve the named syntax/data/design, numerical/convergence, integrity, capacity or process cause and retry NEW output. Never silently repair identifiers, alleles, populations, thresholds, nonfinite values, editions or algorithms. A supervising JVM terminated without final completion status has no complete result. Cell Ranger stays excluded. Ignored runtimes, producer JARs and complete private evidence require a separate permitted transfer; one historical exact producer still requires backup or SKIP3. Both literature HTML reports remain withheld from Pages. Read each analysis-status.json and WARNINGS.md.

250 papers, 446 named families, 2,714 observations, 1,548 individually reviewed positive uses and 1,166 pending. There are 140 scoped integrations (26 native Java and 114 upstream), 259 missing and 35 method-overlap definitions; 143 integrations include three existing adapters. All 1520 earlier reviews remain exact. Nine missed ranked-enrichment observations are added. The full implementation and paper-wide semantic-review goal remains unfinished.

Native broad-gsea-tools and BroadGseaWorkflowCli implement explicit prepared-data Broad GSEA 4.3.2/4.3.3/4.4.0 source profiles: preranked, expression/gene-set and expression/phenotype nulls, source ranking/randomization/weight options, meandiv NES, nominal P and empirical FDR/FWER. RUN captures literal inputs, complete null families and failures; VERIFY recomputes every scientific byte in NEW output and REPLAY preserves parent lineage. No external GSEA runtime is needed.

The GSEA family is a generic ranked-enrichment catalog label. Its 28 reviewed roles explicitly distinguish Broad, clusterProfiler, fgsea, GSEApy, MAGeCK and unresolved executors. The native Broad component does not validate those other providers or complete author workflows. Only P077/P220 name matching qualified Broad source editions; their author inputs/settings remain unrecovered. P096 source code establishes classic preranked/meandiv settings, 1000 permutations and size 15-200, but 2023.1 is not a resolved executable edition and timestamp is not a recovered historical seed. Vendor input parsing, expression transformation, identifier mapping, probe collapse, collection retrieval, single-sample scoring and whole-paper/biological reproduction are outside this subset. Build current source; the released 0.4.0 binary predates these workflows.

Read [the source crosswalk and exact scope](../GSEA_CATALOG_INTEGRATION.md).

<details><summary>Before GSEA admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## edgeR: native operations, original models and 17 reviewed roles

**Warnings and required actions:** SKIP3: dependent analysis skipped; supply the named exact permitted source/input/runtime/package or retain the skip if unavailable or installation is forbidden. FAIL2: no complete result; preserve inputs, original model objects, conditions, partials and logs, resolve the named data/design, numerical, convergence, integrity, capacity or process failure and retry NEW output. Two real old-edition null fits exhaust 251 iterations despite failed=FALSE and finite stock test tables; they are refused. Never silently repair IDs, alleles, populations, editions, thresholds, nonfinite values or algorithms. Read WARNINGS.md and analysis-status.json. Model VERIFY does not refit R or parse binary RDS. Historical author hosts and Linux R fitting are unqualified. Two old full marker-verifier JAR checks remain SKIP3. Cell Ranger stays excluded; both literature HTML reports stay withheld from Pages.

250 papers, 446 named families, 2,705 observations, 1,520 individually reviewed positive uses and 1,185 pending. There are 139 scoped integrations (25 native Java and 114 upstream), 259 missing and 36 method-overlap definitions; 142 integrations include three existing adapters. All 1,503 earlier reviews remain exact. The full implementation and semantic-review goal remains unfinished.

Global edger-tools and standalone EdgeRWorkflowCli call original edgeR 3.40.2/3.42.4/4.10.7 under explicit Windows R4.6.1 development profiles for prepared counts, filtering, normalization, dispersion and exact/LRT/explicit legacy-or-adjusted QL models. Global edger-normalize and standalone EdgeRNormalizationCli provide native Java TMM/TMMwsp/RLE/upper-quartile/none and raw/log CPM/RPKM for explicit source editions 3.32.1/3.36.0/3.40.2/3.42.4/4.10.7. Both offer closed RUN/VERIFY/REPLAY; native matrix operations do not add a second family credit.

Seventeen reviewed source roles include one added P088 package-role association with its precise operation unresolved. Literal functions, source editions and related development counterparts remain distinct from author settings/hosts and complete workflows. Full old 3.32.1/3.36.0 inference providers are unavailable; selected CPM kernels are not full packages. Exact 3.20.1/3.22.3/3.38.4 models, the power dispersion trend and technical-replicate collapse are unsupported. limma/voom and other packages remain separate. Build current source; the released 0.4.0 binary predates these workflows.

Read [the source crosswalk and exact scope](../EDGER_CATALOG_INTEGRATION.md).

<details><summary>Before edgeR admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## SuSiE global command

250 papers, 446 named families, 2,704 observations, 1,503 individually reviewed positive uses and 1,201 awaiting individual review. There are 138 new scoped integrations (25 native Java and 113 upstream), 259 missing and 37 method-overlap definitions; 141 integrations include three existing adapters. All 1,483 earlier reviews remain exact. The full implementation and semantic-review goal remains open.

Java file workflow through the global susie-tools command and the retained standalone org.jlinalg.cli.SusieWorkflowCli entry point, calling original susieR 0.11.92, 0.12.35 and 0.14.2 with exact private R 4.6.1 profiles. Individual design/phenotype, version-specific RSS and sufficient-statistic interfaces, raw/original-RDS capture, RUN, R-free structural VERIFY and original-runtime REPLAY. Native global susie stays separate; there is no automatic fallback.

Twenty source roles distinguish fitting/hosted analysis from three external-result reuse roles. Two missed observations are added and the unreviewed P235 orangutan-name false positive is removed with exact-before preservation. No author standalone function is inferred from a method name. Exact 0.11.43 is unavailable in this adapter (SKIP3); host wrappers, original author inputs/settings/dependencies, allele/locus/LD preparation, sequential selection, FINEMAP consensus, CLPP/coloc and whole author workflows remain explicit gaps. Linux R scientific deployment is not qualified. Build current source; the published 0.4.0 binary predates this entry point. The root-route change adds no model interface, author-function attribution, family credit or source-review credit. A separately qualified replay-output guard rejects destinations inside the parent, including existing-path aliases, before output creation. The model-fitting code is unchanged. The frozen earlier source/scope guides describe their producing checkpoints; the current global-command guide gives the new invocation. The published 0.4.0 binary predates this route.

SKIP3: skip dependent analysis/audit when an exact permitted source, runtime, package or input is missing or installation is forbidden; name what must be supplied and retain the skip. FAIL2: no complete result; preserve raw inputs, original model objects, partials, warnings and diagnostics, correct invalid schema/data, integrity, model arithmetic, convergence, capacity or process causes and retry NEW output. Never silently repair IDs, alleles, populations, source editions, thresholds, nonfinite values or algorithms. Inspect WARNINGS.md and analysis-status.json. Structural VERIFY does not independently refit R models or authenticate the host. Two historical marker-verifier JAR prerequisites remain SKIP3. Cell Ranger stays excluded. Both literature reports stay withheld from Pages; no release is created.

Read [the global command guide](../../vignettes/susie-tools.md).

<details><summary>Before global SuSiE dispatch (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## SuSiE: three original editions and 20 reviewed source roles

250 papers, 446 named families, 2,704 observations, 1,503 individually reviewed positive uses and 1,201 awaiting individual review. There are 138 new scoped integrations (25 native Java and 113 upstream), 259 missing and 37 method-overlap definitions; 141 integrations include three existing adapters. All 1,483 earlier reviews remain exact. The full implementation and semantic-review goal remains open.

Standalone Java file workflow calling original susieR 0.11.92, 0.12.35 and 0.14.2 with exact private R 4.6.1 profiles. Individual design/phenotype, version-specific RSS and sufficient-statistic interfaces; raw input/original RDS capture, RUN, R-free structural VERIFY and original-runtime REPLAY. Invoke org.jlinalg.cli.SusieWorkflowCli from a current source-built JAR. The native global susie command is separate, with no automatic fallback; global susie-tools is not yet added.

Twenty source roles distinguish fitting/hosted analysis from three external-result reuse roles. Two missed observations are added and the unreviewed P235 orangutan-name false positive is removed with exact-before preservation. No author standalone function is inferred from a method name. Exact 0.11.43 is unavailable in this adapter (SKIP3); host wrappers, original author inputs/settings/dependencies, allele/locus/LD preparation, sequential selection, FINEMAP consensus, CLPP/coloc and whole author workflows remain explicit gaps. Linux R scientific deployment is not qualified. Build current source; the published 0.4.0 binary predates this entry point.

SKIP3: skip dependent analysis/audit when an exact permitted source, runtime, package or input is missing or installation is forbidden; name what must be supplied and retain the skip. FAIL2: no complete result; preserve raw inputs, original model objects, partials, warnings and diagnostics, correct invalid schema/data, integrity, model arithmetic, convergence, capacity or process causes and retry NEW output. Never silently repair IDs, alleles, populations, source editions, thresholds, nonfinite values or algorithms. Inspect WARNINGS.md and analysis-status.json. Structural VERIFY does not independently refit R models or authenticate the host. Two historical marker-verifier JAR prerequisites remain SKIP3. Cell Ranger stays excluded. Both literature reports stay withheld from Pages; no release is created.

Read [the source crosswalk and exact scope](../SUSIE_CATALOG_INTEGRATION.md).

<details><summary>Catalog before SuSiE admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## Scanpy: bounded current workflow, native APIs and 22 source roles

250 papers, 446 named families, 2,703 observations, 1,483 individually reviewed positive uses and 1,220 awaiting individual review. There are 137 new scoped integrations (25 native Java and 112 upstream), 259 missing and 38 method-overlap definitions; 140 integrations include three existing adapters. Twenty-one Scanpy reviews are appended without new observations; all 1,462 earlier reviews remain exact. Supplementary native components receive no duplicate family credit. The full implementation and semantic-review goal remains open.

Ordered original Scanpy 1.13.0 Linux CPU file workflow through scanpy-tools: explicit MatrixMarket orientation/typed metadata or supplied H5AD, original RUN, offline structural VERIFY and runtime REPLAY. Two qualified programs cover 15 operations. Explicit supplementary Java float64 dense/CSR APIs provide preprocessing (1.9.3/1.13.0), Pearson residual matrices (1.10.4/1.13.0) and dispersion HVGs (Seurat/Cell-Ranger flavors, 1.9.3/1.13.0, including batches). No automatic native/upstream fallback.

Twenty-two source roles are reviewed; P061 and all earlier reviews are preserved. Historical packages, author inputs/options, hosted workflows and whole papers are not reproduced. The 29 development operation names are not 29 qualified operations. Native dispersion HVGs do not implement Seurat-v3/Pearson HVGs; native Pearson matrices do not fit SCT. Other branch, dtype and cohort-capacity gaps remain explicit. Use a current source build: the published 0.4.0 binary predates these Scanpy entry points.

SKIP3: skip dependent analysis/audit when an exact permitted source, runtime or input is unavailable or cannot be installed; identify what to restore and retain the skip. FAIL2: no complete result; preserve inputs, warnings, partials and diagnostics, correct invalid data/model arithmetic, integrity, capacity or process failures and retry NEW outputs. Do not repair IDs, dtype, thresholds, populations, nonfinite values or algorithms silently. Check native usable() before using a result; diagnostic masks are not admitted selections when it is false. Read WARNINGS.md and analysis-status.json. Two historical marker-verifier mains remain SKIP3 pending the exact original JAR. Both literature reports remain withheld from Pages; no release is created.

Read [the source crosswalk and exact scope](../SCANPY_CATALOG_INTEGRATION.md).

<details><summary>Catalog before Scanpy admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## Enrichr: current-service workflow and 25 source roles

250 papers, 446 named families, 2,703 observations, 1,462 individually reviewed positive uses and 1,241 awaiting individual review. There are 136 new scoped integrations (25 native Java and 111 upstream), 259 missing and 39 method-overlap definitions; 139 integrations include three existing adapters. Twenty-three Enrichr reviews and three source-supported observations are appended; all 1,439 earlier reviews, including P061/P163, are retained. The full implementation and semantic-review goal remains open.

Java file workflow for the current human/mouse Enrichr upstream service: prepared literal gene lists, server-default or explicit custom backgrounds, exact library download, raw/partial capture, all returned terms and numeric tokens, semantic warnings and offline VERIFY/REPLAY. Statistical computation is upstream.

Twenty-five reviewed source roles include 23 enrichment-analysis roles, one library-resource use and one unresolved function/package attribution. Historical clients/library snapshots, Julia local recalculation, FGSEA/intersections, original inputs/options and complete author workflows remain explicit gaps. The service does not reveal its final scoring population; custom normalization is unobserved. Use a current source build: the published 0.4.0 binary predates this command.

SKIP3: skip dependent analysis/audit when the exact permitted source, runtime, service or validation dependency is unavailable; name what to restore and leave the skip visible. FAIL2: no complete result; retain raw inputs, partials and errors, correct the cause and retry NEW outputs. Do not repair IDs, source inequalities, P values, nonfinite values, libraries or algorithms silently. Inspect WARNINGS.md and analysis-status.json. Positive source infinite scores and P=0 are explicit warnings, not capped values. Earlier fixture failures and two historical marker-verifier SKIP3 gaps remain retained. Both literature reports stay withheld from Pages; no release is created.

Read [the source crosswalk and exact scope](../ENRICHR_CATALOG_INTEGRATION.md).

<details><summary>Catalog before Enrichr admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## COLOC: scoped native workflows and 27 source roles

250 papers, 446 named families, 2,700 observations, 1,439 individually reviewed positive uses and 1,261 awaiting individual review. There are 135 new scoped integrations (25 native Java and 110 upstream), 259 missing and 40 method-overlap families; 138 integrations include three existing adapters. Twenty-six COLOC reviews are appended and all 1,413 earlier reviews, including P190, are retained. The full implementation and semantic-review goal remains open.

Native Java single-causal coloc 6.0.3 ABF from supplied regression/P-value regional statistics, with exact input capture, warnings, RUN/VERIFY/REPLAY and complete native rederivation. A separately qualified native stable credible-BF method is available with explicit source differences.

The 27 reviewed roles distinguish six explicit ABF roles, two mixed ABF/SuSiE roles, three SuSiE roles, 13 unspecified roles, one unspecified multi-causal role and two FUSION-hosted roles. The native BF method is not literal whole-package source parity: H3 arithmetic, weighted conditional SNP probabilities, extreme-weight handling and boundary/refusal behavior differ. Hosted execution, original multi-causal fits, null/per-SNP-prior source mode, historical editions and complete author workflows remain explicit gaps. Current source-build artifacts are required; the published 0.4.0 release predates these workflows.

SKIP3: skip the dependent analysis/audit when an exact permitted source, runtime or validation dependency is unavailable or forbidden; name what must be restored or leave the skip visible. FAIL2: admit no complete result; retain raw inputs, partials and errors, correct the cause and retry NEW outputs. Do not repair IDs, alleles, source inequalities, nonfinite values, statistics or algorithms. Check native BF warnings and defined-posterior flags; undefined zero markers are not probabilities. Earlier PLINK fixture failures and historical marker-verifier SKIP3 gaps remain retained. Both literature reports stay withheld from Pages; no release is created.

Read [the source crosswalk and exact scope](../COLOC_CATALOG_INTEGRATION.md).

<details><summary>Catalog before COLOC admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## PLINK-family scoped admission

250 papers, 446 named families, 2,700 observations, 1,413 individually reviewed positive uses and 1,287 awaiting individual review. There are 134 new scoped integrations (24 native Java and 110 upstream), 259 missing and 41 method-overlap families; 137 integrations include three existing adapters. Four source-supported observations and 74 reviews are added; all 1,339 earlier reviews are retained. The full implementation and semantic-review goal remains open.

Scoped original adapters and separately qualified native helpers are available. The 96 source roles distinguish standalone software, hosted estimators and unspecified hosts. KING 1.4, PLINK 1.07 CNV, source-specific dosage/X/nonhuman/ROH/meta/LD-matrix and other listed gaps remain outside these qualified workflows. Native helper overlap does not prove an author recipe, historical edition equivalence or whole-tool/paper reproduction.

SKIP3: skip the dependent analysis/audit when an exact permitted source, runtime or validation dependency is unavailable or forbidden. Restore the named prerequisite or leave the skip visible. FAIL2: admit no complete result; retain inputs, partials and errors, correct the cause and retry NEW outputs. Do not repair IDs, alleles, source inequalities, nonfinite values, statistics or algorithms. Four legacy PLINK verifiers need the explicit frozen fixture project; their initial working-checkout failures remain retained. Two historical full marker-verifier mains remain SKIP3 for their missing exact old JAR. Both literature reports remain withheld from Pages; this admission creates no release.

Read [the individual source crosswalk and scope](../PLINK_CATALOG_INTEGRATION.md).

<details><summary>Catalog before PLINK-family admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## Seurat: scoped workflows and source-specific roles

250 papers, 446 named families, 2,696 paper-tool observations, 1,339 individually reviewed positive uses and 1,357 awaiting individual review. There are 131 new scoped integrations (24 native Java and 107 upstream), 259 missing definitions, 44 method-overlap definitions and 134 integrations including three existing adapters. The frozen paper cohort is unchanged; one P160 Seurat use is added from its author supplement. The full implementation and semantic-review goal remains open.

Scoped original Seurat 5.6.0 RNA construction, LogNormalize/VST or SCT v2, typed regression/scaling, PCA, NN/SNN, clustering and optional UMAP/t-SNE with run/verify/replay; separately qualified Wilcoxon/LR prepared-layer markers and native normalization/scaling/SNN/marker summaries. Fifty source-specific roles comprise 48 direct package roles and two adapted-method roles. Anchor integration, transfer/WNN, MAST, module scoring, plots, spatial/protein assay IO and other listed author steps remain outside these qualified workflows. Component overlap is not a complete author recipe, historical runtime or whole-paper reproduction.

SKIP3: the dependent analysis is skipped for an unavailable or forbidden exact permitted runtime, package, backend or source. Supply the named prerequisite in a permitted private environment or leave it skipped. FAIL2: no complete result is admitted. Retain inputs, partials and diagnostics, correct the named model/input/integrity/process/capacity cause and use NEW outputs. Require results_admitted true and successful verification. Do not silently change IDs, populations, nonfinite values, P values or algorithms. Preserve exact inputs: tiny covariate differences can substantially change t-SNE coordinates. The public 0.4.0 release predates these source-build workflows. No whole-tool, historical author-runtime or biological validation is claimed.

P160 is newly supported by author supplementary methods; its XML table label alone was insufficient. P047/P061 remain adapted methodology, P093 is a benchmark and P200 visualizes existing atlas annotations. Read [the Seurat source crosswalk](../SEURAT_CATALOG_INTEGRATION.md). No website deployment or release is part of this admission.

<details><summary>Catalog before Seurat admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## METAL: qualified workflows and individually reviewed roles

250 papers, 446 named families, 2,695 paper-tool observations, 1,290 individually reviewed positive uses and 1,405 awaiting individual review. There are 130 new scoped integrations (24 native Java and 106 upstream), 259 missing definitions, 45 method-overlap definitions and 133 integrations including three existing adapters. The frozen 2023-10-23..2026-10-23 cohort is unchanged. The full semantic review and implementation goal remains open.

Typed captured original METAL 2020-05-05 workflows: declared STDERR or SAMPLESIZE scheme, allelic or gene units, per-study and post-meta genomic control, overlap, heterogeneity and pooled frequencies. The 24 positive roles retain individual source settings and unresolved details. Seven explicit 2011 edition reports are not historical-runtime reproductions; a shared 2020 label does not establish the author binary or command. Independent native inverse-variance and signed-Z mathematics remain separately scoped. No whole-tool parity or paper reproduction is claimed.

SKIP3: dependent analysis is skipped for a missing or forbidden permitted runtime, reference or platform. Supply the named prerequisite and retry NEW output, or leave that analysis skipped with its cause and recovery action. FAIL2: no complete result is admitted, including original errors with exit zero. Keep inputs, partials and diagnostics, correct the stated cause and retry NEW output. Require the workflow completion marker and successful verification. Never silently change identifiers, drop contributors, repair NaN/Inf or floor P values. Original METAL source, archives, binaries, notices and author examples remain private because redistribution is restricted. Public evidence views are not standalone admitted execution bundles. Keep complete private stores with their matching frozen reader; do not refresh old fingerprints. The public 0.4.0 release predates this source-build adapter.

Read [the METAL source crosswalk and workflow guide](../METAL_CATALOG_INTEGRATION.md). Twenty-four positive uses are individually reviewed; unreported schemes and author settings remain unknown. No observation is added or removed. No deployment or release is part of this admission.

<details><summary>Catalog before METAL admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## LDAK: qualified workflows and corrected source roles

250 papers, 446 named families, 2,695 paper-tool observations, 1,266 individually reviewed positive uses and 1,429 awaiting individual review. There are 129 new scoped integrations (24 native Java and 105 upstream), 259 missing families and 132 integrations including three existing adapters. The frozen 2023-10-23..2026-10-23 cohort is unchanged. The full semantic review and implementation goal remains open.

Original LDAK 5.2 SumHer with complete supplied tagging, explicit inflation/solver/allele/cutoff/liability choices, and optional thinning plus one-kinship REML alpha grids. Native Java FP64 independently recomputes every kinship entry and checks declared liability conversion; thinning audits check set handoff, and SumHer/REML are fitted by the captured original engine. Exact runtime/license/input/output capture, 48-class method identity, independent directory verification and genuine replay. Author binaries, reference snapshots, unreported grids, genotype coding and biological results are not inferred. Missing/forbidden prerequisites mean SKIP3 and dependent analysis skipped. FAIL2 admits no complete result, including original errors with exit zero; retain diagnostics and retry NEW output. Five positive source roles are distinct from the excluded P245 background/prior-work context. The P238 benchmark does not establish its LDAK edition, model or command. See LDAK_CATALOG_INTEGRATION.md.

SKIP3: dependent analysis is skipped for a missing or forbidden permitted runtime, reference or Linux x86_64 execution environment. Supply the named prerequisite and retry NEW output. FAIL2: no complete result is admitted, including original errors with exit zero. Read FAILURE.txt, WARNINGS.md, DIAGNOSTICS.tsv and both original consoles; retain inputs and partials, correct the named cause and retry NEW output. Require exit 0, COMPLETED.properties and successful verification. Original SumHer tutorial substitutions (18 zero statistics and four tagging floors) require explicit allow-recorded or are refused under forbid; they are not silent native repairs. Keep earlier bundles with matching readers and never refresh old fingerprints. Author binaries, reference snapshots and unreported settings are not inferred. Legacy SnpEff evidence/software retains its separately recorded private academic noncommercial and redistribution restrictions.

P238 is added as an under-specified current-study comparator; P245 is excluded from positive uses and retained in the source census as background/prior work. Five positive roles and one negative/context decision are individually reviewed. Read [the source crosswalk and current workflow guide](../LDAK_CATALOG_INTEGRATION.md). No website deployment or release is part of this admission.

<details><summary>Catalog before LDAK admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## LDSC: reviewed roles and native unpartitioned scope

250 papers, 446 named families, 2,695 paper-tool observations, 1,261 individually reviewed uses and 1,434 awaiting individual review. There are 128 admitted new scoped integrations (24 native Java, 104 upstream), 260 missing families and 131 integrations including three existing adapters. The frozen 2023-10-23..2026-10-23 cohort/window is unchanged; full semantic review and implementation remain open.

Native Java prepared unpartitioned observed-scale Hsq and two-trait RG/Gencov through ldsc-tools h2/rg, selected CBIIT 3.0.2 numerical-core behavior. Explicit intercepts, one/two-step masks, sample sizes/reference M, fixed-stage-weight and ratio jackknives, full row/block/weight diagnostics and no-result statuses are qualified. This is one scoped native family, not complete LDSC software or 42 reproduced papers. Munging, allele/reference preparation, LD-score generation, liability conversion, stratification, multivariate/wrapper-specific behavior and author historical settings remain separate. The 42 reviewed roles distinguish direct analyses, Genomic SEM/gsMap/CELLECT methods and two reused-resource roles. No original binary is inferred from a method mention. Build current source; released 0.4.0 lacks these commands.

SKIP3: skip dependent analysis for unavailable/forbidden input or prerequisite; supply the named permitted resource and retry NEW output. FAIL2: admit no complete result on invalid input, source, numerical, capacity or integrity checks. For RG, preserve component fits and distinct NA/NaN/raw diagnostics when correlation is unreportable. Read FAILURE.txt, WARNINGS.md and model.json; correct the named model/reference/population issue and retry NEW output. Never drop failed SNPs/blocks, force positive heritability, replace NA/NaN or clamp final estimates to obtain success. Explicit retain-raw changes the source range presentation only; it cannot repair invalid uncertainty. No Python installation is needed for the native workflows.

P019/P092 are added, P151 comparison-only is removed and P177 remains excluded. P220/P245 are resource reuse, not study execution. Read [the source crosswalk and current commands](../LDSC_CATALOG_INTEGRATION.md). No website deployment or release occurs in this metadata admission.

<details><summary>Catalog before LDSC correction/admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## Prism source correction: counts, scope and required actions

250 papers, 446 named families, 2,694 paper-tool observations, 1,219 individually reviewed uses and 1,475 awaiting individual review. There are 127 admitted scoped integrations (23 native Java and 104 upstream), 260 missing families, and 130 integrations including three existing adapters. Full semantic review and implementation remain open.

The five P215 Prism paragraphs support one new paper-tool observation, one individual review and four supporting pointers. The source specifies two-sided unpaired t-tests of replicate-average measurements and IHC comparisons; broader genomic paragraphs list statistical software without assigning specific operations. The word latest does not recover a numeric Prism edition. Variance assumptions, complete contrast/outcome families, historical settings and author data remain unresolved. Native Java statistical components do not establish a complete Prism replacement or paper reproduction. No implementation badge is added.

SKIP3: skip dependent analysis when a required permitted source, runtime, license, download, installation or execution is unavailable/forbidden. Supply the named permitted prerequisite and retry NEW output. FAIL2: admit no complete result on source, input, numerical, capacity or integrity failure. Preserve complete inputs, warnings, logs, partials and historical evidence; resolve the named cause and retry NEW output. Never repair identifiers, remove failed observations, substitute author versions or refresh historical fingerprints to force success.

Read [the source correction and current method guides](../PRISM_SOURCE_CATALOG.md). No website deployment or release is performed by this catalog correction.

<details><summary>Catalog before the P215 source correction (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## SnpEff: scope, warnings and required actions

**Available from current source:** `snpeff-tools run`, `verify` and genuine `replay`. Released v0.4.0 lacks these commands. Read [commands and scope](../SNPEFF_WORKFLOWS.md).

**SKIP3:** skip dependent analysis when the exact permitted runtime/reference is missing or installation is forbidden; supply it and retry NEW output. **FAIL2:** admit no complete result. Original exit0 is insufficient: retain and inspect `FAILURE.txt`, observed warning counts, `diagnostics.tsv` and `original.stderr`; correct the named cause without repairing bundles or refreshing historical hashes. **Legacy restrictions:** private academic noncommercial use; do not redistribute legacy runtimes or containing evidence without required permissions. **Observed human-reference diagnostics:** 1,871 annotation rows retained original transcript/realignment diagnostics; zero ERROR rows. Review transcript warnings before downstream interpretation. The selected legacy build is not the authors' original binary, and whole-paper reproduction is not established.

**Current cohort:** 250 papers, 446 families, 2693 observations, 1218 reviewed uses and 1475 unreviewed. One scoped SnpEff upstream family brings the total to 127 new integrations (23 native/104 upstream), 260 missing; 130 including three existing adapters. Full semantic review and implementation remain open.

<details><summary>Checkpoint before SnpEff admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## Snakemake: scope, warnings and required actions

**Available from current source:** original local `snakemake-tools run`, `verify` and `replay`, plus the separate native `benchmark` component. Released v0.4.0 lacks the new workflow commands. Read [commands and scope](../SNAKEMAKE_WORKFLOWS.md).

**SKIP3 / FAIL2:** install only where permitted. Missing/forbidden runtime, provider, cache or filesystem prerequisites skip the dependent analysis; restore the named permitted prerequisite or leave it skipped. Other failures admit no complete result. Preserve source inputs, raw outputs, original diagnostics, invalidated markers and every failed attempt; correct the discrepancy and retry NEW output. Never substitute editions, relocate an installed Conda prefix or refresh historical hashes. Verification establishes captured consistency, not authenticity or biological accuracy.

**Current cohort:** 250 papers, 446 families, 2693 observations, 1214 reviewed uses and 1479 unreviewed. Adding one scoped Snakemake upstream family brings the total to 126 new integrations (23 native/103 upstream), 261 missing; 129 including three existing adapters. P190 is pipeline-code availability, not evidence that its reported analyses used that pipeline. Full semantic review and implementation remain open.

<details><summary>Checkpoint before Snakemake admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## PoPS: scope, warnings and required actions

**Available:** native Java PoPS 0.2 ridge/OLS (`pops-tools`) and explicit original 0.1/0.2 workflows (`pops-original-tools`). Build current source; released v0.4.0 lacks these commands. Read [scope and commands](../POPS_CATALOG_INTEGRATION.md).

**SKIP3 / FAIL2:** install dependencies only where permitted. Missing/forbidden prerequisites skip dependent analysis; supply the named permitted setup or leave it skipped. Other failures admit no complete result. Retain raw reports, inputs and diagnostics; correct the named cause and retry NEW output. Never silently substitute versions/methods, thin data, repair nonfinite values or refresh old fingerprints.

**Scientific limitations:** source convergence warnings reject finite fits. Original 0.1 single-feature failure is retained; empty selection may give a control-only model. Munging/selection are preparation, not fitted models. Published-score reuse in P220/P236 and benchmarking in P153 do not establish new PoPS fits or software versions. Unreported author settings must remain unresolved.

**Current cohort:** 250 papers, 446 families, 2692 observations, 1209 reviewed uses and 1483 unreviewed. One scoped native PoPS family gives 125 integrations (23 native/102 upstream), 262 missing; 128 including three existing adapters. The mixed-case P236 observation is added and P239 membrane-lipid POPS is excluded. Whole-paper semantic completeness and the full implementation goal remain open.

<details><summary>Checkpoint before PoPS admission (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## LDpred2: scope and required actions

**Native and original methods:** native Java inf/grid plus original bigsnpr1.12.2/selected1.12.4 auto are available through `ldpred2-tools`. LDpred1 is unsupported. Build current source; frozen v0.4.0 downloads lack the command.

**Finite is not converged:** the large original-auto control retained3finite chains with materially different causal-fraction estimates. Inspect paths and establish stability/selection before interpreting or combining weights. No automatic pooling or biological validation is supplied.

**Paper settings:** P074 uses actual estimated heritability times0.7/1/1.4; never infer actual h2=1.4. P109 reports1.12.4 but its author commit is unknown. P125 uses auto with UKB European LD; synthetic pair LD is not that resource. P128/P205 inf/grid/auto choices remain unresolved: skip paper-specific execution until resolved rather than choosing project defaults.

**SKIP3 / FAIL2:** unavailable or forbidden prerequisites skip dependent analysis. Install only where allowed, otherwise leave it skipped. Other analysis, verification or recording failures admit no complete result. Retain raw inputs, failed runs and original objects; correct the named cause and retry NEW output. Never repair source nonfinite effects or refresh old fingerprints.

**Current cohort:**250papers,446families,2691observations,1203reviewed uses and1488unreviewed. This adds one scoped native family:124integrations (22native/102upstream),263missing. Five LDpred2 source roles are reviewed; four reviews are new and one is updated. Whole-paper semantic completeness and the full implementation objective remain open.

Read [LDpred2 scope and commands](../LDPRED2_CATALOG_INTEGRATION.md). Current cumulative verifier: `python -B tools/literature/ldpred2_catalog/catalog.py --verify --catalog-parent-checkout /trusted/clean-070ddea4 --previous-parent-checkout /trusted/clean-1a9ff82 --baseline-checkout /trusted/clean-357c9301 --out build/NEW-check`. Add `--rescan-sources` for every frozen primary XML. Old verifiers retain their original source and metadata scope.

<details><summary>Checkpoint before LDpred2 admission (historical)</summary>

# P074 disease-label erratum

P074 studies aortic stenosis. The prior PRS-CS summary incorrectly expanded AS as ankylosing spondylitis; one review and matching observation are corrected. Historical metadata and the unadmitted LDpred2 draft are retained. Estimators, numerical results, version labels, LD/tuning designs and all tool/review counts are unchanged. This correction adds zero implementation credit. Later LDpred2 source/catalog admission and the full250-paper implementation goal remain open.

Read [the source correction](../P074_PRS_DISEASE_ERRATUM.md). Current metadata-only check: `python -B tools/literature/ldpred2_primary/erratum.py --verify --out build/NEW-p074-check`. Historical cumulative verifiers below retain their original scope.

<details><summary>Catalog checkpoint before this disease-only correction (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

## Sambamba: current scope, warnings and required actions

This source catalog contains 123 new scoped integrations (21 native, 102 upstream), 126 including existing adapters, with 264 missing families. The fixed 250-paper corpus now has 446 families, 2691 observations and 1199 reviewed uses; 1492 uses and paper-wide semantic completeness remain open. One missed declaration is added; no unrelated review or scientific output is replaced.

**Build current source.** The published v0.4.0 assets are frozen and do not contain this new command. Run `./gradlew executableJar` from this source checkout, then use `java -jar build/cli/omicsmatic-0.4.0.jar sambamba-tools --help`. Supply the exact permitted Linux runtime and an explicit request; use genuine `--verify` replay before accepting a run. A metadata readback is not fresh scientific computation or genuine runtime replay.

**Unsupported declared edition:** P082 lists 0.6.5; its operation is unresolved. Do not substitute 0.6.6. Skip that paper-specific analysis until its operation and a matching profile are validated.

**Original 0.6.6 failures:** retain score-overflow failures and inconsistent original index metadata. No affected original analysis/index is accepted. Rebuild a separate index with native Java and audit the exact pair; explicitly select it downstream. For overflowing reads, use a separately qualified permitted edition/tool for a new analysis or skip. Do not trim reads, change qualities or silently replace a sidecar.

**SKIP3 / FAIL2:** a missing or forbidden prerequisite skips dependent analysis until the named permitted setup is supplied. Any analysis, verification or recording failure admits no complete result. Preserve inputs, failures and raw consoles; correct the named cause and retry NEW output paths. Native Windows skips the original Linux analysis profile. All preceding exclusions, licenses and source restrictions remain applicable, including the user's Cell Ranger/ARC exclusion. Whole-tool, author-environment, biological and whole-paper validity remain unqualified; the full 250-paper objective remains active.

Read [Sambamba commands, scope and recovery](../SAMBAMBA_CATALOG_INTEGRATION.md). Current cumulative verifier: `python -B tools/literature/sambamba_catalog/catalog.py --verify --parent-checkout /trusted/clean-1a9ff82 --baseline-checkout /trusted/clean-357c9301 --out build/NEW-catalog-check`. The original gates stay unchanged; use the separately reviewed source transition and the required retained primary cache. Add `--rescan-sources` for the full frozen primary corpus.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## Native TPMCalculator: warnings and required actions

**250 papers, 446 named families, 2,690 observations and 1,197 reviewed uses; 1,493 uses await review.** The fixed 2023-10-23 through 2026-10-23 corpus remains 71 Nature, 104 Nature Genetics and 75 AJHG papers. The full semantic review and implementation goal remains open.

**122 scoped new integrations: 21 native Java subsets and 101 upstream workflows; 125 including three existing adapters. 265 named families remain missing.** TPMCalculator adds one native family. Newly catalogued iDEP remains missing, so the missing-family total is unchanged. P050's two source-specific reviews distinguish transcript quantification/normalization with TPMCalculator from DESeq2 differential expression within the iDEP.96 web interface. iDEP receives no runtime or implementation credit.

**P050 does not report the TPMCalculator version, options, exact GTF or output selection.** The explicit project comparison uses tag0.0.4, whose original executable prints0.0.3; no author edition is inferred. The tag0.0.6 quantification-source equivalence check is not an executed0.0.6 binary comparison. Preserve the literal iDEP.96 without normalizing it to a source release or DESeq2 version. Its exact edition, license, deployed snapshot and runtime remain unqualified. DESeq2 defaults in that interface do not establish TPMCalculator options. Strand-specific library preparation is not a TPMCalculator strand setting.

**Native counting retains the original source behavior.** Both mates count separately; no strand filtering is inferred. Literal -AS gene exclusions, unusual CIGAR/block assignments, bounded gene scans, partial splice updates, GNU gene order, repeated-transcript behavior, unsigned coordinates and float bridge TPM remain observable. Nonfinite values are retained. Source tables use six significant digits and the declared -nan token; complete raw IEEE state and semantic NaN classification remain separate. Inspect WARNINGS.md, WARNINGS.json and products/CONDITIONS.json before interpretation. Do not silently repair identifiers, annotations or NaN/Inf.

**SKIP3 skips dependent analysis** for a named missing/forbidden input, exact Java/dependency implementation or output prerequisite. Supply that permitted requirement and retry NEW output paths. If access or installation is forbidden, leave the dependent analysis skipped. Analysis downloads and installs nothing; the worker is Java and invokes no original counting program. Use Java17+ and the exact HTSJDK5.0.0 transport supplied in the self-contained application or declared dependency JAR. The library-only JAR requires that dependency on its classpath.

**FAIL2 admits no complete result**, including malformed inputs, runtime/capacity failures, changed inputs, replay mismatch and recording failure after native computation returns. Preserve originals and partials. Read FAILURE.json, failure-trace.txt, WARNINGS.md and complete worker/stdout.bin and worker/stderr.bin when present. Resolve the named cause and retry NEW paths. Only final COMPLETED.json with operation run and result_admitted true admits an analysis; worker/RETURN.json and partial tables do not. A verification marker records a replay, not another analysis. Existing outputs are rejected and preserved.

The qualified synthetic scope includes141 focused tests,64 original table cases and full captured-input replays per host, nine public failure controls per host, five cross-host replays each direction, and50,049 original numeric-formatting references. Windows Java25 and Linux Java21 were actually exercised; the self-contained JAR also passed five saved-bundle replays on each host. Verification freshly recomputes complete captured GTF/BAM files with the recorded implementation and compares semantic state/table bytes. Hash integrity is not source authentication or biological validity. Heap, wall time, workspace and metadata limits are explicit operating capacities, not OS total-memory/disk quotas. Cell Ranger/ARC remain excluded; earlier source/license restrictions and failed/historical records remain retained. Whole-tool validity, biological accuracy and paper reproduction remain unqualified.

Read [native TPMCalculator commands and scope](../TPMCALCULATOR_CATALOG_INTEGRATION.md). Current cumulative entry point: `python tools/literature/tpmcalculator_catalog/catalog.py --verify --out build/NEW-check`; add `--rescan-sources` to check all250 primary XML files. Saved evidence checks do not repeat native scientific calls or establish biological validity. The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## MELODI Presto: corrected identity, warnings and required actions

**250 papers, 445 named families, 2,689 observations and 1,195 reviewed uses; 1,494 uses await review.** The fixed 2023-10-23 through 2026-10-23 cohort remains 71 Nature, 104 Nature Genetics and 75 AJHG papers. The full semantic review and implementation goal remains open.

**P169 uses MELODI Presto for literature triples, not the presto single-cell Wilcoxon/AUC R package.** The erroneous missing-family observation is replaced under the explicit canonical identity melodi-presto, with the old observation retained in the predecessor evidence. PRESTO-Tango in P038 is a plasmid kit; JST PRESTO in P157 is funding. Neither is another software use. The unrelated R source was downloaded for assessment only and was never installed or executed for this candidate. Existing unrelated R-dependency evidence from earlier workflows remains intact.

**121 scoped new integrations: 20 native Java subsets and 101 upstream workflows; 124 including three existing adapters. 265 named families remain missing.** The Java service adapter adds one upstream credit and no native analytic credit. Four omitted families are newly catalogued: OncoScore, oncoEnrichR, IntOGen and HaploReg. Seven new observations plus the corrected existing use receive source-specific reviews. The missing count rises because those omissions are now recorded. The IntOGen 2023 pipeline in P042 differs from P169's reuse of a driver resource released 1 February 2020 and restricted to COADREAD; HaploReg versions 4.1/4.2 and an unreported version belong to different papers. oncoEnrichR 1.4.2.1 is separate from Enrichr. These four families receive no implementation credit.

**The live server snapshot is unknown.** P169 accessed MELODI Presto on3April2024. Supply server_snapshot live-unversioned explicitly for a current query; historical snapshot requests are rejected rather than silently replaced. A current response does not establish novelty, absence of evidence, causal links, a historical database or the authors' original gene-list result. Full semantic triples, literature payloads and historical/failed responses remain private under their original data provenance; software licensing does not relicense them.

**SKIP3 skips dependent analysis** for a named missing or forbidden runtime, permitted networking, service/access or output prerequisite. Supply the permitted requirement, inspect the complete HTTP diagnostics and retry NEW paths; analysis installs nothing. **FAIL2 admits no complete result**, including bad requests, original Error-bearing responses, non-JSON replies, count mismatches, lower-bound/capped totals, truncated data and recording failure after a server return. Preserve all originals and partials. Read WARNINGS.md, FAILURE.json, HTTP.json and complete response.bin, resolve the named cause and retry NEW paths. Only final COMPLETED.json admits a recorded operation. Network transmission requires --allow-network and sends the explicit query terms to the recorded server.

The adapter preserves every original response field and byte, including numeric precision, unknown fields, nulls, identifiers and the sentence Elasticsearch count object. It does not turn error records into empty biological results. Verification rechecks saved integrity and response structure without rerunning the service; hashes do not establish server authenticity or recover an earlier database. Client fixture tests cover all three routes and actual transport/failure boundaries; the source-qualified service receipts distinguish successful live operations from retained failed attempts. Cell Ranger/ARC remain excluded; SingleR2.41 remains unresolved. Whole-tool validity, native analytic replacement, biological accuracy and paper reproduction remain unqualified.

Read [MELODI Presto identity, commands and recovery](../MELODI_PRESTO_SOURCE_AND_SERVICE.md). Current cumulative entry point: `python tools/literature/melodi_catalog/catalog.py --verify` with a NEW output path. Saved integrity checks do not rerun the service or recover a historical snapshot. The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## SPOTlight 1.0.3: warnings and required actions

**250 papers, 441 named software families, 2,682 observations and 1,187 reviewed uses; 1,495 uses await review.** The fixed 2023-10-23 through 2026-10-23 cohort remains 71 Nature, 104 Nature Genetics and 75 AJHG papers. Only the existing P051 SPOTlight implementation coverage note changes. Primary facts, source versions, settings and anchors remain unchanged. The semantic review and implementation goal remains open.

**120 scoped new integrations: 20 native Java subsets and 100 original upstream workflows; 123 including three existing adapters. 262 named families remain missing.** SPOTlight adds one upstream family credit and no native credit. The BD Rhapsody analysis pipeline remains missing. Spotlight Therapeutics is a company and the ordinary verb spotlight is not a software use.

**Original arguments are not guarantees:** in this pinned 1.0.3 source, model ns/std use the same native routine, min_prop does not filter proportions and extra arguments can be accepted without effect. The original return does not certify NMF convergence; an iteration-limited return remains possible. Original all-zero spots can return NaN. Inspect original diagnostics, retain all values and validate fitness for use. The paper's >=10% labeling is a separate downstream analysis decision with no inferred neutrophil column.

P051 reports SPOTlight 1.0.3 in two distinct deconvolution contexts (source paragraphs114/119). The selected original commit0a85246f93167f869de704166627fe6679fe03b5 declares that version and contains its own C++ NMF/NNLS routines; the attempted Bioconductor1.0.3 archive returned404. This exact project source and R4.4.3 comparison environment do not establish the authors' exact commit, inputs, references, markers, settings, seed or environment. SingleR annotation and celldex reference retrieval remain separate operations.

**SKIP3 skips dependent analysis** for the named missing or forbidden exact source, runtime, Linux/network isolation or installation/download requirement. Supply that permitted requirement and retry NEW paths. Installation requires --allow-install; software networking additionally requires --allow-download. Analysis installs and downloads nothing. **FAIL2 admits no complete result**, including original errors, native crashes, altered captured inputs, missing status and postreturn recording failure. Read WARNINGS.md, FAILURE.json, original/R-status.json, all original conditions/RNG and both consoles. Resolve the stated cause, retain originals/partials and retry NEW paths. Only final COMPLETED.json admits a recorded operation.

Twenty-nine independent comparisons produced 20 complete returns and nine original errors. Complete original returns, attributes, intermediate models and RNG matched. All condition fields/calls and original native-origin frames were compared. Both complete C++ backtraces are retained; ASLR addresses and wrapper-dependent frames are not required to be byte-identical. Eleven actual Linux public guards, two Windows prerequisite skips, both public installers and both complete installed-runtime analyses passed. Matching errors never count as successful deconvolution. Full synthetic records and earlier failed attempts are retained. Saved-record readback differs from fresh scientific computation; neither establishes convergence, biological validity, whole-tool validity or paper reproduction.

P233's SingleR2.41 remains unresolved and skipped. Cell Ranger/ARC remain excluded by user request. Earlier source, license and runtime restrictions remain in their guides and historical notices. The full250-paper goal remains open.

Read [SPOTlight source roles, commands and recovery](../SPOTLIGHT103_CATALOG_INTEGRATION.md). Current cumulative entry point: `python tools/literature/spotlight103_catalog/catalog.py --verify` with a NEW output path. This checks saved source/evidence; fresh computation is separate. The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## celldex 1.14.0: warnings and required actions

**250 papers, 441 named software families, 2,682 observations and 1,187 reviewed uses; 1,495 uses await review.** The fixed 2023-10-23 through 2026-10-23 cohort remains 71 Nature, 104 Nature Genetics and 75 AJHG papers. Paper identities, reported versions and primary settings remain unchanged. Only the existing P051 celldex implementation coverage note changes. The full semantic review and implementation goal remains open.

**119 scoped new integrations: 20 native Java subsets and 99 original upstream workflows; 122 including three existing adapters. 263 named families remain missing.** celldex adds one upstream family credit and no native credit. SPOTlight and the BD Rhapsody analysis pipeline remain separate missing families. ImmGen is a biological reference, and Celldex Therapeutics is a company, not another software use.

P051 reports celldex 1.14.0 and literally describes MouseRNAseq ImmGen reference profiles. Exact functions, snapshots, gene-ID options and the author environment are not established; the human-neutrophil heading and reference wording are retained. The source-built 1.14.0 target uses explicit R4.4.3/Bioconductor3.20 comparison dependencies, selected by the project. Reference retrieval, SingleR annotation and SPOTlight deconvolution are separate operations.

**Offline Hub retrieval needs explicit original LOCAL caller options and a complete cache.** Legacy/ontology and Ensembl paths can contact Hub services even with cached files under their unchanged defaults. Record ExperimentHub and AnnotationHub LOCAL=TRUE in the trusted request when local-only retrieval is intended. The adapter never silently changes those defaults. Original Ensembl conversion can warn and remove unmapped or duplicate mapped genes; read every original warning. Keep lazy-reference backing files at their recorded paths, or explicitly request the original realization option before calling the function.

**SKIP3 skips dependent retrieval** for a named missing or forbidden exact runtime, source, reference, installation, network-isolation or download requirement. Supply that permitted requirement and retry NEW paths. Runtime installation needs --allow-install; reference downloads separately need --allow-download. **FAIL2 admits no complete result**, including original errors, native crashes and recording failures after an original return. Read WARNINGS.md, FAILURE.json, original/R-status.json, complete conditions/RNG and both raw consoles. Resolve the stated input/filesystem cause, preserve all originals/partials and retry NEW paths. Only final COMPLETED.json admits the public operation; a leftover RDS or successful R exit is insufficient.

Sixteen comparisons with explicit LOCAL options produced 12 complete returns and four original errors; complete objects, conditions/RNG and independently materialized lazy assays matched. Earlier default-offline runs had seven returns and nine original errors, including five Hub failures, all retained without results. Twelve actual Linux public guards, two Windows prerequisite skips, both installer branches and both installed-runtime analyses passed. The fresh-download installed analysis started with an empty cache. These checks establish no whole-tool validity, biological accuracy or paper reproduction.

**Complete reference-data records remain local and unchanged.** Public source/receipt checks differ from full private-record readback and fresh computation. The complete private index identifies 4,469 retained files; no reference matrix is redistributed or assigned the software's license. Use the documented permitted inputs/runtime to repeat the controls. P233's SingleR 2.41 remains unresolved and skipped; Cell Ranger/ARC remain excluded by user request. Earlier source, license and runtime restrictions remain in their guides and historical notices.

Read [celldex source roles, commands and recovery](../CELLDEX114_CATALOG_INTEGRATION.md). Current cumulative entry point: `python tools/literature/celldex114_catalog/catalog.py --verify` with a NEW output path. This checks saved source/evidence; fresh computation and private data checks are separate. The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## SingleR: warnings and required actions

**250 papers, 441 named software families, 2,682 observations and 1,187 reviewed uses; 1,495 uses await review.** The fixed 2023-10-23 through 2026-10-23 cohort remains 71 Nature, 104 Nature Genetics and 75 AJHG papers. The full semantic review and implementation goal remains open.

**118 scoped new integrations: 20 native Java subsets and 98 original upstream workflows; 121 including three existing adapters. 264 named families remain missing.** SingleR adds one upstream family across five explicitly selected releases. Four existing paper uses receive source-specific readings. Three newly identified P051 families, celldex, SPOTlight and the BD Rhapsody analysis pipeline, remain missing and receive no implementation credit. Similar company names, an ordinary verb, instrument-only descriptions and ImmGen biological references add no software credit.

**P233 literally reports SingleR 2.41; its identity is unresolved.** Requesting 2.41 produces SKIP3 and skips dependent analysis. Obtain original source/version clarification; do not normalize it to 2.4.1 or substitute another release. Elsewhere the papers report different SingleR releases and references for different analyses. Use each source-specific reading; do not borrow settings across contexts. Project comparison environments are not recovered author environments.

**SKIP3 skips dependent analysis** for missing or forbidden exact software, reference inputs, Linux execution, installation or downloads. Read the named requirement, supply that permitted requirement and retry NEW paths. The installer requires explicit permission flags; analysis installs and downloads nothing. Supply original query/reference objects, labels and intended caller settings. A skip is not an annotation or empty biological result.

**FAIL2 admits no complete result**, including original source errors, native crashes and recording failure after an original return. Preserve originals and partials. Read WARNINGS.md, FAILURE.json, original R-status.json and all raw consoles. Resolve the stated input/filesystem cause and retry NEW paths. Only a final public-runner COMPLETED.json admits the recorded analysis; a leftover RDS or successful R exit is insufficient. Original warnings, IDs, NA/NaN/Inf, conditions and RNG remain intact.

The qualified synthetic comparisons include 250 original controls: 232 complete returns and 18 original errors. Original errors remain errors, including unsupported arguments, label/gene mismatches and the tested custom-assay failure. Read the release-specific warning table before analysis. The first 1.2.4 dependency binary crashed even on finite row medians and remains unqualified; the selected profile rebuilds the same unchanged dependency release. Saved training pointers are records, not reusable live indexes. Whole-tool validity, biological accuracy and paper reproduction remain unqualified. The integration guide gives commands, tested scope, complete records and recovery steps. Cell Ranger/ARC remain excluded by user request; earlier source/license/runtime restrictions remain in their guides and historical notices.

Read [SingleR commands, source roles and recovery](../SINGLER_CATALOG_INTEGRATION.md). Current cumulative entry point: `python tools/literature/singler_catalog/catalog.py --verify` with a NEW output path. Fresh scientific replay is documented separately. The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## HICAT 1.0.9: warnings and required actions

**250 papers, 438 named families, 2,679 observations and 1,180 individually reviewed uses; 1,499 uses await review.** The fixed 2023-10-23 through 2026-10-23 cohort remains 71 Nature, 104 Nature Genetics and 75 AJHG papers. All paper identities, reported editions, primary settings, source anchors and uncertainties are unchanged. Only one existing P059 HICAT implementation coverage note changes, in its observation and review. The later HICAT predecessor mentions do not establish additional current HICAT analyses.

**117 scoped new integrations: 20 native Java subsets and 97 upstream workflows; 120 including three existing adapters. 262 named families remain missing.** HICAT adds one upstream family credit and zero native credits. The independent Java strict-cutoff selector is a component of this same family, not a second HICAT implementation. The full 250-paper review and implementation goal remains open. Scoped source controls do not establish whole-tool validity or paper reproduction.

P059 reports modified DoubletFinder in scrattch.hicat 1.0.9 and removal of cells with score strictly greater than 0.3. Equality is retained; the Java helper reports unavailable numeric comparisons as UNKNOWN without imputing scores. The 62 housekeeping genes describe a separate QC score, not an established doublet-scoring gene panel. The selected unchanged doubletFinder function comes from prepublication commit 24a7cd41cc6bdca0b624dc0a3cb74fbc9f75b9e4. The actual author commit, exact function, caller arguments, gene panel, seed and environment remain unknown. Project source/environment choices and synthetic inputs are not recovered author settings. Standard DoubletFinder pANN and BIGCAT marker-doublet detection are separate methods.

**Keep upstream source and runtime private.** HICAT DESCRIPTION labels GPL-3, while LICENSE contains different Allen Institute terms including a noncommercial redistribution restriction. Both are preserved without resolving the discrepancy. The project supplies its own adapter, source identities, synthetic scientific records and independently written Java comparison rule. It supplies no original HICAT source tree, archive, installed library, runtime binary or source-derived native scoring port. Complete native compilation consoles remain private and unchanged because their diagnostics contain source excerpts; the public receipt gives their complete hashes and paths. Complete original scientific objects, analysis conditions, RNG and raw analysis consoles remain in the public numeric/control records.

Twenty-six direct-original/worker controls have 14 complete returns and 12 original failures, including a 10,001-real-cell sampled-PCA control, dense/dgC/dgT inputs, odd neighbourhoods, literal/duplicate/colliding IDs and source failure boundaries. Both actual public installer branches and their installed-runtime analyses passed, as did 15 Linux public-runner guards and the Windows prerequisite skip. The packaged Java selector matches 17,697 literal R comparisons and 13,824 successful original control scores on Windows and Linux; its permanent project JUnit test passed. The 1,337 logical evidence files have 636 unique payloads and 36 qualified source identities. Two unchanged copies were accepted and six paired fabricated scientific copies rejected after logical inventory resealing; those tests do not claim ZIP-envelope resealing. Fresh replay regenerates every complete project request and compares complete original returns, conditions/errors and RNG. It performs synthetic scoring, not paper reproduction.

**Original errors remain errors.** Plotting fails on unqualified aes without ggplot2 attached and on the original misspelled artifical.doublet.score return with ggplot2 attached. Default plotting is FALSE. Original matrix-dimension errors at k=1/2 and singleton artificial cells, absent genes, zero artificial cells, fewer than ten real cells, NA/Inf counts and warning-as-error partial matching remain failures. A dense zero-count-column control fails while its sparse counterpart returns. No source repair, sparse-to-dense coercion, identifier correction or fallback is performed. An expected-error test passing does not admit a scientific result. Original help and native compiler warnings remain retained; unavailable native diagnostic totals are never assumed zero.

Use python3 tools/literature/scrattchhicat109/run.py with an exact completed private --runtime provider, a trusted --request RDS containing the original count matrix, explicit gene panel and whole RNG state, and a NEW --out directory. This is a Python source entry point and independent Java API, not a root Java CLI subcommand. The installer requires permitted Linux/WSL and explicit --allow-install. Add --allow-download only where permitted; otherwise provide both exact source archives and a complete permitted package cache. Analysis itself downloads and installs nothing. RDS requests are trusted R inputs, not a code sandbox.

**SKIP3 skips dependent analysis** when an exact required source, dependency, permission, installation, download or Linux execution is unavailable or forbidden. **FAIL2 admits no complete result**, including recording failure after the original operation returned. Only a final public-runner COMPLETED.json admits that recorded analysis. Preserve whole objects/conditions/RNG, IDs, NA/NaN/Inf and partials; read WARNINGS.md, FAILURE.json, original/R-status.json and all raw consoles. For source errors, error.message in the original status contains the unmodified R message. Supply the exact permitted prerequisite or resolve the named input/filesystem cause and retry NEW paths. A leftover RDS or successful R process is insufficient.

HICAT predecessor clustering, whole-package behavior and biological decisions remain unqualified. PyArrow remains a separate missing interface with P250's development-only 14.0.2 declaration. BIGCAT retains its two-profile scope, original harmonization/default failures, explicit caller choices and live-object limitations. Mapping retains prepared-reference scope and private dependency restrictions. Arrow's invalidated C++ build50 evidence remains unqualified. DoubletFinder SCT convergence and reported 3.0 remain unresolved. Cell Ranger/ARC stay excluded by user request. All earlier verifiers, scientific programs, evidence and hashes remain unchanged.

Read [HICAT source roles, commands and recovery](../HICAT109_CATALOG_INTEGRATION.md). Current cumulative entry point: `python tools/literature/hicat109_catalog/catalog.py --verify --rescan-sources` with all documented permitted providers and NEW output paths. The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## BIGCAT 0.0.5: warnings and required actions

**250 papers, 438 named software families, 2,679 observations and 1,180 individually reviewed uses; 1,499 uses await review.** The 71 Nature, 104 Nature Genetics and 75 AJHG papers, fixed 2023-10-23 through 2026-10-23 source window, paper identities and primary facts are unchanged. Only the implementation coverage notes for the two existing BIGCAT uses change. P058's edition remains unknown; P059 reports 0.0.5. Neither paper establishes its exact Git commit or complete caller environment.

**116 scoped new integrations: 20 native Java subsets and 96 original upstream workflows; 119 including three existing adapters. 263 named families remain missing.** This adds one upstream BIGCAT family credit and zero native family credits. The separately implemented Java marker-doublet helper is a bounded component of this same family. The full semantic review and 250-paper implementation objective remain open. Scoped operation coverage does not establish whole-tool validity or paper reproduction.

The adapter runs eight named original function roles across two explicit source profiles, with original Parquet/FBM/Annoy constructors, centroid cross-validation and constellation assembly. The 2023 snapshot bbfe5277de63c65a5342e43f3e1eeb1015755fc7 and 2022 snapshot 5134c0b0a107a724f7d1f091c23a73ab691b4a66 both report 0.0.5; they are project choices, not recovered author commits. The original 2023 harmonization indexing error is retained. The earlier R 4.1 profile supports tested three-dataset harmonization with explicit caller sets and original warnings, but lacks impute_cross_big. A single profile is not claimed to implement all eight roles successfully. No upstream source or dependency algorithm is patched.

P058's optional at-least-five-SPN selection follows integration at a caller-chosen hierarchy level. It is not a clustering parameter and does not reproduce later reciprocal taxonomy correspondence or the separate fewer-than-three-mapped-cells exclusion. P059 controls use the stated v2/v3 DE settings, source bins of 50,000 cells by 500 genes, fivefold 8,460-marker/534-TF/20-random-534 panels, and sequential coarse/fine FBM imputation partitions. Centroids use all training cells; a separate 240-training-cells-per-class control detects the source summary helper's unrelated 200-cell default. Gene identities, data, folds and unreported caller options are explicit project choices. Manual borderline-cluster review and biological results remain unqualified.

Twenty-five direct original controls produced 19 complete returns and six original failures without results, with 3,198 retained comparison fields. Complete conditions and RNG states remain intact. A nonzero 502-gene by 50,002-cell fixture exercises all four 500-gene/50,000-cell Parquet partitions, with independent reconstruction and mapping-distance checks. Fifteen original PDF pairs contain 18 pages per side with identical rendered pixels. The full 3,335-file logical evidence tree, both public installation records and 12 runtime/policy/recording guards are retained. Two unchanged semantic controls were accepted and 11 changed controls rejected after their integrity manifests were resealed. Six source failures remain failures; matching an error does not create an analysis result.

**Complete original objects and differences are retained.** FBM class-definition identities, cyclic plot environments and temporary Annoy paths can differ between processes. Scientific arrays, complete plot data, derived renders, FBM backing bytes and retained index payloads are checked independently. This does not establish whole live R-object or pointer identity. Original Annoy distances are Euclidean distances between L2-normalized vectors, not silently rewritten cosine scores. Source-produced blank plot pages, NA/NaN/Inf and warnings remain unchanged. Raw/native diagnostic totals are unavailable, never assumed zero; inspect all original conditions and raw consoles.

Use python3 tools/literature/scrattchbigcat005_workflows/run.py with an explicit --runtime provider, trusted --request RDS, --assets and NEW --out paths. This is a Python source entry point, not a bundled Java CLI command. The installer requires an explicit --profile and --allow-install; add --allow-download only where permitted, or supply the exact source cache and complete package cache. Both download-enabled and cache-only installations and actual analyses using their installed runtimes passed. The exact declared recipe-unpatched Arrow C++ build is required. Do not substitute a same-version build or mutate a sealed provider. RDS inputs must be trusted; the adapter is not a sandbox for arbitrary code.

**SKIP3 skips dependent analysis** if exact software, permissions, download, installation or execution requirements are missing or forbidden. **FAIL2 admits no complete result**, including a manifest or final-marker recording failure after R returned. Read WARNINGS.md, FAILURE.json, the original R status, manifests and every raw console. A leftover RDS or successful R return is insufficient; only a final COMPLETED.json admits the recorded operation. Preserve inputs, complete returns/conditions, literal identifiers, NA/NaN/Inf and available partials. Resolve the named prerequisite, input or filesystem cause and retry NEW writable output/workspace paths. No automatic source repair, identifier correction or runtime fallback occurs. See BIGCAT005_CATALOG_INTEGRATION.md for copyable commands and limits.

Other restrictions remain: modified HICAT 1.0.9 and PyArrow remain separate missing families. P250's PyArrow 14.0.2 is a development declaration with no established analysis operation. Mapping retains its prepared-reference-only scope and private noncommercial dependency restrictions. R Arrow's invalidated same-version C++ build50 evidence stays retained and unqualified; its missing-column trace retains the actual caller context. DoubletFinder SCT convergence and reported 3.0 remain unresolved. Cell Ranger/ARC are excluded by user request. Earlier runtime/source/stack/figure limitations remain recorded. All preceding scientific programs, evidence and hashes are unchanged.

Read [BIGCAT source roles, commands and recovery](../BIGCAT005_CATALOG_INTEGRATION.md). Current cumulative verification: `python tools/literature/bigcat_catalog/catalog.py --verify --rescan-sources --runtime2023 /permitted/bigcat-2023-provider --runtime2022 /permitted/bigcat-2022-provider --arrow-runtime /permitted/arrow-provider --mapping-runtime /permitted/mapping-provider --doubletfinder-runtime /permitted/DoubletFinder-provider --out build/literature-review/monocle-runtime/NEW-bigcat-catalog-check` (add `--wsl-distro NAME` on Windows). The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## R Arrow 12.0.1: warnings and required actions

**250 papers, 438 named software families, 2,679 observations and 1,180 individually reviewed uses; 1,499 uses await review.** The 71 Nature, 104 Nature Genetics and 75 AJHG papers, fixed 2023-10-23 through 2026-10-23 window and all primary facts remain unchanged. Only implementation coverage for P059's existing R Arrow use changes. P059 reports 12.0.1, Parquet expression chunks of 50,000 cells by 500 genes and pairwise cluster DEG queries. Its exact Arrow calls, storage schema, memory-map settings and query options remain unreported.

**115 scoped new integrations: 20 native Java subsets and 95 original upstream workflows; 118 including three existing adapters. 264 named families remain missing.** This adds one upstream R Arrow family credit and no native family credit. The full semantic review and 250-paper implementation objective remain open. This is selected Parquet workflow coverage, not the whole package or a reproduced paper.

The selected original R Arrow 12.0.1 workflow reads caller-declared local Parquet chunks into complete R data frames, or uses open_dataset with explicit lazy filter/select/arrange steps and collect. Thirteen direct original controls produced ten complete returns and three original failures, including a real 50,000-by-500 tabular fixture. Complete returns and RNG match; numeric payload checks include signed zero, NA/NaN and integer64 precision. The wide fixture is a project layout, not the authors' unknown sparse-matrix encoding. Sparse-matrix conversion, unknown paper settings, other interfaces and biological/paper reproduction are not qualified.

**Same version does not imply the same source build.** The required libarrow 12.0.1 h32ed672_2_cpu recipe declares no source patches. The earlier h0de2578_50_cpu candidate declares four backports and is blocked before R executes. Its old proof and frozen archive are retained with an overriding INVALIDATION.json; do not promote them or refresh their hashes. The official Apache source archive was independently checked (6,889 regular files), as were all 1,619 CRAN R source files and 13 loaded I/O/query functions. C++ binaries were not independently rebuilt. The reported C++ Git ID identifies a conda-forge packaging commit, not the upstream Arrow tag. The locked R 4.2.3/dplyr 1.1.4 profile is a project comparison environment, not an author environment.

**Complete original errors are retained.** Twelve controls have identical complete conditions. The missing-column error differs only in its complete trace field because bare-call and adapter caller contexts differ. All other fields, attributes, field order and error class/message/call agree. No condition field is removed or coerced to manufacture equality. Live Dataset/Table C++ pointers and live execution-context identity are not persisted. Raw/native diagnostic totals are unavailable, never assumed zero; inspect every raw console and original condition, including on success. The selected build lacks LZO; LZO-dependent input requires a separately permitted and qualified runtime.

Use python3 tools/literature/arrow1201/run.py --runtime /permitted/arrow-provider --request /trusted/request.rds --assets /local/parquet-assets --out /NEW/output. This is a Python source entry point, not a bundled Java CLI command. Use the documented installer with --allow-install and, only where permitted, --allow-download; cache-only installation requires the exact source archive and complete package cache. Both installer branches passed, along with five actual run/recording policy tests and a real UID-65534 permission-denial test. Two unchanged saved controls were accepted and twelve tampered controls rejected. Analysis never downloads, installs, repairs identifiers, substitutes a different edition or silently collects an unsupported Dataset query.

**SKIP3 skips dependent analysis** when required software, permission, installation, download or execution is missing or forbidden. **FAIL2 admits no complete result**, including recording failure after R returns. Inspect the exit code, WARNINGS.md, FAILED.json, FAILURE.json or FINALIZATION_ERROR.json and the raw consoles. Success requires exit 0, COMPLETED.json, the complete original-file manifest and no failure marker. A leftover RDS alone is not success. Retain original inputs, complete returns/conditions, literal IDs, NA/NaN/Inf and all available partials. Resolve the named prerequisite or filesystem cause and retry NEW writable paths. See ARROW1201_CATALOG_INTEGRATION.md and arrow1201/CATALOG_STATUS.md for current coverage and copyable recovery commands; the byte-preserved standalone README records the earlier pre-admission checkpoint.

Other restrictions remain: HICAT, BIGCAT and PyArrow remain separate missing families. PyArrow 14.0.2 is a P250 development declaration with no established analysis operation. Mapping retains its prepared-reference-only limits and noncommercial dependency redistribution restrictions. DoubletFinder SCT convergence remains unqualified despite source parity (3,706 original warnings, including 12 iteration-limit warnings), and reported 3.0 remains unresolved. Cell Ranger/ARC are excluded by user request. All prior scientific verifiers, evidence and hashes remain unchanged. Earlier runtime, source, stack-diagnostic and irrecoverable-figure limitations remain recorded.

Read [R Arrow source roles, commands and recovery](../ARROW1201_CATALOG_INTEGRATION.md). Current cumulative verification: `python tools/literature/arrow_catalog/catalog.py --verify --rescan-sources --runtime /permitted/arrow-provider --prior-runtime /permitted/mapping-provider --doubletfinder-runtime /permitted/DoubletFinder-provider --out build/literature-review/monocle-runtime/NEW-arrow-catalog-check` (add `--wsl-distro NAME` on Windows). The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## scrattch.mapping: warnings and required actions

**250 papers, 438 named software families, 2,679 observations and 1,180 individually reviewed uses; 1,499 uses await review.** The 71 Nature, 104 Nature Genetics and 75 AJHG papers, fixed source window and primary facts remain unchanged. Only implementation coverage for the two existing mapping uses changes. P058's edition remains unknown; P059 reports v0.2.

**114 scoped new integrations: 20 native Java subsets and 94 original upstream workflows; 117 including three existing adapters. 265 named families remain missing.** This adds one upstream mapping family credit and no additional native family credit. The independent Java dense L2 component is one bounded component of this family. The full semantic review and 250-paper implementation objective remain open.

The selected original v0.2 public run_mapping_on_taxonomy workflow maps against complete caller-prepared taxonomy and Annoy assets, with correlation distance and serial blocks. It supports dense and dgCMatrix queries. Eleven fresh original controls cover three hierarchy depths, bootstrap iteration behavior and source failures: seven complete returns and four original errors without a result. Returned values and RNG states use strict R identity; complete original conditions use strict identity or identical complete native-R serialization. No original condition field is deleted or coerced. The earlier live-pointer identity comparison remains failed and retained, including an independent original-versus-original failure. RDS cannot retain a live C handler pointer address or recreate its execution context; neither is claimed.

**Review all warnings and nonfinite values.** Zero expression retains 180 original analysis warnings and four package-load warnings. A complete original return is not biological validity. R handler totals do not enumerate every raw/native diagnostic; those totals are unavailable, never zero. Duplicate IDs, a single query cell, missing markers and an empty query retain their original failures. Do not rename identifiers, impute missing markers, suppress warnings or change historical hashes to obtain a passing result.

Use python3 tools/literature/scrattchmapping02/run.py --runtime /permitted/provider --request /trusted/request.rds --assets /complete/reference-assets --out /NEW/output. This is a Python source entry point, not a bundled Java CLI command. The permitted-download and cache-only public installers each completed fourteen steps in separate private runtimes. The selected R 4.2.3, BiocNeighbors 1.16.0 and actual Python 3.10.22 profile is a project comparison environment, not a recovered author environment. Original marker/reference discovery, the MapMyCells service, downstream paper-specific summaries, unreported settings and biological/paper reproduction are not qualified. Keep the scrattch.io/scrattch.vis runtime private under their redistribution restrictions; their code is not bundled in project evidence.

**SKIP3 skips dependent analysis** if exact software, permission, download, installation or execution requirements are unavailable or forbidden. **FAIL2 admits no complete result**, including terminal recording failure. Inspect the exit code, analysis-status.json, WARNINGS.md, MANIFEST.json and FINALIZATION_ERROR.json where present. A leftover RDS is not success. Retain original inputs, complete RDS values/conditions, raw consoles and available partials; resolve the named prerequisite or filesystem cause and retry NEW paths. Static inventories remain strict. Live workspace scans tolerate only removed temporary paths; permission errors remain fatal. Trusted RDS inputs and intact absolute Annoy index paths are required.

**Separate unresolved tools remain missing.** Installing HICAT/BIGCAT dependencies does not implement their paper workflows. The modified scrattch.hicat 1.0.9 score workflow, BIGCAT, R arrow and PyArrow remain separate missing families. P058's BIGCAT edition is unknown; P059 reports 0.0.5. R arrow 12.0.1 is distinct from Java Parquet/DuckDB; PyArrow 14.0.2 is a P250 development declaration with an unestablished analysis operation.

Other critical restrictions remain: DoubletFinder SCT convergence is unqualified despite source parity (3,706 original warnings, including 12 iteration-limit warnings); reported DoubletFinder 3.0 remains unresolved. Deposited author code and its syntax/legacy discrepancies remain unchanged. Cell Ranger/ARC are excluded by user request. Earlier scVelo editions, native stack diagnostics and irrecoverable historical figures retain their recorded limitations. All previous scientific verifiers, original evidence and hashes remain unchanged.

Read [mapping source roles, commands and recovery](../SCRATTCH_MAPPING02_CATALOG_INTEGRATION.md). Current complete verification: `python tools/literature/scrattchmapping_catalog/catalog.py --verify --rescan-sources --out build/literature-review/monocle-runtime/NEW-mapping-catalog-check --runtime /permitted/mapping-provider --prior-runtime /permitted/DoubletFinder-provider` (add `--wsl-distro NAME` on Windows). The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## DoubletFinder catalog update: warnings and required actions

**250 papers, 438 named software families, 2,679 observations and 1,180 individually reviewed uses; 1,499 uses await review.** The fixed 71 Nature, 104 Nature Genetics and 75 AJHG papers remain unchanged. Five existing DoubletFinder uses are reviewed. Five newly identified families add seven observations: scrattch.hicat, scrattch.bigcat, scrattch.mapping, R arrow and PyArrow. All five remain missing. P096's earlier Scrublet summary incorrectly said 0.0.2; its primary paragraph reports 0.2. This correction preserves the previous metadata and changes no selected runtime.

**113 scoped new integrations: 20 native Java subsets and 93 original upstream workflows; 116 including three existing adapters. 266 named families remain missing.** DoubletFinder adds one upstream family credit, with no additional native family credit for its three Java components. This is selected workflow coverage, not the whole tool, biological validity, a reproduced paper or completion of the 250-paper objective. The remaining MILTON requirements are explicitly queued for paper-wide scope/registry review.

**SCT convergence is not qualified.** The synthetic original control produced 3,706 original R warnings: 3,694 fractional-count warnings and 12 iteration-limit warnings, plus 17 messages. Optional glmGamPoi was absent and the original native estimator ran. Inspect complete original conditions and raw consoles; raw/native diagnostic totals are unavailable, never zero. Do not treat source-parity output as a converged SCT analysis. Do not round artificial counts, suppress warnings, change saved hashes or overwrite a qualified profile. Any estimator/dependency change requires a NEW runtime/output and fresh original controls.

Use python3 tools/literature/doubletfinder206/run.py --runtime /permitted/provider --request /trusted/request.rds --out /NEW/output. This is an explicit Python source entry point for unchanged original 2.0.6 R operations, not a bundled Java CLI command. Native Java DoubletFinder206 supplies modelHomotypic, findPk summaries and classification of existing pANN scores; it does not fit a new doublet model. The selected R 4.5.3 / Seurat 5.5.1 profile is a project choice, not an author environment. Use the documented installer only where permitted with --allow-install and --allow-download. Native Windows original runtime analysis/installation skips; use an explicitly permitted Linux/WSL provider.

**P059's modified scrattch.hicat 1.0.9 score > 0.3 workflow remains unimplemented. P096's reported DoubletFinder 3.0 edition remains unresolved.** Skip those dependent reported-method analyses. Deposited author code is retained unchanged under CC-BY-4.0. Its legacy _v3 calls, direct as.numeric pK conversion, unused homotypic-adjusted expected count and fixed metadata column require reconciliation. The selected 2.0.6 pK probe returns a factor, but the author's actual pK type is unknown. The deposited Scrublet Script_5.py has a syntax error at line 21 and was neither executed nor repaired; the paper's Boolean fusion is not established by Script_6.R. Do not substitute 2.0.6 for the literal 3.0 edition or silently repair author code.

**New families remain separate.** P058's BIGCAT edition is unknown; do not borrow P059's 0.0.5. P059 reports scrattch.mapping 0.2 hierarchical marker/centroid assignment; its exact calls and metric are unknown. P058 uses Hierarchical Approximate Nearest Neighbour mapping with an unknown package edition. P059's R arrow 12.0.1 loads chunked Parquet expression and queries DEGs; existing DuckDB support is not this R frontend. P250 declares PyArrow 14.0.2 for MILTON development, without establishing a specific analysis operation. Twelve ordinary figure-arrow mentions are classified as nonsoftware. Generic KNN, clustering, Java Parquet support and the DoubletFinder adapter do not qualify these distinct interfaces.

**SKIP3 skips dependent analysis** when exact prerequisites, download, installation or execution are unavailable or forbidden. Supply only permitted prerequisites and retry NEW paths. **FAIL2 admits no complete result**, including terminal recording failure. Read the exit code, analysis-status.json, WARNINGS.md and MANIFEST.json; a leftover RDS is not success. If recording is blocked, preserve the full console and FINALIZATION_ERROR.json where writable, resolve the named filesystem cause and retry a NEW writable directory. Retain original inputs, literal identifiers, NA/NaN/Inf, complete RDS objects, conditions/calls, raw logs and all available partial outputs. Never refresh historical hashes to admit changed evidence. Trusted RDS input is required. Complete object comparison needs the exact original R provider; a portable hash check alone does not qualify Seurat objects.

Other restrictions remain: Cell Ranger/ARC are excluded by user request; earlier scVelo editions, irrecoverable figures and velociraptor native stack diagnostics retain their recorded limitations. All earlier scientific verifiers and evidence remain unchanged. The full semantic review and implementation goal remains open.

Read [DoubletFinder commands, source roles and recovery](../DOUBLET_FINDER_CATALOG_INTEGRATION.md). Current verification: `python tools/literature/doubletfinder_catalog/catalog.py --verify --out build/literature-review/monocle-runtime/NEW-catalog-check --rescan-sources --runtime /permitted/provider` (add `--wsl-distro NAME` on Windows). The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

Current presentation verification: [velociraptor warning layout revision2](../VELOCIRAPTOR_CATALOG_LAYOUT_REVISION2.md). It preserves all scientific evidence, counts and source readings. Use `python tools/literature/velociraptor_catalog/ui_revision2.py --verify --out build/literature-review/monocle-runtime/NEW-wrapper-layout-check --rescan-sources` in the matching qualified checkout.

# 250-paper omics and GWAS toolbox catalog


## Original velociraptor R workflow: warnings and required actions

**Current catalog: 250 papers, 433 named software families, 2,672 observations and 1,168 individually reviewed uses; 1,504 uses await review.** The fixed71 Nature,104 Nature Genetics and75 AJHG papers remain unchanged. The existing P228 velociraptor reading retains its primary anchors, role, unknown author settings and uncertainties. Only implementation coverage changes; no paper, observation or review is added.

**112 scoped new integrations: 20 native Java subsets and 92 original upstream workflows; 115 including three existing adapters. 262 named families remain missing.** This adds one upstream velociraptor family credit and zero additional native Java credit. The full semantic review and implementation objective remains open.

Use python3 tools/literature/velociraptor120/run.py --request caller-request.json with an exact permitted original1.20.0 Linux/WSL provider and complete trusted R script. Original R preprocessing, all7 S4 signatures, conversion and declared scvelo0.3.3 backend remain original. Separate figures.py executes original R-only figure functions over supplied complete fits/projections without providing or initializing a Python fitting backend. These are source entry points, not bundled Java CLI commands. Install/download only where permitted with explicit flags and NEW paths; analysis installs nothing. Native Windows analysis and installation skip.

**Original R native stack diagnostics remain unresolved.** Review every raw console and original condition. R handler counts are not universal raw/native/Python diagnostic totals; unknown totals remain unavailable, never zero.13 complete numeric comparisons cover3,732 nodes/2,617 atomic payloads/2,457,351 bytes without equality waivers.4 complete SVG/PNG pairs and8 serialized-graph replays matched original bytes;2 original named-coordinate errors remain failed analyses.36 controls and6 complete public examples passed. These establish selected integration paths, not the entire package, biological validity, convergence or paper reproduction. Graph environment/pointer identity and opaque RDS byte identity are not claimed.

**P228 does not report wrapper/Python editions, velocity mode or exact calls.** The selected R4.5.3/Python3.12.10/NumPy2.2.6/Pandas2.2.3/SciPy1.16.3 profile is a project choice, not recovered author settings. Preserve the Velocyto name beside a velociraptor URL as a source/link discrepancy. The native Java grid component computes neither RNA velocity nor latent time and adds no second family credit. Original named-coordinate DFrame failures are not repaired by renaming axes; separate positive streamline controls use unchanged original PCA coordinates and matching vectors.

**SKIP3 skips dependent analysis** for missing/forbidden prerequisites, installation, download or execution. **FAIL2 admits no complete result**, including final recording failures. Do not infer success from a leftover RDS or figure. Read exit code, analysis-status.json, WARNINGS.md and MANIFEST.json. If status cannot be saved, the console ends with FAIL2 and FINALIZATION_ERROR.json records failure where writable. If all records are blocked, preserve the full console, resolve the named filesystem cause and retry a NEW writable directory. Never overwrite historical evidence, drop failed cases, repair identifiers/NA/NaN/Inf or change saved hashes. Retain full RDS/value trees, graphs, conditions/calls, raw logs, available caller state and native temporary copies; live IPC streams and terminated process memory are not reconstructed. Trusted scripts run with account permissions; this is not an OS sandbox or total CPU/RSS enclosure.

Other restrictions remain unchanged: Cell Ranger/ARC are excluded by user request; printed scVelo0.24 remains unresolved; four historical direct-Python SVGs remain irrecoverable and the wrapper does not recover them. Earlier dependency/profile failures, within-original SciPy1.18.1 pseudotime variability, the failed first example comparator and earlier source revisions remain retained. The first frozen dossier remains in place; a separate current dossier captures stronger complete-example replay without refreshing historical hashes.

Read [velociraptor commands, source role and recovery](../VELOCIRAPTOR120_CATALOG_INTEGRATION.md). Validate with `python tools/literature/velociraptor_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-velociraptor-catalog-check --rescan-sources`. The full goal remains open.

<details><summary>Previous checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## Original scVelo workflow: warnings and required actions

**Current catalog: 250 papers, 433 named software families, 2,672 observations and 1,168 individually reviewed uses; 1,504 uses await review.** The fixed71 Nature,104 Nature Genetics and75 AJHG papers remain unchanged. Five existing scVelo observations were individually reviewed. The separately named velociraptor R wrapper adds one missing family, one observation and one review; it has zero implementation credit. Seven family-specific anchors occupy six distinct primary paragraphs.

**111 scoped new integrations: 20 native Java subsets and 91 original upstream workflows; 114 including three existing adapters. 263 named families remain missing.** This adds one upstream scVelo family credit and zero native Java credit. The full semantic review and implementation goal remains open.

Use python3 tools/literature/scvelo024025/run.py --request caller-request.json with an exact matching original0.2.4 or0.2.5 Linux/WSL CPU provider and complete trusted Python script. This is a Python source entry point, not a standalone JAR or root dispatch route. Install only where permitted using install.py --version 0.2.4 or --version 0.2.5 with explicit --allow-install --allow-download and NEW paths. Analysis installs nothing. Native Windows original execution skips.

**P070 prints0.24; its dependent reported-edition analysis remains SKIP3.** The exact PyPI endpoint returnedHTTP404; do not relabel it0.2.4. **P228 uses the separate velociraptor R interface, which remains missing and unqualified here.** Its selected original1.20.0 source declares scvelo==0.3.3; direct Python0.2.x providers do not qualify that R preprocessing/conversion/environment path. Neither wrapper nor Python author edition/mode is inferred. Preserve the Velocyto name paired with a velociraptor URL as a source/link discrepancy. P051's exact count-threshold keyword is unreported; min_shared_counts=30 is an explicit caller choice in the larger control.

**Review original NaN loss-history padding and every delivered warning/error.** Complete synthetic original-versus-adapter checks cover54 stages,2,124 arrays,25,165,036 elements,2,272 result files and10 figures at tolerance zero. The stochastic/PAGA and dynamical/latent-time examples retain160 cells/12 genes; two larger stochastic controls retain96 cells and select2,000 HVGs from2,100 input genes with50 neighbors/30 PCs. These are integration controls, not author settings, convergence, independent statistical validity or paper reproduction. Original scVelo suppresses UserWarning during import; zero delivered warnings is not absence of numerical issues. Visible, ignored and promoted warning policies remain distinct.

**Four earlier SVGs were overwritten and cannot be recovered. Original temporary paths are not durable evidence.** At archival review168 original analysis temporary directories and one unit fixture were unavailable; all13 recorded regular temporary-file copies/268,435,479 bytes remain verified in saved analysis bundles. Use native-temporary copies and retained node identities, not historical /tmp paths. Historical original_root_retained flags record presence at controller retention time, not later availability. The original pack worker stopped during final read-only rechecking; separate full archive/source recovery is retained without rewriting its incomplete history.

**SKIP3 skips dependent analysis** for missing/forbidden exact prerequisites, installation/download or execution. Supply only permitted requirements and retry NEW paths. **FAIL2 admits no complete result.** Retain all available original objects, NaN/Inf, raw worker reports, complete process.stdout/process.stderr, diagnostics/conditions.json, WARNINGS.md, analysis-status.json, MANIFEST.json, native-temporary-inventory.json and every SUPERVISOR_ERROR.txt, WORKER_DIAGNOSTIC_ERROR.txt or NATIVE_TEMPORARY_ERROR.txt. Unknown totals are unavailable, never zero: condition_counts_complete false and warning_review_required true. If recording is blocked, retain the complete console and resolve the named filesystem requirement. Never drop failed cases or change saved hashes. Trusted scripts run with account permissions; owned process-group and capacity supervision is not an OS sandbox or total CPU/RSS enclosure.

Other restrictions remain explicit: Cell Ranger and Cell Ranger ARC are excluded by user request; cell2location's reported0.7a0 remains unqualified by0.1.3; rstatix retains revision2 recovery, ggpubr retains failed/empty layer eligibility limits, and other existing tool restrictions are unchanged.

Read [scVelo commands, current source roles and recovery](../SCVELO_CATALOG_INTEGRATION.md). Validate with `python tools/literature/scvelo_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-scvelo-catalog-check --rescan-sources`. The full semantic review and implementation objective remain open.

<details><summary>Retained previous catalog checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## Original cell2location workflow: warnings and required actions

**Current catalog: 250 papers, 432 named software families, 2,671 observations and 1,162 individually reviewed uses; 1,509 uses await review.** The fixed cohort remains 71 Nature, 104 Nature Genetics and 75 AJHG papers, 2023-10-23 through 2026-10-23. Six existing cell2location observations were enriched from all nine named primary paragraphs; no paper or observation was added.

**110 scoped new integrations: 20 native Java subsets and 90 original upstream workflows; 113 including 3 existing adapters. 263 named families remain missing.** This adds one upstream cell2location 0.1.3 family credit and zero native Java credit. The full semantic review and implementation goal remains open.

Use python3 tools/literature/cell2location013/run.py --request caller-request.json. This is an explicit Python source entry point with a separate qualified private Linux/WSL CPU Python 3.9.25/Torch 2.0.1+cpu/scvi-tools 0.20.3/Pyro 1.8.6 environment, not a standalone JAR or root dispatch route. Download/install only where permitted using the separate install.py with explicit --allow-install --allow-download and NEW paths. Setup creates no global Python executable links. Analysis installs nothing. Native Windows original execution skips.

**P096 reports 0.7a0, which is not qualified by 0.1.3; dependent historical-edition analysis remains SKIP3.** Preserve the paper's raw-reference wording and the author's log_normalised filename uncertainty; a filename does not prove matrix transformation. Preserve the reported NMF range 5 to 30 and the author code np.arange(5,30), which generates 5 through 29. Other unreported author editions/settings remain unknown. No edition, covariate argument, aggregation operator, input layer or mapping-score field is silently substituted.

**Review every warning/error before using results.** The complete synthetic example retains 17 original delivered warnings and 5 warning/error log records, including undefined NMF diagnostic divisions and explicit CPU/JAX and headless plotting messages. All 647 retained scientific arrays/65,212 elements and 17 independently recorded stages matched direct upstream execution at tolerance zero; 684 result files, all NMF models and both factor settings remain retained. This is not convergence or biological validation. The older shared-object graph limitation and failed recorder/setup/verifier attempts remain preserved with their original scope.

**SKIP3 skips dependent analysis** for missing/forbidden runtime, provider, input, original symbol/dependency, installation/download or execution. Supply only permitted exact prerequisites and retry NEW paths. **FAIL2 admits no complete result.** Retain all original objects, full process.stdout/process.stderr, diagnostics/conditions.json, raw worker-status.json, SUPERVISOR_ERROR.txt, WORKER_DIAGNOSTIC_ERROR.txt, WARNINGS.md, analysis-status.json and MANIFEST.json. Unknown totals are unavailable, not zero, with condition_counts_complete false and warning_review_required true. If the OS prevents recording, retain the complete console and resolve the named filesystem requirement. Never drop failed cases or relabel a partial population complete. Trusted scripts run with account permissions; owned worker supervision is not an OS sandbox or total CPU/RSS enclosure.

Other restrictions remain: Cell Ranger and Cell Ranger ARC are excluded by user request; rstatix uses the qualified revision2 recovery supervisor; ggpubr retains failed/empty statistical-layer eligibility limits; QuPath retains edition/image/model limits; reported AllelicSeries1.1.2 remains unresolved; ImageJ distributions/plugins and unspecified palette assignments stay separate. This admission changes none of those families or their source roles.

Read [cell2location commands, source roles and recovery](../CELL2LOCATION_CATALOG_INTEGRATION.md). Validate with `python tools/literature/cell2location_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-cell2location-catalog-check --rescan-sources`. The full semantic review and implementation objective remain open.

<details><summary>Retained previous catalog checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## Current rstatix revision2 routing: warnings and required actions

**Current catalog: 250 papers, 432 named software families, 2,671 observations and 1,156 individually reviewed uses; 1,515 uses await individual review.** This update changes the existing rstatix workflow route and recovery instructions only. All 250 paper identities, all 2,671 observations, all 1,156 reviews and all six rstatix source readings remain unchanged. The fixed cohort is 71 Nature, 104 Nature Genetics and 75 AJHG papers, 2023-10-23 through 2026-10-23. Full semantic review and implementation remain open.

**109 scoped new integrations remain available: 20 native Java subsets and 89 upstream workflows; 112 including 3 existing adapters. 264 named families remain missing.** Supervisor revision2 adds zero family, native-method or review credit. Use python3 tools/literature/rstatix072_workflow_v2/run.py with the same exact request schema and a NEW output path. It uses the unchanged original rstatix0.7.2 worker and a permitted private Linux/WSL R4.5.3 provider; it is not a standalone JAR. Native Java one-way Levene remains separate. Canonical executable and root dispatch remain unchanged. Read RSTATIX_REVISION2_CATALOG.md and RSTATIX072_WORKFLOW_REVISION2.md for commands and recovery.

**Interrupted-worker diagnostics require review.** The historical supervisor correctly refused a truncated worker report but could omit WARNINGS.md and MANIFEST.json. Revision2 retains the raw malformed report, partial results, warning/inventory records and WORKER_DIAGNOSTIC_ERROR.txt. Incomplete warning, message and error counts are unavailable, not zero: JSON null, condition_counts_complete false and warning_review_required true. SUPERVISOR_ERROR.txt retains controller tracebacks. No raw report is repaired. Inspect every original condition and full process.stdout/process.stderr, correct the named cause and retry NEW paths.

**Filesystem and monitoring failures admit no complete result.** A disappearing temporary child directory no longer aborts monitoring; missing owned roots, persistent capacity violations and forbidden links still fail. If the OS or a blocked path prevents a warning/status/inventory file, the controller attempts other records independently and prints the named recording failure and required action to its complete console log. Preserve that log and every available partial file; resolve the filesystem prerequisite and retry NEW paths. Unwritable diagnostics cannot be guaranteed. Never treat an incomplete inventory as complete.

**SKIP3 skips dependent analysis** when matching source, runtime, provider, input, literal export/package, permitted installation/download or execution is unavailable/forbidden. Install only where permitted, supply exact prerequisites and retry NEW paths. Windows original execution skips; use native Linux/WSL Python/R. Analysis installs nothing; a READY provider is not an analysis result. Explicit ALLOW execution/trusted-code policies and trusted caller code are required. Account permissions are not an OS sandbox or total CPU/RSS guarantee; same-group supervision excludes child-created separate sessions. Cell Ranger and Cell Ranger ARC remain excluded by user request.

**FAIL2 admits no complete result.** Preserve complete/partial original objects, input identities, warnings/errors, raw malformed diagnostics, logs, inventories and status. Correct the named cause and retry NEW paths. All original warnings remain visible; warn=2 still fails. Early zero exit, missing/extra/truncated results, changed inputs, forbidden links, malformed counts and capacity violations refuse admission. Do not drop cases, repair original algorithms or label partial populations complete. Files/markers and saved hashes do not prove arbitrary-code scientific validity, authenticity, author-runtime equivalence or biological truth.

**Paper roles and editions stay literal.** All six existing rstatix readings and 12 named primary paragraphs are preserved. Five papers report0.7.2; P241 reports no edition or exact test. P054 literally prints wilcoxon_test, while selected0.7.2 exports wilcox_test: the missing literal export skips analysis, with no spelling repair. Author comparisons, pairing, variance assumptions, direction and correction families remain inputs; P032's test/correction method remains unknown. Original p-value rounding, full RDS objects, formulas, grouping, conditions and RNG behavior remain original R behavior. Selected R4.5.3/car3.1-5 differs from historical author profiles. No paper is reproduced.

**Qualification retains the full population and every failed attempt.** All248 original calls,250 declared result files,444 rows and5,664 table cells match direct original R and the predecessor at tolerance zero. All31 earlier controls plus8 malformed-report and2 blocked-recording cases pass:41 Linux workflow controls, one Windows refusal, seven Windows/Linux monitor controls, the complete seven-operation public example and four frozen-verifier refusals. The main evidence has5,185 members, both link identities, blocked empty-directory identities and all failed attempts; an auxiliary control archive is retained. Original worker/statistical sources and earlier scientific verifiers remain unchanged. This catalog gate executes no new original analysis or installation.

**Other retained restrictions still apply.** ggpubr original Computation failed in warnings refuse admission despite rendered files/zero exit; silent empty layers require caller eligibility checks. ggpubr uses separate R4.3.3 providers for0.4.0/0.6.0, not rstatix's R4.5.3 profile. QuPath0.5.1 H-DAB controls do not qualify other editions, fluorescence/proximity, RNAscope, registration or custom StarDist models. P204's reported AllelicSeries1.1.2 remains missing; candidate0.1.1.2 earns no reported-edition credit. Unknown wesanderson palettes/counts/MFOD1 mapping and separate ImageJ distributions/plugins remain unresolved. Read the retained guides for all earlier limits.

Read [current rstatix commands, unchanged source roles and recovery](../RSTATIX_REVISION2_CATALOG.md). Validate with `python tools/literature/rstatix_revision2_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-rstatix-revision2-catalog-check --rescan-sources`. Full semantic review and implementation remain open.

<details><summary>Retained previous catalog checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## Current ggpubr coverage: warnings and required actions

**Current catalog: 250 papers, 432 named software families, 2,671 observations and 1,156 individually reviewed uses; 1,515 uses await individual review.** All 250 exact primary XMLs were searched for ggpubr: nine paper-family uses and 12 named paragraphs. Eight uses gain source reviews; P040's existing observation and review remain unchanged. P241's Web resources link is not another analysis execution. The fixed cohort remains 71 Nature, 104 Nature Genetics and 75 AJHG papers, 2023-10-23 through 2026-10-23; no time extension was needed. Full semantic review and implementation remain open.

**109 new scoped integrations are available: 20 native Java subsets and 89 upstream workflows; 112 including 3 existing adapters. 264 named families remain missing.** ggpubr gains one upstream family credit for two separate original editions, 0.4.0 and 0.6.0. The Python source entry point runs the complete installed original namespace through the matching private Linux/WSL R 4.3.3 provider, original ggplot2 3.4.3 and original rstatix 0.7.2. It is not a standalone JAR or a new native Java ggpubr implementation. Canonical executable and root dispatch remain unchanged. Read GGPUBR_CATALOG_INTEGRATION.md and GGPUBR_WORKFLOW_DEVELOPMENT.md for exact commands and limits; earlier component guides retain pre-admission snapshots.

**Paper roles, versions and grouping remain literal.** P040/P054 report 0.6.0; P098/P101/P195 report 0.4.0; P058/P087/P231/P241 editions are unreported. Never infer a specific ggpubr function, plot, correction or figure assignment from a generic package list. P098 establishes violin plots; its nearby Wilcoxon statement does not name the implementing package. P101 explicitly assigns tests to base R/agricolae, not automatically to ggpubr. P195's nearby Mann-Whitney test is not specifically assigned to ggpubr. The selected R/dependency profile does not establish historical author-runtime equivalence. Pairing order, variance assumptions, comparison families, directions, label positions and complete scientific populations remain caller decisions. Coloring scatter points alone does not establish a group mapping for stat_cor. No paper reproduction is claimed.

**SKIP3 skips dependent analysis** when required source, runtime, provider, input, literal export/package, permitted download, installation or execution is unavailable/forbidden. Install only where permitted, supply exact prerequisites and retry NEW paths. Use a persistent permitted Linux/WSL installation directory; temporary providers can disappear between invocations. Windows original execution skips. Select the literal edition and matching provider; unsupported request editions and provider contradictions refuse admission. A READY provider is not an analysis result. Trusted R scripts require explicit ALLOW execution/trusted-code policies and run with account permissions, not an OS sandbox or total CPU/RSS containment guarantee. Owned-group supervision excludes child-created separate sessions. Cell Ranger and Cell Ranger ARC remain excluded by user request.

**FAIL2 admits no complete result.** Preserve exact inputs, every complete/partial output, full original plot/built/grob objects, all layer rows/columns, tables, conditions/errors/warnings, logs, manifest and status. Correct the named cause and retry NEW paths. Original ggplot Computation failed in warnings refuse admission even when direct R renders files and exits zero. Silent empty layers still require caller eligibility and expected-row checks; do not invent a correlation or p-value. Ordinary warnings remain visible and require review; original warn=2 still fails. Unknown condition totals from interrupted or truncated worker diagnostics are unavailable, not zero; retain the raw record and recovery report. Missing/extra/truncated files, early quit, changed inputs, symlinks and capacity violations refuse admission. Do not drop failed cases, repair source algorithms or label partial populations complete. File/marker checks do not independently prove arbitrary R-code or biological validity.

**Qualification retains full original evidence.** Each edition matched 79 direct-original cases: 54 plots, 25 tables, 416 table cells, 171,084 layer cells and all 134 SVG/PNG/TSV files, with 294 complete result files. All 72 Linux workflow controls, 2 Windows skips, 16 Linux setup refusals, 2 Windows setup skips, two complete public examples and four frozen-verifier refusal tests are retained. Full original RDS objects and construction PDFs remain available; opaque environment-pointer/RDS-byte parity and PDF clock-metadata parity are not claimed. Exact negative-test ZIP bytes are retained losslessly using the unchanged base archive plus deltas. Hashes establish integrity, not authenticity or whole-paper validity. This catalog gate executes no new original analysis or installation.

**Other retained restrictions still apply.** rstatix 0.7.2 uses a separate Linux/WSL R 4.5.3 profile; P054's literal wilcoxon_test is not silently repaired to wilcox_test, and native one-way Levene does not supply the full R workflow. QuPath 0.5.1 H-DAB controls do not independently qualify other editions, fluorescence/proximity, RNAscope, registration or custom StarDist models. P204's reported AllelicSeries 1.1.2 remains unresolved; candidate 0.1.1.2 earns no paper-edition credit. P054's wesanderson palette/count/MFOD1 mapping remain unknown. ImageJ plugins/distributions remain separate, and histogram matching is not an intensity-quantification method. Consult retained tool guides for all earlier limitations.

Read [ggpubr source roles, original workflow commands and recovery](../GGPUBR_CATALOG_INTEGRATION.md). Validate with `python tools/literature/ggpubr_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-ggpubr-catalog-check --rescan-sources`. The full semantic review and implementation objective remain open.

<details><summary>Retained previous catalog checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## Current rstatix coverage: warnings and required actions

**Current catalog: 250 papers, 432 named software families, 2,671 observations and 1,148 individually reviewed uses; 1,523 uses await individual review.** All 250 exact primary XMLs were searched for rstatix: six paper-family uses and 12 named paragraphs. Five uses gain source reviews; P040's existing observation and review remain unchanged. P241's Web resources link is not another analysis execution. The fixed cohort remains 71 Nature, 104 Nature Genetics and 75 AJHG papers, 2023-10-23 through 2026-10-23; no time extension was needed. The full semantic review and implementation objective remain open.

**108 new scoped integrations are available: 20 native Java subsets and 88 upstream workflows; 111 including 3 existing adapters. 265 named families remain missing.** rstatix gains one upstream workflow credit. Its explicit Python source entry point executes the complete unchanged original rstatix 0.7.2 namespace through a permitted private Linux/WSL R 4.5.3 provider and trusted caller R script. It is not a standalone JAR. The separate native Java one-way Levene API/executable requires no R; it does not supply the other rstatix functions or earn a second family credit. Canonical executable and root dispatch remain unchanged. Read RSTATIX_CATALOG_INTEGRATION.md and RSTATIX072_WORKFLOW_DEVELOPMENT.md for commands, source roles and recovery. Earlier component guides retain their pre-admission snapshots.

**Original-runtime and paper settings remain explicit.** Five papers report rstatix 0.7.2; P241's edition/test/design are unreported. Selected R 4.5.3/car 3.1-5 does not prove equivalence to historical author runtimes, including P054's R 4.2.3 to 4.4.0. P054 literally prints wilcoxon_test; original 0.7.2 exports wilcox_test. Missing literal exports skip dependent analysis; no spelling repair is inferred. Unknown correction families, variance assumptions, pairing order, comparison groups, one-sided direction and group-versus-all dependence must be supplied or resolved. P032's test/correction method is unknown. Original p-value rounding, adjustment, conditions and full RDS objects are preserved; generic native tests are not substituted. Native Levene only covers prepared one-way mean/median-centered vectors, not arbitrary R formulas, grouped operations or custom center functions. No paper is reproduced by this admission.

**SKIP3 skips dependent analysis** when required source, Java/R runtime, provider, input, download, installation, literal export/package or execution is missing/forbidden. Install only where permitted, supply the named prerequisite and retry NEW paths. A READY provider or source entry point is not an analysis result. The original workflow requires explicit ALLOW execution/trusted-code policies. Trusted R scripts run with account permissions, not an OS sandbox or total CPU/RSS containment guarantee; same-group worker supervision does not cover child-created separate sessions. Windows original execution skips; use the qualified Linux/WSL provider. Cell Ranger and Cell Ranger ARC remain excluded by user request.

**FAIL2 admits no complete result.** Retain exact inputs, every complete/partial result, original R object/error/warning, full logs, conditions, manifest and status; correct the named cause and retry NEW paths. Review every original warning in WARNINGS.md, diagnostics/conditions.json, full condition RDS and process logs. Warnings are not muffled; warn=2 still fails. Exit zero after early quit, missing/extra/truncated results, input changes, symlinks and capacity violations refuse admission. Do not drop failed cases or label partial populations complete. Scripts must propagate scientific failures and check their own objects before declaring completion; file/marker checks cannot infer validity of arbitrary R objects, nonfinite values or designs. Native Levene refuses unresolved deviation variance, while retaining the original near-perfect-fit warning and huge statistic in control evidence. Hashes establish integrity, not authenticity, historical runtime equivalence or biological validity. This catalog audit executes no new original analysis or installation.

**Other retained limitations still apply.** QuPath 0.5.1 H-DAB controls do not independently qualify fluorescence/proximity, RNAscope, registration, other editions or custom StarDist models. P204's reported AllelicSeries 1.1.2 remains missing; candidate 0.1.1.2 earns zero credit, and native burden components do not supply full COAST/SKAT-O or binary/discrete calibration. P054's wesanderson palette/count/MFOD1 mapping remain unknown; viridisLite/R graphics are separate. ImageJ distributions/plugins are separate, and histogram matching must not be used for intensity quantification. Consult retained checkpoint guides for earlier tool-specific restrictions.

Read [rstatix source roles, original/native commands and recovery](../RSTATIX_CATALOG_INTEGRATION.md). Validate with `python tools/literature/rstatix_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-rstatix-catalog-check --rescan-sources`. The full semantic review and implementation objective remain open.

<details><summary>Retained previous catalog checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## Current QuPath coverage: warnings and required actions

**Current catalog: 250 papers, 432 named software families, 2,671 observations and 1,143 individually reviewed uses; 1,528 uses await individual review.** All 250 exact primary XMLs were searched for QuPath: 12 paper-family uses and 16 named paragraphs. Eleven uses gain source reviews; P040's existing review is preserved unchanged. An acknowledgement and a downstream output-table paragraph do not establish additional image-analysis executions. The fixed cohort remains 71 Nature, 104 Nature Genetics and 75 AJHG papers, 2023-10-23 through 2026-10-23; no time extension was needed. The full semantic review and implementation objective remain open.

**107 new scoped integrations are available: 20 native Java subsets and 87 upstream workflows; 110 including 3 existing adapters. 266 named families remain missing.** QuPath gains one upstream workflow credit. The explicit standalone Java controller invokes the complete unchanged original QuPath 0.5.1 headless Groovy engine and its embedded Java 21.0.2. It needs a permitted private Windows/Linux x86_64 original provider, a trusted caller script and complete declared inputs/outputs. The canonical executable and root dispatch are unchanged. Read QUPATH_CATALOG_INTEGRATION.md and QUPATH051_WORKFLOW_DEVELOPMENT.md for copyable setup, execution and recovery commands.

**P009 and P040 report QuPath 0.5.1; other reported editions remain separate.** P020 reports 0.6.0, P049 0.4.3, P058 0.4.1 and P158 literally v.0.2.3 to v.0.4.3. Six other papers do not report an edition. Do not substitute 0.5.1 silently. The scientific controls cover six synthetic H-DAB jobs, 72 detections and all 13 complete portable exports per controller on Windows Java 21/25 and Linux Java 21. They do not independently qualify fluorescence/proximity, RNAscope puncta, image registration, custom classifiers or author pipelines. P158's custom StarDist extension/model is not supplied by the stock provider. P040's numeric stain vectors and author ROIs remain unknown, and its printed area-unit wording is retained. No paper is reproduced by this admission; no native segmentation port or whole-tool qualification is claimed.

**SKIP3 skips dependent analysis** when required downloads, installation, original runtime, source, provider, extension/model, display or execution are missing/forbidden. Install only where permitted; supply the named prerequisites, verify the complete native-platform provider and retry NEW paths. A READY setup record is not an analysis result. Source-only checkouts and controller JARs do not contain the original runtime/JRE. Groovy runs with account permissions and requires explicit trusted-code and execution policies. Cell Ranger and Cell Ranger ARC remain excluded by user request.

**FAIL2 admits no complete result.** Retain every input, full image/hierarchy/table, original returned object, condition, status, process log and failed case; resolve the stated cause and retry NEW paths. Review every original warning using WARNINGS.md, ORIGINAL_CONDITIONS.tsv and full logs. The controller requires original exit zero, no selected-format ERROR headers, exactly one completion marker and the entire declared result population. Do not admit partial outputs, drop blank/failed images or relabel a zero-exit logged error successful. Hashes establish integrity, not authenticity, independent statistical validity or biological correctness. This catalog audit executes no new original analysis or installation.

**Other retained limits still apply.** P204's reported AllelicSeries 1.1.2 remains missing; the separate 0.1.1.2 candidate earns zero credit, and selected native burden components do not supply full COAST/SKAT-O or binary/discrete calibration. P054's wesanderson palette/count/MFOD1 mapping remain unknown; viridisLite and R graphics remain separate. ImageJ distributions/plugins are separate, and histogram matching must not be used for intensity quantification. Consult the retained checkpoint guides for all earlier tool-specific restrictions.

Read [QuPath source roles, commands and recovery](../QUPATH_CATALOG_INTEGRATION.md). Validate with `python tools/literature/qupath_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-qupath-catalog-check --rescan-sources`. The full semantic review and implementation objective remain open.

<details><summary>Retained previous catalog checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## Current palette and allelic-series coverage: warnings and required actions

**Current catalog: 250 papers, 432 named software families, 2,671 observations and 1,132 individually reviewed uses.** Two newly recorded paper-family uses cover all 27 named primary paragraphs in the exact 250-source census. All 430 previous families, 2,669 observations and 1,130 reviews remain unchanged. The fixed cohort is 71 Nature, 104 Nature Genetics and 75 AJHG papers, 2023-10-23 through 2026-10-23; no time extension was needed. The full semantic review and implementation objective remain open.

**106 new scoped integrations are available: 20 native Java subsets and 86 upstream workflows; 109 including 3 existing adapters. 267 named families remain missing.** Only wesanderson gains new implementation credit here. Its native scalar 0.3.7 palette engine and explicit standalone executable have complete original controls. The separate original R provider needs its documented permitted R 4.5.3 runtime. The canonical executable and root dispatch are unchanged. Component guides retain their pre-admission qualification snapshots; this catalog records the later admission.

**P054 reports wesanderson 0.3.7 for MFOD1 ontology colors, but no palette, color count, category mapping or discrete/continuous call.** Do not infer these choices. The paper's R 4.2.3 to R 4.4.0 differs from the original reference R 4.5.3. Native scalar colors do not supply R graphics or general R-language coercion. The separately named viridisLite 0.4.2 gradients are not covered by this admission. Read WESANDERSON037_WORKFLOW_DEVELOPMENT.md and PALETTE_ALLELIC_CATALOG.md for exact operations and explicit commands.

**P204 reports AllelicSeries 1.1.2; the separately tested 0.1.1.2 candidate is not proven equivalent. The reported edition remains missing and earns zero credit.** The candidate runs unchanged original R exports, including full COAST/COASTSS/SKAT-O, in single-call or batch workflows. Native Java supplies selected summary burden components, not full COAST/SKAT-O. Quantitative-trait derivation does not establish binary/discrete calibration or ancestry robustness. Supplied effects/SEs, MAF, LD and annotations must already align; no author preprocessing, missing-LD assumption, 20K-gene timing or paper reproduction is inferred. Read ALLELICSERIES0112_BATCH.md and its provider instructions; explicitly choose this candidate only when appropriate.

**SKIP3 skips dependent analysis** when required downloads, installation, source, compiler, runtime, provider, display or execution are missing/forbidden. Supply only permitted prerequisites using the linked guides and retry NEW paths. Native palette generation needs Java, not R. Original AllelicSeries execution needs the ready private Linux/WSL R 4.5.3 provider. Cell Ranger and Cell Ranger ARC remain excluded by user request.

**FAIL2 admits no complete result.** Retain inputs, original returned objects/errors, all conditions, complete indexes, status and warnings; resolve the named cause and retry NEW paths. Review every original warning and justify or correct the input/model choice. A low-level scalar zero returned before association computation, an ambiguous zero, an original error or a nonfinite return is retained but unadmitted. A genuinely computed probability zero with explicit positive SEs is preserved. Failed batches retain successful entries but admit no complete batch. Do not remove failed genes or relabel a partial batch as complete. ImageJ distributions/plugins remain separate; histogram matching must not be used for intensity quantification. Hashes establish integrity, not producer authentication or biological correctness. This catalog audit executes no new original analysis or installation.

Read [current source roles, executable commands and recovery](../PALETTE_ALLELIC_CATALOG.md). Validate with `python tools/literature/palette_allelic_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-palette-allelic-check`; `--rescan-sources` checks all250 exact cached primary XMLs. Full semantic review and implementation remain open.

<details><summary>Retained previous catalog checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog


## Current image-analysis coverage and required actions

**Current catalog: 250 papers, 430 named software families, 2,669 observations and 1,130 individually reviewed uses.** Fifty additional ImageJ uses and one newly recorded Bleach Corrector use have individual primary-source reviews. The previous P040 ImageJ review and all 1,079 previous reviews remain unchanged. Fifty earlier extraction records are enriched with their complete original records retained as history; the other 2,618 observations are unchanged. The full semantic review remains open.

**105 new scoped integrations are available: 19 native Java subsets and 86 upstream workflows; 108 including 3 existing adapters. 266 named families remain missing.** The two new admissions are complete original ImageJ 1.54t core and selected original CorrectBleach 2.1.0/ImageJ 1.53t. A separate native Java histogram engine is part of the CorrectBleach admission, not a second tool credit. These are standalone development workflows; the canonical executable is unchanged. A broader plugin/software name census is still under individual review and is not included in these totals.

**ImageJ 1.54t does not supply Fiji distributions, ImageJ2, external plugins or paper-specific custom scripts.** P040 reports the selected core edition; other reported editions and ambiguous literals remain explicit. Fifty-one reviewed family uses are not 51 reproduced workflows. TrakEM2, Cell Counter, StarDist, Fast4DReg and other named components need distinct qualification. The original component guides retain their pre-admission qualification snapshots; this catalog states current admission.

**Histogram matching must not be used for intensity quantification.** P026 reports XY drift correction followed by Bleach Corrector, but no plugin edition, correction method, baseline or fit settings. The explicit 2.1.0 workflow offers original simple ratio, exponential-with-offset fitting and histogram matching; no method is inferred. Failed/nonfinite original corrections remain unadmitted. Two-point optimizer success is preserved without claiming model adequacy.

**SKIP3 skips dependent analysis** when the permitted exact runtime, display, provider, source, plugin, download, installation or execution is absent/forbidden. Supply documented prerequisites only where permitted and retry NEW paths. ImageJ core macros require full AWT and a working display; the selected CorrectBleach API workflow was tested headlessly. **FAIL2 admits no result:** retain complete inputs/images/models, WARNINGS.md, status and original process logs, resolve the stated cause and retry NEW paths. Cell Ranger remains excluded. Source hashes establish integrity, not producer authentication or biological correctness. No original image analysis or installation occurs during this catalog audit.

Read [current ImageJ/CorrectBleach roles and recovery](../IMAGEJ_CATALOG_INTEGRATION.md). The fixed cohort is 71 Nature, 104 Nature Genetics and 75 AJHG papers, 2023-10-23 through 2026-10-23; no extension was needed. Validate with `python tools/literature/imagej_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-imagej-check`; `--rescan-sources` reads all 250 exact cached primary XML sources. Full semantic review and the original implementation goal remain open.

<details><summary>Retained previous catalog checkpoints (historical)</summary>

# 250-paper omics and GWAS toolbox catalog

**Current checkpoint: 429 named software families,2,668 observations,1,079 reviewed uses.** The fixed 250-paper cohort contains 71 Nature, 104 Nature Genetics and 75 AJHG papers from 2023-10-23 through 2026-10-23; no time extension was needed. P040's Methods review identified 22 omitted names; a full 250-source census adds 186 paper-tool observations. Twenty-two P040 uses and two P082 author-inventory statements have individual reviews;162 other new summaries require individual review. Every prior 2,482 observation and 1,055 review is unchanged. The full semantic review remains open.

**103 new scoped integrations remain available:** 19 native Java subsets and 84 tested upstream adapters; 106 including 3 existing adapters. **267 named tools remain missing**, including the 22 newly recognized names. No badge is awarded by a name census or source review. Cell Ranger remains excluded at the user's request.

**Rphenograph 0.99.1 is separately available as a tested development candidate.** It includes complete original RANN/Jaccard/Louvain execution and native Java coefficients, complete model retention and prominent diagnostics. The paper reports0.1.1; that identity remains unresolved and missing. No automatic edition substitution, paper reproduction or manual annotation is claimed. Read [P040_SOFTWARE_REVIEW.md](../P040_SOFTWARE_REVIEW.md) for current source roles and candidate status. Component qualification guides and previous catalog checkpoints are retained versioned snapshots; current totals are stated on this page.

**SKIP3 skips only dependent analyses** if a required permitted runtime, license, download, installation or execution is unavailable or forbidden. Supply the documented exact provider on a permitted host. **FAIL2 admits no result:** retain complete inputs, WARNINGS.md, status, logs and unadmitted models; correct the named cause and retry NEW output. Acquisition-software roles require the corresponding instrument/vendor runtime; separately qualified downstream tools can use supplied data. No original analysis or software installation occurs during this catalog audit.

Current records: [inventory](tool-inventory.json), [papers](papers.json), [summary](summary.json), [warnings](WARNINGS.md). Validate with `python tools/literature/p040_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-p040-check`; add `--rescan-sources` to read all 250 exact cached XML sources. Historical generators must not overwrite this cumulative catalog. The full 250-paper implementation objective remains active.

<details>
<summary>Retained previous catalog checkpoints (historical)</summary>

# 250 paper omics and GWAS toolbox catalog

**Current checkpoint: 103 new scoped integrations**: 19 native Java subsets and 84 tested upstream adapters; 106 including 3 existing adapters. **245 named tools remain missing.** Cell Ranger remains excluded at the user's request. The full goal is active.

**Batchelor / FastMNN now has two qualified selected workflows.** P040 has original 1.29.0 fastMNN on complete prepared protein/log-expression data, with native Java factor/reconstruction checks. P051 retains the selected Monocle 1.3.7/Batchelor 1.20 reducedMNN integration. Read [BATCHELOR129_INTEGRATION.md](../BATCHELOR129_INTEGRATION.md) and [the FastMNN workflow guide](../FASTMNN129_WORKFLOW_DEVELOPMENT.md) for exact source candidates, setup, explicit method choices and limitations. The paper patches/calls/settings remain unknown; this is one scoped upstream admission, not whole-package or paper reproduction.

**Rphenograph is newly recorded and remains missing.** P040 reports 0.1.1 with k = 40 after correction; all four inspected official source commits report 0.99.1. Preserve the reported literal and discrepancy. No Rphenograph code was executed or qualified. Adding this missing tool offsets the Batchelor admission, so missing stays 245. Current use records retain every previous 2481 observation and 1054 review unchanged, then append one Rphenograph observation/review.

The fixed cohort contains **250 papers**: 71 Nature, 104 Nature Genetics and 75 AJHG articles from **2023-10-23 through 2026-10-23**. No time extension was needed. There are **407 named tools, 2,482 paper-tool observations and 1,055 reviewed uses**, with 378 main-article supporting pointers, four supplementary supporting pointers and one separately typed supplementary primary observation. Paper-wide semantic completeness is unproven.

**SKIP3 — skip dependent analysis if the exact permitted runtime, download, installation or execution cannot be supplied.** Setup and analysis are separate; use the documented helper only where allowed. Analysis installs nothing. Windows supports saved-result audits; original analysis requires permitted Linux/WSL and Linux paths.

**FAIL2 — no result is admitted on input, source, numeric, timeout, capacity or process failure.** Keep complete inputs, status, WARNINGS.md, original logs and any unadmitted RDS. Correct the named cause and retry a NEW output. Original unnamed-weight errors are preserved; a named batch_weights dictionary is an explicit different request. FACTORS checks all lazy model factors and zero reconstructed entries; ALL_VALUES additionally checks the full streamed reconstruction. Hashes establish integrity, not producer authentication.

Current records: [inventory](tool-inventory.json),[papers](papers.json),[summary](summary.json),[warnings](WARNINGS.md),[current selected Batchelor coverage](batchelor129-role-coverage.json). Verify this amendment with `python tools/literature/batchelor129_catalog/verify.py --out build/literature-review/monocle-runtime/NEW-catalog-check`; add `--rescan-sources` to read all 250 exact cached XML sources. The generic historical generators below do not reproduce this cumulative admission and must not overwrite the current catalog.

<details>
<summary>Retained prior catalog checkpoints and notices (historical)</summary>

# 250 paper omics and GWAS toolbox catalog

**Current checkpoint: 102 new scoped integrations**: 19 native Java
subsets and 83 tested upstream adapters; 105 including
3 existing adapters. **245 named tools remain missing.**
Cell Ranger remains excluded at the user's request. The full goal is active.

**Batchelor / FastMNN: two omitted roles are now catalogued.** P051 has a
tested selected Batchelor1.20 reducedMNN integration through Monocle1.3.7.
P040 FastMNN on imaging-protein data remains missing, so no new integration
badge is awarded. Read [BATCHELOR_INTEGRATION.md](../BATCHELOR_INTEGRATION.md)
for the precise distinction, setup, warnings and recovery actions. All2,479
prior observations and1,052 prior reviews remain unchanged.

**MALT complete DNA index building and original0.5.2 BlastN screening are now
available** through an owned standalone workflow with an explicit native
accession-mapping alternative and complete index handoff checks. Read
[MALT052_INTEGRATION.md](../MALT052_INTEGRATION.md) for exact prerequisites,
method choices and prominent SKIP3/FAIL2 recovery. The main pipeline version
and historical reference/query populations are not recovered. Historical
source-component notices remain retained; no whole-tool or biological credit.

**HOPS original extraction and candidate assessment are now available** through
a scoped standalone me_po workflow with explicit stock/complete profiles. Read
[HOPS_INTEGRATION.md](../HOPS_INTEGRATION.md) for setup, method choices and
prominent SKIP3/FAIL2 recovery. Historical source-only notices remain retained;
the badge does not automate biological authentication, recover author settings
or qualify MALT alignment/index creation or the historical databases.

**MaltExtract target extraction and original summary/damage output are now available**
through a scoped original1.7 standalone workflow. Read
[MALTEXTRACT_INTEGRATION.md](../MALTEXTRACT_INTEGRATION.md). The authors'
version/settings/resources remain unknown; manual assessment and the separate
bacterial rescreen remain separate operations. Canonical/released executables
are unchanged. Earlier MALT-family source-only notices below are historical;
this scoped badge does not qualify the whole package, MALT or HOPS.

The fixed cohort contains 250 papers: 71 Nature, 104 Nature Genetics and 75
AJHG articles from 2023-10-23 through 2026-10-23. No extension was needed.
There are **406 named tools, 2,481 paper-tool observations and 1,054 reviewed
uses**, with 378 main-article supporting pointers, four supplementary supporting
pointers and one separately typed supplementary primary observation.

The three MALT-family additions retain all 2,476 prior observations and all
1,049 prior reviews. MALT and HOPS have main-article anchors; MaltExtract's
source is the P002 supplementary DOCX. Its Word paragraph index 246 is
zero-based and includes empty paragraphs. It is not a main-JATS pointer.
The custom MALT version is 0.5.2 followed by superscript citation 61.

These additions grant no new whole-tool or biological credit. Read
[MALT alignment](../MALT_ALIGNMENT.md) and
[distinct MALT/HOPS/MaltExtract roles](../MALT_HOPS_PAPER_ROLES.md).
The 0.4.1 controller and native components do not fulfill the separate 0.5.2
custom database-building/screening role. Full HOPS and MaltExtract operations
remain unfinished. Unreported versions, resources and settings remain unknown.

[scDRS](../SCDRS_INTEGRATION.md), [MTAG](../MTAG_INTEGRATION.md),
[GENESIS](../GENESIS_INTEGRATION.md) and [SNPRelate](../SNPRELATE_INTEGRATION.md)
retain their separately validated workflows and source-specific boundaries.
Coverage badges describe scoped integrations, not complete package, historical
environment, full-paper or biological reproduction.

**Warnings and required actions:** install or download only where permitted.
If an exact dependency cannot be supplied or installed, keep its dependent
analysis skipped with SKIP3. FAIL2 admits no result; retain complete inputs,
partial outputs, original logs and warnings, resolve the named cause, and retry
a NEW output directory. Do not repair identifiers, nonfinite values, clips or
settings to conceal a failure. Hashes establish integrity, not authorship;
saved replay does not independently refit or authenticate a producer.

Current records: [inventory](tool-inventory.json), [papers](papers.json),
[summary](summary.json), [warnings](WARNINGS.md), and
[typed MALT source coverage](malt-source-role-coverage.json).

<details>
<summary>Generated catalog reference and retained historical checkpoints</summary>

# 250 paper omics and GWAS toolbox catalog

**Current checkpoint: 95 new scoped integrations**: 19 native Java methods and
76 tested upstream adapters. There are **98 including three existing adapters**,
with **246 named tools still missing**. Cell Ranger remains excluded at the
user's request. The full toolbox goal remains active.

The fixed collection contains 250 papers: 71 Nature, 104 Nature Genetics and
75 AJHG articles from 2023-10-23 through 2026-10-23. No time extension was needed.
There are 400 observed tools from 438 definitions, 2,466 paper-tool observations,
1,029 source-bound reviewed roles and 367 supporting pointers. Paper-wide
semantic review and implementation remain incomplete.

Read [DIAMOND integration](../DIAMOND_INTEGRATION.md) for the self-contained Java
command, `diamond-tools` root route, explicit Linux source/runtime setup and
complete requests. Five reviewed roles add one scoped upstream adapter while
preserving all 1,024 prior reviews and 399 unrelated tool entries. Original
2.0.0/2.0.15/2.1.8 alignment controls cover 78 source cases: 72 successful
comparisons and six preserved original failures. Complete saved-bundle checks
and native audits do not independently refit alignments or reproduce papers.

**Warnings and required actions:** SKIP3 means skip the dependent analysis until
the exact permitted prerequisite is available. Download/install only where
allowed; if unavailable or forbidden, keep the analysis skipped. FAIL2 admits
no result, including earlier successful steps: preserve the attempt, inspect
the named cause and original logs, correct it explicitly and retry new paths.
Analysis installs nothing. Require exit 0, result_admitted=true and successful
complete verification, then read every warning and original output.

DIAMOND source crashes, tested paired-FASTQ failures, cutoff precedence,
rounded/zero E-values and duplicate-ID ambiguity remain visible. P017 has no
reported version and uses different or unspecified coverage denominators.
P054's score100 does not resolve raw versus bit score or an external filter:
require that exact study interpretation before claiming the cutoff. Downstream
classification, abundance, DBSCAN/KDE, GraftM and mSynOrths remain separate.
Existing CellChat warnings and its unresolved P060 custom-score analysis remain
in force; Spyrrow remains missing.

Current records: [tool inventory](tool-inventory.json), [papers](papers.json),
[summary](summary.json), [warnings and required actions](WARNINGS.md),
[DIAMOND source-role coverage](diamond-role-coverage.json) and
[validation checkpoint](diamond-catalog-validation.json).

The generated reference and earlier checkpoints below are retained exactly.
Their historical counts describe those checkpoints; current records above
describe this checkpoint.

<details>
<summary>Generated catalog reference and retained historical checkpoints</summary>

# 250 paper omics and GWAS toolbox catalog

**Current checkpoint: 94 new scoped integrations**: 19 native Java methods and
75 tested upstream adapters. There are **97 including three existing adapters**,
with **247 named tools still missing**. Cell Ranger remains excluded at the
user's request. The full toolbox goal remains active.

The fixed cohort contains 250 papers: 71 Nature, 104 Nature Genetics and 75 AJHG
articles from 2023-10-23 through 2026-10-23. No time extension was needed.
There are 400 observed tools from 438 definitions, 2,466 paper-tool observations,
1,024 source-bound reviewed roles and 357 supporting pointers. Paper-wide
semantic review and implementation remain incomplete.

Read [CellChat integration](../CELLCHAT_INTEGRATION.md) for the `cellchat-tools`
root command, self-contained standalone alternatives, explicit original source
profiles, database exports and required actions. Six reviewed paper roles
distinguish resource use, original inference, network embedding/comparison and
sample-aware strengths. This adds one tested scoped adapter. All 1,018 previous
reviews and the 399 unrelated tool entries remain unchanged.

**Warnings and required actions:** SKIP3 means skip dependent analysis until the
exact permitted prerequisite is available; if installation is unavailable or
forbidden, keep it skipped. FAIL2 admits no new result: preserve the attempt,
fix the named cause and retry new paths. Analysis installs nothing. Require
exit 0, result_admitted=true and successful complete verification; read every
warning, original output, provenance and captured parent warning.

Original CellChat invalid p-fields, fallback zeros, FNN/SNN anomalies,
missing/nonfinite strengths, parallel RNG warnings and UMAP variability remain
visible. They are not repaired or made valid by transport success. P060's custom
score aggregation remains unresolved: skip that study-score analysis until the
exact implementation is supplied. CellChat database export remains available.
Spyrrow, CellTrek, LIANA and FlowSig are separate tool roles; Spyrrow remains
missing in the catalog. Historical paper reproduction is not claimed.

Current records: [tool inventory](tool-inventory.json), [papers](papers.json),
[summary](summary.json), [warnings and required actions](WARNINGS.md) and
[CellChat source-role coverage](cellchat-role-coverage.json).

The generated reference and earlier checkpoints below are retained exactly.
Individual historical notes retain their own counts and availability limits;
the current records above are authoritative for this checkpoint.

<details>
<summary>Generated catalog reference and retained historical checkpoints</summary>

# 250 paper omics and GWAS toolbox catalog

**Current checkpoint: 93 new scoped integrations** — 19 native Java methods and
74 tested upstream adapters. There are **96 including three existing adapters**,
with **248 named tools still missing**. These are scoped implementations with
explicit limits. Cell Ranger remains excluded at the user's request.

The unchanged fixed cohort contains 250 papers: 71 Nature, 104 Nature Genetics and
75 AJHG articles from 2023-10-23 through 2026-10-23. No time extension was needed.
The catalog contains 400 observed tools from 438 definitions, 2,466 paper–tool
observations, 1,018 reviewed roles and 356 supporting pointers.

Read [cisTarget integration](../CISTARGET_INTEGRATION.md) for the native
`cistarget-tools` command, explicit numerical profiles, complete ranked-feature
inputs, optional Feather conversion and required warning/failure actions.
The seven source roles distinguish algorithm execution, SCENIC/SCENIC+ inputs and
motif-collection use. P145 adds one missed “cis-target” Methods resource
observation. P061 has one explicit review enrichment, with its prior text
retained. All 1,011 other prior reviews and every unrelated observation remain
unchanged. The 399 unrelated tool entries also remain unchanged.

Current records: [tool inventory](tool-inventory.json), [papers](papers.json),
[summary](summary.json), [warnings and required actions](WARNINGS.md), and
[cisTarget source-role coverage](cistarget-role-coverage.json).

Native TSV analysis installs nothing. Optional Feather conversion requires a
permitted private PyArrow 17.0.0 runtime: SKIP3 means skip the conversion and its
dependent analysis until that prerequisite is available. FAIL2 admits no result;
preserve partials, correct the named problem and retry new paths. Read every
warning and disposition, especially undefined or rounding-only NES values.

The full 250-paper implementation and paper-wide semantic review remain open.
The material below is retained historical checkpoint documentation; its opening
counts and availability statements describe that earlier checkpoint.

<details>
<summary>Historical MR-MEGA checkpoint and retained catalog material</summary>

# 250-paper omics/GWAS toolbox catalog

**Current checkpoint: 92 new integrations**: 18 native Java methods and 74 tested
upstream adapters. There are **95 including three existing adapters**, with
**249 named tools still missing**. These are scoped implementations, not whole
packages or whole-paper reproductions. Cell Ranger remains excluded by the user.

The unchanged fixed cohort contains 250 papers: Nature71, Nature Genetics104 and
AJHG75, published from2023-10-23 through2026-10-23. No time extension was needed.
There are400 observed tools from438 definitions,2465 observations,1,012 reviewed
roles and355 supporting pointers. This checkpoint adds three primary MR-MEGA
reviews and one native availability row. All1,009 earlier reviews,399 other
inventory rows, paper identities and observed memberships remain exact.

Read [MR-MEGA integration](../MRMEGA_INTEGRATION.md) for the mrmega-tools project
command, settings, native float32/ancestry/GC behavior and tested root supplement.
Native user analysis needs no original MR-MEGA, compiler, R or installation.
The canonical executable is unchanged. Two errors in unpublished review drafts
were corrected against retained primary XML: P072 requires at least six of seven
cohorts; P162 reports six significant index variants. The incorrect drafts remain
frozen as history and were never applied to the catalog.

**Require exit0, run.json PASS_NATIVE_MRMEGA_WITH_WARNINGS and an admitted
results.tsv. Read [WARNINGS.md](WARNINGS.md) and every row/variant disposition.**
FAIL2 admits no result table; partials stay under partial/. Correct the named
cause and retry NEW paths. SmallCohortCount rows retain NA tests. Source odd
lambda medians, duplicate/N behavior, no_alleles sign flips and float32 boundaries
are explicit. Native stable P fields never overwrite original approximation
fields. Original-reference prerequisites are separate: if installation/execution
is forbidden or unavailable, skip dependent reference work with named recovery.

The broader250-paper goal remains active. Frozen verification checks integrity
and stored relationships, not fresh scientific execution, independent user-data
refitting, authenticity or whole-paper reproduction. The preceding guide follows
verbatim as history; its counts and badges describe earlier checkpoints.

<details>
<summary>Historical prior catalog document, retained verbatim</summary>

# 250-paper omics/GWAS toolbox catalog

**Current checkpoint: 91 new integrations**: 17 native Java subsets and 74 tested
upstream adapters. There are **94 including three existing adapters**, with
**250 named tools still missing**. These are scoped workflows, not complete
packages or whole-paper reproduction. Cell Ranger remains excluded.

The fixed cohort contains 250 papers: Nature 71, Nature Genetics 104 and AJHG 75,
published from 2023-10-23 through 2026-10-23. No time extension was needed.
There are 400 observed tools from 438 definitions, 2,465 paper/tool observations,
1,009 reviewed roles and 353 supporting pointers. This checkpoint adds six
primary Sniffles reviews and one availability row. All 1,003 earlier reviews,
399 other inventory rows, paper identities and observed memberships remain exact.

Read [Sniffles workflows](../SNIFFLES_WORKFLOWS.md) for the standalone Java
entry points, exact original editions, permitted private installation and a
complete toy CRAM/reference example. Original calling remains upstream. The
canonical executable is unchanged.

**Require exit 0 AND root COMPLETED.json analysis_admitted=true for the whole
batch.** Read [WARNINGS.md](WARNINGS.md), complete original logs/VCFs and process
receipts. **SKIP3 skips dependent calling** when exact permitted software is
unavailable or execution/installation is forbidden. **FAIL2 admits no case,
including earlier complete cases.** Preserve failed/provisional output, correct
the named cause and retry NEW paths. Analysis installs nothing.

Legacy event-segment size and modern alignment length are distinct settings.
Retain the original legacy missing-deletion and DUP-to-INV discrepancies; never
relabel calls. A fatal zero-byte VCF is failed output, even with original exit0.
Existing read HP/PS phasing does not perform haplotagging. Unreported paper
commands, Boolean filters and depth fields remain unresolved. Frozen verification
checks integrity/consistency, not fresh calling, independent SV refitting,
authenticity, biological accuracy or whole-paper reproduction.

The preceding guide follows verbatim as history. Its counts and missing badges
describe earlier checkpoints. The broader implementation goal remains active.

<details>
<summary>Historical prior catalog document, retained verbatim</summary>

# 250-paper omics/GWAS toolbox catalog

**Current checkpoint: 90 new integrations**: 17 native Java subsets and 73 tested
upstream adapters. There are **93 including three existing adapters**, with
**251 named tools still missing**. These are scoped workflows, not complete
packages or whole-paper reproduction. Cell Ranger remains excluded.

The fixed cohort contains 250 papers: Nature 71, Nature Genetics 104 and AJHG 75,
published from 2023-10-23 through 2026-10-23. No time extension was needed.
There are 400 observed tools from 438 definitions, 2,465 paper/tool observations,
1,003 reviewed roles and 349 supporting pointers. This update refines three
Rsubread reviews, adds three, and changes one availability row. All 997 other
reviews, 399 other inventory rows, paper identities and observed memberships
remain exact.

Rsubread bulk counting is available through standalone development
`org.jlinalg.cli.RsubreadWorkflowCli`, with `RsubreadRuntimeCli` for binding.
Read [the complete guide](../RSUBREAD_WORKFLOWS.md). Two explicit original Windows
profiles provide Rsubread 2.26.0/R4.6.1 and selected 2.23.2/R4.4.1 counting.
Typed per-library units/strand, exact GTF/SAF inputs and mappings, original RDS
objects and complete native value/relationship checks are retained. Original
read assignment and junction discovery/counting remain upstream. The canonical
executable is unchanged.

**Require exit 0 AND root COMPLETED.json analysis_admitted=true for the entire batch.**
Read [WARNINGS.md](WARNINGS.md), original errors/logs, objects and process receipts.
**SKIP3 skips dependent analysis** when permitted exact software/bindings are
unavailable or execution/installation is forbidden. **FAIL2 admits no case,
including earlier completed cases.** Preserve failed/provisional output, correct
the named cause and retry NEW paths. Original GPL package/source export requires
explicit permission; analysis installs nothing. Linux counting/binding skips,
while frozen native verification is portable.

Declare library units and settings explicitly. Fragment thresholds do not enable
filtering when checkFragLength=false; preserve the P133 ATAC omissions and later
separate sample rename. The 2.23.2 label appears in 22 recovered upstream commits;
the selected source retains development warnings and does not identify the paper
binary. Unreported APIs, editions and annotation/aggregation choices remain
unresolved. Do not replace missing or automatically coerced identifiers.

Both JDK21/25 compiler artifacts independently pass 58 complete separate-original
comparisons: 50 WindowsJVM21 and eight WindowsJVM25 per compiler. Real runtime
skips, late original/native failures, cancellation, timeout/output/interruption,
deeper corruptions and beginner package/data-export/bind/count/verify examples
pass. Four new CLI bytecode differences are recorded, while all 14 prior value
classes and R resources remain unchanged. VERIFY is structural consistency,
not independent refitting, source-input parsing parity or execution authentication.
No independent alignment/junction counting, full-package or paper claim is made.

The complete preceding document follows verbatim as history. Earlier counts and
missing badges describe their checkpoints; use the current inventory and guides.
The broader implementation goal remains active.

<details>
<summary>Historical prior catalog document, retained verbatim</summary>

# 250-paper omics/GWAS toolbox catalog

**Current checkpoint: 89 new integrations**: 17 native Java subsets and 72 tested
upstream adapters. There are **92 including three existing adapters**, with
**252 named tools still missing**. These are scoped workflows, not complete
packages or whole-paper reproduction. Cell Ranger remains excluded.

The fixed cohort contains 250 papers: Nature 71, Nature Genetics 104 and AJHG 75,
published from 2023-10-23 through 2026-10-23. No time extension was needed.
There are 400 observed tools from 438 definitions, 2,465 paper/tool observations,
1,000 reviewed roles and 347 supporting pointers. This update adds seven hifiasm
roles and one availability row. All 993 previous reviews, other 399 inventory
rows, paper identities and observed-tool memberships remain exact.

Hifiasm is available through development `org.jlinalg.cli.HifiasmWorkflowCli`,
with separate `HifiasmSetupCli` and `HifiasmRuntimeCli`. Read
[the complete guide](../HIFIASM.md). Six exact original source profiles provide
the declared HiFi, trio, Hi-C, UL and ONT modes. Native Java inspects all reads,
parental entries, complete graphs and literal FASTA exports. Original correction,
overlap construction, consensus and phasing remain upstream. The canonical
executable is unchanged.

**Require exit 0 AND COMPLETED.json analysis_admitted=true for the entire batch.**
Read [WARNINGS.md](WARNINGS.md), graph audits, original stderr and process receipts.
**SKIP3 skips dependent analysis** when required permitted software or installation
is unavailable. **FAIL2 admits no case, including earlier completed cases.**
Preserve failed/provisional outputs and named causes; correct the problem and
retry NEW paths. Analysis installs nothing.

Old 0.14.2/0.15.1 Hi-C is excluded after retained original crashes. ONT-only
0.22.0 requires genuine FASTQ qualities. Unreported paper settings and revision
suffixes remain unresolved. Small-control defaults need explicit capacity
overrides for real genomes; streaming parental checks do not reduce the
assembler's own memory needs. Graph integrity does not certify consensus,
phasing, completeness or biological quality. Keep scaffolding and QC separate.

The full preceding document follows verbatim as history. Earlier counts and
missing badges describe their checkpoints. Use the current inventory and guides
for availability. The broader implementation goal remains active.

<details>
<summary>Historical prior catalog document, retained verbatim</summary>

# 250-paper omics/GWAS toolbox catalog

**Current checkpoint: 88 new integrations**: 17 native Java subsets and 71 tested
upstream adapters. There are **91 including three existing adapters**, with
**253 named tools still missing**. These counts describe scoped workflows,
not complete packages or whole-paper reproduction. Cell Ranger is excluded.

The catalog retains 250 papers: Nature 71, Nature Genetics 104 and AJHG 75.
Its review window is 2023-10-23 through 2026-10-23; no extension was needed.
There are 400 observed tools from 438 definitions, 2,465 paper/tool observations,
993 reviewed roles and 344 supporting pointers. This update changes only the
GSEApy availability row and six GSEApy paper roles. All other 399 tool rows,
987 reviews, paper identities and observed-tool memberships remain exact.

GSEApy is available through development `org.jlinalg.cli.GseapyWorkflowCli`
and separate `GseapyExecutionSetupCli`. It runs explicit original-class local
Enrichr, prerank, GSEA, ssGSEA and GSVA workflows for four exact editions.
Read [the execution guide](../GSEAPY_EXECUTION.md) and
[current catalog guide](../GSEAPY_CATALOG.md). The canonical executable is unchanged.
Original preprocessing, permutations/RNG and GSVA fitting remain upstream.

**SKIP3 skips dependent analysis** when required software, permitted storage or
installation/download permission is unavailable. **FAIL2 admits no case from
the whole requested batch, including earlier completed cases.** Preserve all
original failures and provisionals, correct the named cause and retry NEW paths.
Require exit 0 AND `analysis-status.json result_admitted=true`. RUN installs nothing.
Read [WARNINGS.md](WARNINGS.md), native audits and original/process logs.

Do not infer historical remote library contents, unspecified GSEA/GSVA modes or
paper settings. P098 reports a two-tailed test; the original local statistics
uses a one-sided upper tail. That discrepancy remains unresolved. Preserve
version-specific curves, SymRank no-op, zero-permutation placeholders and
nonfinite diagnostics. Native normalized-null auditing requires finite sort
inputs; unsupported families fail the whole batch.

The full preceding document follows verbatim as history. Its earlier counts
and missing badges describe those checkpoints. Use the current summary,
inventory and guides for availability. The implementation goal remains active.

<details>
<summary>Historical prior catalog document, retained verbatim</summary>

# 250-paper omics/GWAS toolbox catalog

**Current checkpoint: 87 new integrations** (17 native Java subsets and70 tested
upstream adapters), **90 including three existing adapters**, with **254 named
tools still missing**. These are explicitly scoped implementations, not claims
of complete packages or whole-paper reproduction. Cell Ranger remains excluded.

The frozen catalog contains250 papers (Nature71, Nature Genetics104 and AJHG75),
400 observed named tools from438 registry definitions,2465 paper/tool observations,
988 reviewed uses and340 supporting pointers. Its original review window is
2023-10-23 through2026-10-23; no extension was needed. All paper identities,
observations, reviewed roles and399 other tool rows are preserved by this update.

scFates is now available through the validated development
`org.jlinalg.cli.ScfatesWorkflowCli`, with separate `ScfatesSetupCli` setup.
It executes original scFates1.2.5/SimplePPT1.1.7 CPU tree/root/pseudotime on explicit
prepared coordinates. Read [the execution guide](../SCFATES_WORKFLOW.md) and
[catalog integration guide](../SCFATES_CATALOG.md). The canonical executable
is unchanged. P094's edition/root/iterations and biological results are not inferred.

**SKIP3 skips dependent analysis** if compatible software or installation/download
permission is unavailable. **FAIL2 admits no case from the entire requested batch**,
including earlier completed cases. Keep original inputs, failures, provisionals
and logs; correct the named cause and retry NEW paths. RUN installs nothing.
Read [WARNINGS.md](WARNINGS.md), console warnings, native audits and process receipts.
Original NaN/Inf, zero assignments, missing milestones, directional root rounding,
scalar-edge projection, initialization bookkeeping and NumPy ties remain explicit.
No palette, fallback probability, renormalization or annotation is fabricated.

The earlier Palantir checkpoint and all prior text follow verbatim as history.
Use the current summary/inventory and the current implementation guide for
availability; historical missing counts and pending statements describe those
earlier checkpoints. The250-paper implementation goal remains active.

<details>
<summary>Historical prior catalog document, retained verbatim</summary>

# Literature-driven omics toolbox: current status

The fixed cohort contains **250 papers,400 named tools,2,465 paper-tool observations,988 reviewed uses and340 supporting paragraph pointers**. Current scoped availability is **86 new integrations:17 native subsets and69 upstream adapters**, or **89 including three existing adapters**. **255 tools remain missing.** Paper-wide semantic completeness and the full implementation goal remain open. Five newly recognized names add four missing entries; Palantir receives the one new adapter credit.

Read the [current catalog update](../PALANTIR_CATALOG.md), [Palantir setup/workflow guide](../PALANTIR_WORKFLOW_DEVELOPMENT.md), [catalog validation](palantir-catalog-validation.json), [summary](summary.json) and [tool inventory](tool-inventory.json). Eight source-bound Palantir/scFates/SAW/Stereopy/DoRothEA roles are appended to the prior980 reviews. Raw paper identities, all prior observations and all prior reviews are retained. Original source versions and unreported paper choices remain explicit.

**Warnings and recovery:** read [WARNINGS.md](WARNINGS.md) and every analysis status. Missing or forbidden dependencies mean **SKIP3: skip dependent analysis**. **FAIL2 admits no atomic result, including earlier completed outputs.** Preserve originals and provisionals, resolve the named cause and retry NEW paths. Separate permitted setup is explicit; RUN installs nothing. Original Palantir clipping can reduce fate-row mass while entropy retains its preclip meaning. Native audits do not independently refit trajectories. Cell Ranger remains excluded.

Run current read-only verification from the project root:

```powershell
python -I -B tools/literature/verify_palantir_catalog.py
python -I -B tools/literature/palantir_workflow_evidence.py
```

The source-pointer audit additionally needs the local original XML/extraction cache. The original three-year window remains2023-10-23 through2026-10-23; no extension was needed. The canonical executable is unchanged. No release or website deployment is claimed; unfinished literature pages remain excluded from Pages.

## Retained historical documentation

All text below is preserved byte for byte from the previous document. Its counts and statements labelled current are historical and are superseded by the status above.

<details>
<summary>Previous status documents and evidence links</summary>

# Literature-driven omics toolbox: current status

The fixed cohort contains **250 papers, 390 named tools, 2,450 paper-tool observations, 932 reviewed uses and 322 supporting paragraph pointers**. Current scoped availability is **78 new integrations: 17 native subsets and 61 upstream adapters**, or **81 including three existing adapters**. **253 tools remain missing**. Paper-wide semantic completeness and the full implementation goal remain open.

The [dndscv workflow guide](../DNDSCV_WORKFLOWS.md) covers native coding annotation/opportunity arithmetic and source-bound original selection, with offline source export, exact private setup, a runnable example and explicit SKIP3/FAIL2 recovery. Seven primary roles and eleven supporting paragraphs preserve custom coverage, mouse references, clone-level events, IntOGen consensus boundaries, the unresolved0.1.0 versus0.0.1.0 version and pentanucleotide/filter ambiguities. Complete tables and N/L arrays match24 original case executions;64 native coding and17 workflow checks pass per JVM on Windows Java21/25 and Linux Java21. See the [validation and public opaque-object omission limits](../dndscv-workflow-development/VALIDATION.json).

Prior [SoupX](../SOUPX_WORKFLOWS.md), [fitdistrplus and Cicero](../FITDISTRPLUS_SOURCE_REVIEW.md) coverage remains available. The canonical executable is unchanged; use the documented separate development JARs or build current sources.

**Warnings and recovery:** read [WARNINGS.md](WARNINGS.md) and every analysis status. Missing/forbidden original dependencies mean SKIP3 and skip the dependent analysis. FAIL2 admits no atomic result, including earlier completed outputs. Preserve failed/partial evidence, correct the named cause and retry NEW paths. No silent omission, ID repair, score replacement, rescaling or version/method substitution occurs. Cell Ranger remains excluded and py-monocle's license decision remains pending.

Current verification:

```powershell
python tools/literature/dndscv_workflow_evidence.py
python tools/literature/audit_dndscv_catalog.py
python tools/literature/verify_dndscv_review_context.py
python tools/literature/verify_dndscv_catalog.py
```

Run these commands from the repository root. The source-pointer audit needs the local original XML/extraction cache. Use [summary.json](summary.json) and [tool-inventory.json](tool-inventory.json) for current counts and exact scopes. The original three-year window remains2023-10-23 through2026-10-23; no extension was needed. No release or website deployment is claimed; unfinished literature pages remain excluded from Pages.

## Retained historical checkpoints

The text below is preserved from earlier milestones. Its counts and statements labeled current describe those earlier checkpoints; they do not replace the current status above.

<details>
<summary>Earlier milestone text and evidence links</summary>

# Literature-driven omics toolbox expansion

**RepeatMasker public workflow validated:** native annotation reuse and original two-stage SEARCH pass complete output/tree comparisons in both declared profiles. [Workflow and required actions](REPEATMASKER_PUBLIC_WORKFLOW.md) and [validation](repeatmasker-validation.json) retain unsupported editions, resource permissions and scientific limits. The full 250-paper goal remains active.

**Eagle 2.4.1 cohort/reference phasing is now a validated scoped development integration.**
Use `eagle-tools` with native VCF/BCF2.2 checks and protected source/conversion
ledgers. The [workflow](EAGLE_WORKFLOWS.md), [BCF guide](EAGLE_BCF_STATUS.md),
[eleven source roles](EAGLE_SOURCE_REVIEW.md) and [validation](eagle-validation.json)
retain exact input, edition, matching and missingness boundaries. All 169 strict
tests pass on each of three JVMs; 40 original-matched phasing protocols cover
692,743 calls, and the copyable BCF examples match 512 direct-original calls.
The current catalog has **54 new validated integrations plus 3 existing
adapters (57 total)** and **265 missing**. It retains 250 papers, 379 named
tools, 2,428 observations, 703 reviewed uses and 203 supporting pointers.

[Eleven RepeatMasker source roles](REPEATMASKER_SOURCE_REVIEW.md) distinguish annotation reuse from search and masking. The scoped original workflow is available; read REPEATMASKER_PUBLIC_WORKFLOW.md for exact profiles and recovery.

**Required action:** use an admitted Linux runtime for original phasing; skip
the dependent analysis with **SKIP3** when a dependency or requested capability
cannot be provided on a permitted host. Invalid input, integrity, execution or
capacity fails with **FAIL2**. Retain diagnostics and rerun to a **new output**.
Source indexes are provenance only, never queried or certified against the BCF.
Require `COMPLETED.json` and matching manifest/file hashes. Historical/server,
imputation, biological accuracy and full-paper reconstruction remain outside
this scope. Cell Ranger remains excluded; the whole goal is active.

## Earlier checkpoints

The following milestones retain their historical counts and validation scope.
Use [summary.json](summary.json) and the current paragraph above for current totals.

**FAVOR offline CSV annotation is now a validated scoped adapter.** Use
`favor-annotate` with the repository runtime preparation and synthetic example
helpers. [Workflow and required recovery](FAVOR_WORKFLOW.md),
[validation](favor-validation.json) and [paper-role boundaries](favor-role-coverage.json)
identify the exact current ROOT candidate and supported inputs. The original
full-table exporter remains unsupported; use audited scalar values with cell
states and canonical provenance. The catalog now has **52 new validated
integrations plus 3 existing adapters**, with **267 missing**. This is a scoped
FAVOR adapter, not a claim of whole-tool or P130 pipeline reproduction.

**Native Fisher enrichment is available in development.** Start with the
[runnable examples](../../../examples/fuma-fisher-workflow/README.md) and
[input guide](FUMA_FISHER_WORKFLOWS.md). Supplied count tables or verified
known-association groups retain complete families, original/tested counts,
conditional odds and intervals, root brackets and all grouping evidence.
[Validation](fuma-fisher-validation.json) covers 1,395 focused and packaged tests,
original R references on three JVM profiles, 18 public Fisher recipe runs and
desktop/mobile catalog checks. This extends partial FUMA coverage; broader FUMA
remains marked missing. The whole goal remains active with 267 missing
integrations. Cell Ranger remains excluded.

**Required recovery:** unavailable or forbidden Java means verifier **SKIP 3**;
provide Java 17+ on a permitted host or retain the affected analysis as skipped.
Invalid inputs, models, imports or capacities fail with **exit 2**; inspect the
named cause, `WARNINGS.md` and retained `partial/` diagnostics, then rerun
corrected inputs to a NEW directory. No analysis command installs software.

**Current HOMER RNA and all twelve catalogued HOMER roles are available in development.** Original 5.1/v7.0 exon raw/RPKM quantification now has complete native tag, part, boundary, copy and value audits. [Workflow and required recovery](HOMER_RNA_WORKFLOWS.md), [validation](homer-rna-validation.json) and [role mapping](homer-role-coverage.json) retain explicit reference, filtering, mate and strand choices, fractional counts and downstream boundaries. All 1,014 focused tests in 79 suites and 1,014 exact-JAR tests per Java 21/25 pass. Two public recipes match two fresh complete originals across 1,553,877 parts and 489,584 sample values. Twelve prelaunch, two postlaunch failure, two Windows and six SAM-option protocols pass. The audit covers eleven software uses and one motif-resource reuse entry, without claiming all HOMER modules or full-paper parity. The whole goal remains active with 267 missing integrations and paper-wide semantic review open. Cell Ranger remains excluded.

**Historical HOMER ATAC region/track checkpoint.** Original 5.1 tag building, replicate merging, region-mode peaks, full-fragment coverage and pinned UCSC BigWig conversion now have complete native population/count/coverage/raw-interval checks. [Workflow, warnings and required actions](HOMER_ATAC_WORKFLOWS.md) explain plain SAM, half weights, source clamping, genome-size fallback, explicit choices, dependency skips and quarantined failures. [Validation](homer-atac-validation.json): 964 focused tests in 75 suites and 964 exact-JAR tests per Java 21/25; three synthetic public workflows match three fresh complete original references. Seventeen prelaunch controls, three postlaunch failures, two positive boundaries, two Windows skips and seven preparation controls pass. RNA/GO and broader HOMER remain open; 269 integrations remain missing, Cell Ranger stays excluded and the whole goal remains active.

**Historical HOMER generated genomic-background milestone.** Original old generation supports 5.1/4.11/4.11.1;new generation supports 5.1. [Required choices, skips and actions](HOMER_GENERATED_WORKFLOWS.md) cover version-specific overlap, unseeded draws, count shortfalls, boundary preservation, identities and resource limits. [Validation](homer-generated-validation.json):844 focused/exact packaged tests per Java 21/25,20 public generated recipes with 48 exact-population replay calls and 20 separate original draws,plus 9 private generated protocols. Broader HOMER and 269 integrations remain open;Cell Ranger stays excluded and the goal remains active.


**Historical818-test genomic phase-selection checkpoint.** Choose known-only, de novo-only or both explicitly. The current JAR passes 818 focused/exact packaged tests on each Java 21/25; 28 complete private workflows and 15 public recipe operations match fresh originals. Two additional original legacy reporting failures are retained and promoted as errors. [Workflow and required actions](HOMER_GENOMIC_WORKFLOWS.md) explain unused controls, null counts for unrequested phases, legacy division by zero, dependency skips and quarantined failures. [Current validation](homer-genome-phase-validation.json) records exact scopes. Generated backgrounds, named resources, peak/coverage/RNA and 269 integrations remain open; Cell Ranger stays excluded and the goal remains active.


**Previous 805-test HOMER supplied-background milestone (historical).** `homer-tools genome` runs complete original known/de novo/matching reports on supplied FASTA and background across three versions. The exact JAR passes 805 tests on each Java 21/25; 13 complete protocols include nine fresh original references, with nine additional public recipes/reference runs. [Workflow, warnings and recovery](HOMER_GENOMIC_WORKFLOWS.md) explain legacy strand behavior, original q versus BH, explicit setup, dependency skips (exit 3) and quarantined failures (exit 2). [Validation](homer-genome-validation.json) records scope and hashes. Broader HOMER remains missing; generated backgrounds, named resources, peak/coverage/RNA and 269 integrations remain open. Cell Ranger stays excluded; the whole goal is active.


**Native legacy/current Minimac reference blocks are validated; the typed imputation command remains unfinished.** The new Java reader passes 33 new tests and the candidate passes 504 focused/packaged tests, with no skips. Twenty-one cross-host audits cover 8,700,264 ordered haplotype alleles; three original conversions/complete exports preserve selected identities, phase and model values. Read [format warnings and required actions](MINIMAC_REFERENCE_BLOCKS.md), [evidence](minimac-blocks-validation.json) and the [runnable example](../../../examples/native-minimac-reference/README.md). Explicit boundary policies retain both rows and any ID/model change. Unsafe v2 deltas fail before upstream execution; the documented v2 subset excludes all-reference rows explicitly and does not authorize production filtering. The catalog retains 270 missing integrations and Cell Ranger remains excluded.

**Minimac private runtime setup and the Java backend are validated; the typed imputation command remains unfinished.** Four offline and four allowed-download admissions pass real health checks. The packaged backend reproduces all four original profiles and passes 17 controls. Read [setup, warnings and recovery](MINIMAC_RUNTIME_STATUS.md) and [runtime evidence](minimac-runtime-validation.json). The catalog still records 270 missing integrations, including Minimac; Cell Ranger remains excluded.

**Earlier native Minimac reference inspection and CSI indexing checkpoint.** That native-helper candidate passes 471 focused/packaged tests. Complete reference audits retain the original mixed-ploidy AN error, explicit converted-haplotype identities and Savvy region-query omissions. Read [warnings, evidence and required recovery](MINIMAC_REFERENCE_AUDITS.md), [validation](minimac-reference-validation.json) and the [runnable native example](../../../examples/native-minimac-reference/README.md). No tool-integration count is advanced; Cell Ranger stays excluded.

**Minimac source roles and native dosage moments are validated; the project imputation adapter remains missing.** Thirteen newly reviewed roles and six support pointers bring the catalog to671 reviewed roles/197 pointers, retaining250 papers/379 tools/2,428 observations and all658 prior reviews. Original Minimac3/current and historical Minimac4 profiles completed five synthetic imputation workflows; the native Java API passes433 focused tests/34suites and433 exact packaged tests on each Java 21/25. Six cross-host native audits check4,320 original genotype cells. Read [source roles and required recovery](MINIMAC_SOURCE_REVIEW.md), the [native example](../../../examples/native-haplotype-dosage/README.md) and `minimac-source-validation.json`. CRLF/index failures, historical runtime compatibility, float32 R² differences and distinct reference-preparation outputs remain explicit. This is not an integrated imputation command.37 upstream/12 native subsets and270 missing tool integrations remain;Cell Ranger stays excluded and the full goal stays active. No canonical/public release was made.

**Earlier CellBender CPU adapter checkpoint.** The original 0.4.0 full/ambient/swapping MCKP subset passed 407 focused tests in 33 suites, 407 exact packaged tests on each Java 21/25, three scientific workflows and an original-reference match across all 64 HDF5 datasets plus metric/cell-barcode CSVs. The public synthetic verifier passed. Fifteen live CLI controls, five cross-host skip checks, eight installer controls and two changed-home refusals retain explicit cause/recovery. Read [workflow and required actions](CELLBENDER_WORKFLOWS.md), [source roles](CELLBENDER_SOURCE_REVIEW.md) and `cellbender-validation.json`. CPU-only; missing, unsupported, changed or forbidden dependencies skip3, failures2 quarantine partials, and existing outputs are preserved. Twelve native and 37 bounded upstream subsets are validated;270 integrations and paper-wide semantic review remain open. The frozen catalog retains250 papers/379 tools/2,428 observations/658 reviewed roles/191 supporting pointers. Cell Ranger remains excluded. No canonical/public release was made.

**Prior FUMA score/workflow checkpoint.** Its combined candidate passed 365 focused tests in 30 suites with no skips, plus all 365 tests against exact packaged classes on Java 21/25. Twenty original R score protocols (19 completed, one retained error) support 17 valid-schema comparisons and 29 public native/control cases per Windows 21/25 and Linux 21. Fifty-seven packaged workflow runs include six original MAGMA mean/top/multi analyses; 201 tested genes and one empty annotation are retained. Another 224 prior mapping/chromatin replays preserve the earlier tables. Read [the typed workflow guide](FUMA_TYPED_WORKFLOW.md), [raw score annotations](FUMA_GENE_SCORE_ANNOTATIONS.md), [source findings](FUMA_NUMERICAL_FINDINGS.md) and `fuma-workflow-validation.json`. Missing/forbidden dependencies skip with cause and recovery; failed or partially skipped roots are not completed workflows. The catalog retains 250 papers,379 tools,2,428 observations,645 reviewed roles and187 supporting pointers;271 tool-level integrations remain missing. Cell Ranger remains excluded; the full goal stays active. No canonical/public release was made.

**Earlier supplied chromatin checkpoint.** That candidate passed 318 tests in 27 suites with no skips, plus all 318 tests against exact packaged classes on Java 21/25. Thirty-six original R protocols (34 completed, two retained failures) support 80 independent policy protocols and 152 packaged workflows. Source-policy tables agree across Windows 21/25 and Linux 21. Ten public/Unicode/recovery cases passed; portable replays cover 160 chromatin and 64 prior positional/eQTL workflows. Read [chromatin workflow and required actions](FUMA_CHROMATIN_WORKFLOWS.md), [source findings](FUMA_NUMERICAL_FINDINGS.md) and `fuma-chromatin-validation.json`. Declare membership/coordinate policies and distinguish interaction declarations, pool flags and actual links. Only actual links count as mapped genes; declaration-only runs require explicit empty retention. No external runtime is required. The catalog retains 250 papers,379 tools,2,428 observations,645 reviewed roles and187 supporting pointers;271 tool-level integrations remain missing. Cell Ranger remains excluded; the full goal stays active. No canonical/public release was made.

**Earlier FUMA positional/eQTL checkpoint.** That combined candidate passed 278 tests in 25 suites with no skips, and all 278 tests passed against exact packaged classes on Java 21/25. Thirty-two original R protocols (31 successful, one retained source error) compare 96 packaged workflows across Windows 21/25 and Linux 21; 160 table groups match across profiles. Independent association oracles cover all 32 protocols, 13 extra controls/public/Unicode cases passed, and the portable replay passed 64 workflows on Windows/Linux. Read [mapping workflow and required actions](FUMA_MAPPING_WORKFLOWS.md), [source findings](FUMA_NUMERICAL_FINDINGS.md) and `fuma-mapping-validation.json`. No external runtime is needed. Chromatin mapping, annotation/eQTL discovery, gene scores, full MAGMA orchestration and expression/cell-type workflows remain open. The frozen catalog retains 250 papers, 379 tools, 2,428 observations, 645 reviewed roles and 187 supporting pointers; 271 tool-level integrations remain missing and Cell Ranger stays excluded. The full goal is active; the canonical executable/public release is unchanged.

**Earlier FUMA locus/gene-set checkpoint.** That combined candidate passed 224 focused tests in 20 suites and 224 exact packaged tests on each of Java 21/25. Forty-three original-function protocols compare 129 typed native workflows/786 candidate rows, with 30 additional controls/public/Unicode cases and seven identical cross-profile table groups. Read [locus workflow and required recovery](FUMA_LOCUS_WORKFLOWS.md), [numerical/source findings](FUMA_NUMERICAL_FINDINGS.md) and [14 paper roles](FUMA_SOURCE_REVIEW.md). Original backward-merge failures, incremental counts, parser/tie differences and forced-seed/MHC/region semantics remain explicit. The frozen catalog still contains 250 papers, 379 tools, 2,428 observations, 645 reviewed roles and 187 supporting pointers; 271 tool-level integrations remain missing, including broader FUMA. Cell Ranger remains excluded. The full goal remains active; no canonical/public release was made.

**Earlier FUMA gene-set checkpoint.** The Java GENE2FUNC module passed 192 focused tests in 18 suites and 192 exact packaged tests on each of Java 21/25. Thirty-five original workflows, 70 packaged comparisons, 1,024 exact-probability rows, 13,920 correction fields and seven public/Unicode workflows were checked. Legacy numeric discrepancies are retained with independent exact audits. Read [workflow and required recovery](FUMA_GENESET_WORKFLOWS.md), [numerical findings](FUMA_NUMERICAL_FINDINGS.md) and [14 paper roles](FUMA_SOURCE_REVIEW.md). The frozen catalog contains 250 papers, 379 tools, 2,428 observations, 645 reviewed roles and 187 supporting pointers. It retains 271 missing tool-level integrations, including broader FUMA; Cell Ranger stays excluded. The wider implementation and semantic review remain active. The canonical executable and public release are unchanged.

**Earlier ADMIXTURE development checkpoint.** Original fitting, supervised references and projection passed 169 focused tests in 16 suites, 169 exact packaged tests on each of Java 21/25, 20 original-reference workflows and 25 runtime/recovery checks. Two combined-options comparisons and five public demo workflows also passed. [Workflow and required recovery](ADMIXTURE_WORKFLOWS.md) explain installation/download permissions, dependency skips (exit 3) and quarantined failures (exit 2). The catalog retains 250 papers, 379 tools, 2,428 observations, 638 reviewed roles and 171 supporting pointers. Twelve native and 36 bounded upstream subsets are validated; 271 tools remain missing. AdmixturePlotter/CLUMPP remain missing, and Cell Ranger stays excluded. The canonical executable and public release are unchanged. The wider implementation and semantic review remain active.

**Earlier native-only ADMIXTURE milestone (historical).** That stage added 15 reviewed roles: 13 ADMIXTURE uses plus separate AdmixturePlotter and CLUMPP entries. It preserved all 250 paper identities and 623 prior reviews, producing 379 tools, 2,428 observations, 638 reviewed roles and 171 supporting pointers. Its 138-test candidate contains the native likelihood/K=1 API and audits 20 original fixtures; that older candidate has no fitting command. At that stage, 35 upstream subsets were validated and 272 tools were missing. The current adapter above supersedes that availability restriction; earlier validation remains retained. Read [native API](NATIVE_ANCESTRY_MIXTURE.md), [source roles](ADMIXTURE_SOURCE_REVIEW.md) and [runtime recovery](ADMIXTURE_RUNTIME_STATUS.md).

The requested goal is active: catalog 250 recent primary papers from Nature,
Nature Genetics and AJHG, identify the software they use, and implement missing
workflows. The approved approach combines native Java methods and tested upstream
adapters. Downloads and installation are allowed where the operating environment
permits them. An unavailable dependency must skip the dependent analysis and
produce an actionable warning.

## SAIGE integration and earlier source checkpoint

At the earlier SAIGE source-review checkpoint, the catalog had 250 papers, 377 tools, 2,426 observations, 623 reviewed roles and 153 supporting pointers. All604 earlier reviews are preserved. [Nineteen SAIGE-family roles](SAIGE_SOURCE_REVIEW.md) distinguish16SAIGE,2SAIGE-GENE and1Meta-SAIGE uses;P147's published-summary reuse is newly recovered. Attached numeric versions are recognized without merging tool identities.

The native [unrelated-select command](UNRELATED_SELECTION_WORKFLOWS.md) is available in development candidate9786ba29:32tests/5suites,32standalone perJava 21/25,501 independent full-decision graph references and21 actual packaged cases passed. It applies phenotype eligibility before initial degrees,requires explicit ties and complete additive-GRM pair coverage,and names every retained blocker. A maximal result need not be largest. It needs no external runtime.

**Bounded SAIGE PLINK association available; wider integration active.** The admitted original SAIGE 1.5.2/R4.5.2 runtime and `saige-tools` expose typed `sparse-grm`, `fit-null` and diploid autosomal PLINK `single`. The SAIGE numerical candidate’s 122-test/12-suite gate and all 122 tests against exact packaged classes pass on Java 21 and 25. Thirteen earlier scientific workflows cover 526 variant rows; two current workflows preserve 64 reference rows, with explicit allele, imputation, cleanup, QC and reportability audits. Read the [association guide](SAIGE_ASSOCIATION_WORKFLOWS.md), [preparation guide](SAIGE_WORKFLOWS.md), [runtime recovery](SAIGE_RUNTIME_STATUS.md) and `saige-association-validation.json`. BGEN/VCF, conditional/gene/LD and Meta-SAIGE integrations remain unfinished; skip those dependent analyses. At that earlier checkpoint, coverage was 12 native tool subsets, 35 upstream subsets, 48 overlaps, 270 missing tools and one user-excluded Cell Ranger, plus the existing adapter/lookup/export categories. Current totals are stated above. The goal remains active; the canonical executable and releases are unchanged. Read the [new numerical findings](SAIGE_NUMERICAL_FINDINGS.md): original PCG failures now reject or withhold affected statistics; conditional analysis remains unavailable while sparse-storage and P/SE discrepancies are handled explicitly.

The prior IGV milestone validated18viewer roles and the bounded original `igv-tools` development command(candidate38889b96):126focused tests,17packaged cases and27runtime policy controls. See [IGV workflows](IGV_WORKFLOWS.md),[source review](IGV_SOURCE_REVIEW.md) and [runtime status](IGV_RUNTIME_STATUS.md). Its historical2425-observation/604-review source snapshot is preserved;current counts are stated above. Automatic CNA/synteny summaries,modification interpretation and historical/full-paper reconstruction remain open.

The [APBS workflow guide](APBS_WORKFLOWS.md),[PDB2PQR guide](PDB2PQR_WORKFLOWS.md) and [potential-surface guide](POTENTIAL_SURFACE_WORKFLOWS.md) now provide a validated preparation-to-solver-to-actual-map-surface workflow in development candidate b1c26fa4. The combined107-test gate,14 original preparation comparisons,6 actual surface workflows,16 preparation runtime policies and a fullJava 25 Unicode chain passed. Missing dependencies skip the affected and dependent stages with prominent recovery actions. Earlier10solver comparisons/6,013,002nodes remain separate immutable evidence. That workflow milestone retained377 observed tools/2424 observations/587 reviewed roles;the later IGV milestone added one observation and17new reviews;the current SAIGE source/component milestone above supersedes these historical counts. No paper use is invented for PDB2PQR/PROPKA dependencies. Source observations are unchanged;historical/full-paper reconstruction remains open.

The [native molecular geometry guide](MOLECULAR_GEOMETRY_WORKFLOWS.md) adds explicit-unit
distance,angle,torsion and supplied-pair proper rigid fitting without an external
runtime. Its development executable SHA starts `798d3a08`;28 focused tests and
16 packaged workflows/12 controls passed. Twenty PyMOL source roles are now reviewed;
the typed original PyMOL rendering/alignment/editing subset is validated in its development candidate. Typed preparation and actual APBS electrostatic-surface integration are now available in the separately validated workflow above.

The [PRS-CS guide](PRSCS_WORKFLOWS.md) adds original three-profile posterior
inference,native marginal/LD/posterior checks and explicit score-weight exports.
The development candidate passed218 focused tests,12 packaged workflows and28
controls on Java 21/25;its SHA starts `33b26e76`. The original56 synthetic runs
have208 output files reproduced from the revised sealed runtime. Historical
Python3.10.11 is out of support and requires explicit offline reproduction.
Read the prominent installation,model,warning and recovery actions in
[WARNINGS.md](WARNINGS.md). The canonical a104 executable remains unchanged.

The [Beagle guide](BEAGLE_WORKFLOWS.md) adds typed original phasing/reference
imputation for four pinned builds, with Java input/call/posterior validation.
The checked development JAR passed 176 focused tests, 42 packaged workflows and
24 failure controls on Java 21/25. Read the prominent phase, exclusion and
dependency actions in [WARNINGS.md](WARNINGS.md). It is available at
`build/literature-review/beagle-candidate-1/jlinalg-0.3.7.jar` (SHA starts
`5ed54e44`); the older canonical a104 executable is unchanged and lacks the new
Beagle/PLINK commands. No new full-project gate or release is claimed.

The same250 source identities now have604 individually reviewed roles and
127 supporting pointers. Cell Ranger adds44 source reviews distinguishing GEX,
ARC,ATAC,demultiplexing and downstream tools;its implementation is excluded at
the user's explicit request. Read [the exclusion and source review](CELLRANGER_SOURCE_REVIEW.md).
Tool-level counts are12 native subsets,33 upstream subsets,48 overlaps,272 missing
integrations and1 user exclusion,plus existing adapter/lookup/export categories.
Complete semantic review and implementation remain active.

The [native genotype-score guide](GENOTYPE_SCORE_WORKFLOWS.md) adds supplied-weight
diploid human autosomal BED scoring in Java, with exact effect/other alleles,
explicit imputation/omission/error policies, separate observed and denominator
counts, unreportable all-missing scores, bounded inputs and actionable quarantine.
The canonical source executable passed 1,593 tests/72 required suites, all 217
policy tests without skips and 28 earlier-tool regression groups. Native scoring
needs no original PLINK installation. Broader PLINK adapters remain open.

The [PLINK/GWAS source review](PLINK_SOURCE_REVIEW.md) corrects release identities,
recovers direct GWAS appendix/result roles and distinguishes genotype files,
annotation lookups and genuine executable use. The earlier PLINK source tranche had 2,422 observations;the current IGV-reviewed catalog has2,425;
32 new role reviews preserve cohort/model/unit boundaries. PLINK adapter work
continues, without claiming a new implementation badge from source curation.

The [native FLASH guide](FLASH_WORKFLOWS.md) adds Java paired-read reconstruction
without an external runtime, with 45 original reference workflows/5,185 pairs,
both quality encodings and orientations, gzip/interleaved input, barcode/header
mapping and actionable normalization/failure reports. Maximum overlap caps the
scoring denominator. The source audit now verifies 501 reviewed uses and 86
supporting pointers. Seven FIMO uses preserve original P/q thresholds and custom
empirical score procedures. The [DNA motif guide](FIMO_WORKFLOWS.md) documents
native Java P-value scans and the tested original FIMO 5.5.9 P/q adapter. Stored-hit
truncation fails even on empty exit-0 output; uncomputed full-mode q placeholders
are blank in canonical results. Missing or forbidden original dependencies skip
with exact recovery; native P scanning remains available without installation.

The [original Trim Galore guide](TRIM_GALORE_WORKFLOWS.md) adds tested unmodified
0.6.7/0.6.10 workflows with Cutadapt 5.2 and optional original FastQC 0.13.0.
It explains exact private runtime setup, Phred encoding, ordinary ASCII read
headers, UTF-8 recipes for Unicode Windows paths, orphan/rescue edge cases and
prominent skip/error recovery. The [native read guide](../../trim-galore-native-reads.md)
provides Java post-Cutadapt finalization and hardtrim without external software.
The same current canonical source-build JAR now includes both commands.

The [enrichment guide](ENRICHMENT_WORKFLOWS.md) adds native Java running scores,
original clusterProfiler/fgsea and explicitly separate legacy DOSE APIs. It
explains gene-set and rank inputs, engine/null differences, query backgrounds,
q-values versus adjusted P-values, incomplete testing families and exact runtime
recovery. VIPER/aREA original-engine validation awaits license eligibility.

The [kallisto guide](KALLISTO_WORKFLOWS.md) adds original 0.48.0 bulk
quantification through Java, sealed indexes, explicit library/strand/fragment
choices, legacy bias correction and verified plaintext bootstraps. Native Java
audits identities and abundance arithmetic. HDF5/Sleuth and BUS/UMI remain
unavailable through this adapter; the guide gives exact skip/recovery actions.
The canonical executable passed 1,593 tests with zero failures/errors; all 72
required suites ran without skips and five optional tests skipped. Original
Trim Galore passed 25 packaged calls/22 independent original comparisons, plus
two Unicode input/output checks; the native helper passed 40 packaged calls.

The [native transcript-import guide](TXIMPORT_WORKFLOWS.md) covers native
Salmon/kallisto/RSEM point estimates, gene summarization and four count-scaling
choices, with 204 original R cases and explicit uncertainty/length-offset
actions. It needs no quantifier runtime when importing existing files.

The [native quantile-normalization guide](QNORM_WORKFLOWS.md) adds finite-double
column normalization, explicit targets/ties, exact raw integer validation and
model warnings. It needs no Python runtime and is distinct from R qnorm.

The [deepTools guide](DEEPTOOLS_WORKFLOWS.md) covers native supplied-signal
methods and eight tested original workflows through Java, including reusable
region matrices, profiles/heatmaps, BAM summaries and Pearson/Spearman
correlation. The1,552-test gate and58actual workflow calls passed. Missing/zero
policies, exact models, ATAC all-tag/sequence/quality loss and figure presentation
limits require review. Unexposed package options remain open.

The [read-trimming guide](TRIMMOMATIC_WORKFLOWS.md) adds thirteen native Java
quality/length/MAXINFO steps and original Trimmomatic0.39/0.41 adapter clipping.
Declared Phred encoding, literal step order, forward-only cropping, four
paired/orphan files and dependency recovery remain explicit. Java 25 is installed
privately where permitted; older0.32/0.36 and whole-paper parity remain open.

Start with the [searchable offline catalog](../../../site/literature-review.html),
the [paper-by-paper catalog](catalog.md), and the
[prominent warnings and required actions](WARNINGS.md).

The [native sequence guide](NATIVE_SEQUENCE_WORKFLOWS.md) covers reproducible
paired subsampling, length/quality trimming, exact-reference extraction and
terminal-repeat scoring in Java, including poor-quality fallback warnings.

The [GATK guide](GATK_WORKFLOWS.md) adds typed germline/gVCF/filter workflows,
native reference metadata, explicit ploidy and missing-annotation choices, and
retained runtime/platform diagnostics. It distinguishes still-missing legacy and
somatic models. Sequencing QC now promotes all-filtered Cutadapt and source
FastQC findings through the final MultiQC warning/status/console outputs.

The [STAR guide](STAR_WORKFLOWS.md) adds native GTF inspection, sealed annotated
indices, splice alignment, distinct two-pass modes and raw strand-specific gene
counts. It documents the private Windows source initialization fix, BySJout
output-order handling, combined-mate filter thresholds and exact recovery steps.
STARsolo barcode/UMI processing and WASP/Hornet remain separate missing workflows.

The [native genomic-signal guide](GENOMIC_SIGNAL_WORKFLOWS.md) describes Java
bedGraph means and state/genome log2 enrichment, including explicit reference
universes, missing positions, zero signals and pseudocount choices. Peak calling
and assay normalization remain separate stages.

The [native track-peak guide](TRACK_PEAK_WORKFLOWS.md) adds supplied-score
threshold/gap/span calling and plateau summits, with actual MACS3 track-command
references and explicit float32, zero-fill and no-hit warnings. It does not run
the failed alignment-based caller or HMMRATAC.

The [REGENIE guide](REGENIE_WORKFLOWS.md) describes native Java FID/IID/table
validation, sealed whole-genome prediction bundles, quantitative/binary association
and burden/SKAT/ACAT/SBAT gene-mask workflows through pinned REGENIE 4.1.3.
Declared quantitative models remain quantitative even for 0/1 data. Coding,
alleles, missingness and correction choices are explicit; source-build warnings,
dependency skips and recovery steps stay prominent.

The [Java coordinate-conversion guide](COORDINATE_LIFT_WORKFLOWS.md) covers
directional chains, full exact reference dictionaries, aligned-base minMatch,
target-span caps and reciprocal criteria. Every original interval/status is
retained; unusable mappings and missing local data have prominent diagnostics
and recovery steps. The engine is bundled in Java and needs no external runtime.

**MACS callpeak is unavailable on the tested private Windows runtime:** its
scientific fixture crashed, and AnnData/HDF5 also failed to import. Keep affected
analyses skipped. The [MACS failure and recovery guide](MACS_RUNTIME_STATUS.md)
explains the required supported environment and scientific validation steps.

## Evidence and scope

The publication window is October 23, 2023 through October 23, 2026, inclusive,
using Europe PMC's first-publication date. No extension was required. Only the
three exact journals are eligible; other Nature-family journals are excluded.
The sample is purposive and limited to available open-access primary full texts.
It is not a systematic or representative sample of the field.

`papers.json` records DOI, PMID/PMCID, source links, dates, XML hashes, named tools,
paraphrased uses, software-version strings when explicitly found near a name, and
evidence paragraph locators/hashes. `search-provenance.json` records all search
queries and paginated response hashes. `intake-audit.json` retains exclusions
and retrieval failures. `bibliography.bib` contains all 250 references.

Tool extraction uses a named-software registry, methods/analysis section filters,
and context rules to exclude misleading ordinary words and wet-lab instruments.
For example, Eagle cell-culture medium, Fusion cloning kits, and a Hamilton STAR
robot must not become phasing, TWAS, or RNA-alignment evidence. The catalog retains
benchmark/comparison context separately. **Semantic completeness review is still
open:** some tools can be omitted, a selected paragraph may cover only one of a
tool's uses, and role summaries require paper-specific interpretation.

Six t-SNE uses have individually reviewed, paper-specific summaries, guarded by
DOI/PMCID and paragraph hashes in `tools/literature/reviewed-uses.json`. These
identify the measured inputs, published preprocessing/settings where stated,
and differences from the bounded native implementation. They do not establish
paper-wide software completeness.

Five additional uses in P001 were individually reviewed for adapter removal,
post-adapter fixed-base trimming, Bowtie 1 alignment, ribosome-profiling offsets
and STAR alignment. Bibliographic superscripts are removed only from matching
text, so a name such as `STAR` followed by citation 80 is detectable. Original
paragraph text and its evidence hash remain intact. Bowtie 1 is catalogued
separately from Bowtie 2. Enrichment history and previous catalog snapshots are
retained; the 250 paper identities stay fixed.

The [RNA alignment and counting guide](RNA_ALIGNMENT_COUNTING_WORKFLOWS.md)
adds featureCounts gene/peak/junction counts, minimap2 read/assembly mapping,
HISAT2 RNA alignment, and native Java annotation, splice, PAF and normalization
helpers. Read/pair units, strand and runtime/compiler warnings require review.

The [single-cell QC and SCTransform guide](SINGLE_CELL_QC_WORKFLOWS.md) adds
native sparse-count canonicalization, Bayesian doublet-score/error and NB residual
helpers, original Scrublet, and distinct standalone VST/Seurat SCTransform adapters.
Raw/estimated input, exact IDs, regression and expression-layer contracts are explicit.
Upstream model warnings and required dependency recovery remain prominent.

The [MAGMA guide](MAGMA_WORKFLOWS.md) adds native strand-aware gene-window mapping,
original gene/set/property and conditional/joint models, plus explicit build/LD/N,
phenotype-coding and private-runtime contracts. FUMA/R wrappers remain distinct.

The current audit verifies 462 individually reviewed tool uses and 67 supporting
paragraph pointers. It includes all 11 Trim Galore paper contexts and 36
enrichment reviews, along with
21 deepTools contexts, two pyBigWig library calls, qnorm and UCSC bigWigMerge,
and all
nine Trimmomatic contexts, BAMscale coverage and two FLASH merger uses, plus 21
MAGMA contexts and 12 related-wrapper/pipeline uses, 36
Scrublet/SCTransform contexts, 14 related single-cell tools, 42
featureCounts/minimap2/HISAT2 contexts, eight distinct R-interface/related-tool
uses, all
32 MACS-family uses, 23 REGENIE uses, 18 distinct tools in P163, five seqtk uses,
six GATK uses, and distinct legacy, somatic and phylogenetic methods. A REGENIE
mention that only listed available alternative tools was removed from P204;
the prior attribution remains in catalog history. P147 explicitly omitted
binary/Firth/SPA flags, and that model choice is retained in its summary.
The Trimmomatic review retains forward-only cropping, literal step order,
historical version limits and the source's TPM/count ambiguity. A Varioskan FLASH
plate-reader mention is excluded from paired-read merger evidence.

The [deepTools development guide](DEEPTOOLS_WORKFLOWS.md) records source-tested
native supplied-track arithmetic in the validated executable, its full and
packaged checks, and the original Windows failures/private Cygwin builds.
Validated original coverage, matrix and plotting operations retain their
declared model, typed-option and presentation limits; unexposed workflows remain open.
Additional assembly-curation uses retain their own supporting paragraph locators
and hashes. The source and public-catalog guards reject stale supporting evidence;
the searchable catalog exposes these locators in each evidence panel. This does
not establish semantic completeness for the other methods or papers.

The coordinate-conversion review distinguishes 20 reported UCSC/liftOver uses
from MungeSumstats, rtracklayer, the Bioconductor liftOver R workflow and CrossMap.
It removes pre-lifted GENCODE resource reuse, prior liftability criteria, a chain
download URL and a custom pangenome method from direct UCSC execution claims.
Additional reviewed range/QC/prediction/epistasis tools retain their own names,
models and paper-specific settings; following a harmonizer procedure is explicitly
distinguished from stated executable use. Full-paper completeness remains open.

Where a parameter paragraph continues a named method without repeating the
software name, a reviewed `method-details` pointer records a separate named
tool anchor, a shared specific method term and an explanation. Both paragraph
identities, hashes and the shared term are checked. The catalog displays that
link explicitly; it is not a claim of automated semantic completeness.

Long source paragraphs stay in the ignored `build/literature-review/` research
cache. They are not relicensed as GPL software or copied into the public catalog.
The original publishers/authors retain rights to article content. Bibliographic
metadata, links, hashes and our paraphrased catalog are separate from that content.

## Implemented first workflows

These commands are available in the source build. They have not been released.

For this local run, a separately validated executable is retained at
`build/literature-review/validated-cli/jlinalg-0.3.7.jar`. Its exact baseline,
SHA-256, test totals and exclusions are in `isolated-validation.json`;
`packaged-validation.json` records the executable workflows. This artifact
excludes concurrent uncommitted study-pipeline changes in the shared checkout.

```powershell
.\gradlew.bat check executableJar --no-daemon --no-parallel
java -jar build/cli/omicsmatic-0.3.7.jar signature-score --help
java -jar build/cli/omicsmatic-0.3.7.jar intervals --help
java -jar build/cli/omicsmatic-0.3.7.jar cell-embed --help
java -jar build/cli/omicsmatic-0.3.7.jar sequence-qc --help
java -jar build/cli/omicsmatic-0.3.7.jar alignment-tools --help
java -jar build/cli/omicsmatic-0.3.7.jar hts-tools --help
java -jar build/cli/omicsmatic-0.3.7.jar read-align --help
java -jar build/cli/omicsmatic-0.3.7.jar gatk-tools --help
java -jar build/cli/omicsmatic-0.3.7.jar star-tools --help
java -jar build/cli/omicsmatic-0.3.7.jar genomic-signal --help
```

### Rank-based signature scores

`signature-score` streams observations by row from a headered TSV whose first
column is `sample_id`, followed by finite measured feature values. Supply a GMT
file containing signature name, description and unique feature IDs.

```powershell
java -jar build/cli/omicsmatic-0.3.7.jar signature-score --method ucell `
  --matrix src/test/resources/signature-scores/expression.tsv `
  --gene-sets src/test/resources/signature-scores/signatures.gmt `
  --max-rank 30 --out build/review-ucell-example
```

- `ucell`: positive signatures and average descending ranks; normalized
  Mann-Whitney formula used in UCell 2.7.6+. Cutoff cannot exceed the measured
  feature count. Signed suffixes, smoothing and complete package parity remain
  outside this subset.
- `aucell`: normalized recovery AUC with an exclusive rank cutoff. Ties resolve
  in input feature order, which differs from upstream R's randomized ranking.
- `ssgsea`: raw integrated-walk scores with integer average-rank weights and
  configurable `--alpha` (default 0.25). This is not kernel GSVA and does not
  normalize scores across the dataset.

Missing genes default to an error. `--missing skip` explicitly changes the tested
signature; UCell also supports `--missing impute`, assigning absent genes the
cutoff rank. `coverage.tsv` records the measured/absent signature sizes. Rank
calculation is shared across signatures for each row. A cell score is descriptive;
donors or other biological replicates remain the unit of population inference.

The frozen fixtures compare 288 outputs from pinned upstream UCell, AUCell and
GSVA scoring functions. They do not exercise the entire R packages. Source
commits, hashes, R session and refresh script are retained under
`src/test/resources/signature-scores/` and
`tools/literature/verify_signature_scores.py`.

### Genomic interval operations

`intervals` provides intersection, merging, subtraction and union coverage.
Inputs are headered TSVs with `chrom`, `start`, `end`, `id` and optional `strand`.
Coordinates are zero-based and half-open; intervals must be nonempty and IDs
unique within an input. An augmented interval tree avoids an all-pairs scan.

```powershell
java -jar build/cli/omicsmatic-0.3.7.jar intervals --method intersect `
  --input features.tsv --mask regulatory-regions.tsv --genome-build GRCh38 `
  --out build/review-intersections
```

All inputs must use the declared assembly and exact chromosome labels. No
liftover or chromosome renaming is inferred. Coverage counts overlapping masks
only once. Merging joins bookended intervals by default. This is a documented
BEDTools-like subset, not complete BEDTools compatibility. Validation includes
the published BEDTools intersection example, nested/stranded randomized comparisons
against independent brute-force overlaps, boundary cases and full CLI workflows.

### Native exact t-SNE

`cell-embed --method tsne` implements exact two-dimensional t-SNE in Java and
needs no Python installation. Supply a headered TSV with unique `obs_id` values
and finite numeric component columns, typically PCA scores. Preprocessing is
explicit: the command does not normalize counts, select features or run PCA.

```powershell
java -jar build/cli/omicsmatic-0.3.7.jar cell-embed --method tsne `
  --matrix pca.tsv --perplexity 30 --iterations 1000 --seed 1 `
  --out build/review-tsne
```

The API is `org.jlinalg.embedding.Tsne.fit(observations, options)`. It calibrates
Gaussian conditional affinities to the requested perplexity, symmetrizes them,
and optimizes the Student-t map using seeded Gaussian initialization, early
exaggeration, momentum and adaptive gains. Defaults are learning rate 50 (with
the conventional factor-four gradient), exaggeration 12, and
`min(250, iterations/4)` early updates. `--learning-rate`, `--early-exaggeration`,
`--exaggeration-iterations`, and `--min-gradient-norm` make these choices explicit.

Exact optimization uses quadratic memory and computation. Limits are 3–2000
observations, at most 10000 components, `N*N*components <= 200 million`,
10000 iterations, and a 64 MiB CLI input. Use a scalable upstream implementation
for larger data. Perplexity must be greater than one and at most `N-1`. Tied
nearest neighbors can impose a higher minimum; unattainable calibration and
coincident observations produce an explicit failure. Uniform global distance
rescaling prevents overflow and preserves the affinity model; it does not
standardize individual components.

`results.tsv` preserves observation order and has `TSNE1` and `TSNE2` columns.
`session.yaml` records all effective settings, JVM version, initial/final KL,
entropy-calibration error and optimizer stopping reason. `diagnostics.tsv`
records the unexaggerated KL and the current gradient norm. Reaching an iteration
budget is reported as `iteration-limit`, not a claim of convergence. A run that
fails to improve KL retains diagnostics and `WARNINGS.md` and publishes no
successful coordinates. The CLI returns status 2 with clear corrective actions.

Frozen tests compare exact affinities, KL and gradients against scikit-learn
1.8.0, then independently check finite-difference derivatives, scale/translation
invariance, reproducibility, and local-neighbor recovery on structured data.
Reference dependency versions/hashes and refresh code are in
`src/test/resources/tsne/` and `tools/literature/verify_tsne.py`. Optimized
coordinates are not asserted to match a different optimizer. This implementation
follows [van der Maaten and Hinton (2008)](https://www.jmlr.org/papers/v9/vandermaaten08a.html);
it does not implement Barnes-Hut/FFT acceleration or out-of-sample transformation.

### Optional upstream cell representations

The adapter consumes supplied PCA coordinates with an `obs_id` first column.
It does not normalize counts, infer cell identities, or perform population
inference from clusters. It pins upstream package versions and records versions,
seed, graph definition, result identities, input/output hashes and process logs.

```powershell
python tools/literature/install_cell_dependencies.py --allow-install --allow-source-build
java -jar build/cli/omicsmatic-0.3.7.jar cell-embed --method umap `
  --matrix pca.tsv --python build/omics-cell-tools-env/Scripts/python.exe `
  --neighbors 15 --seed 1 --out build/review-umap
```

The installer uses a new private managed environment, retains each installation
attempt and pip report, and never modifies an unmanaged environment. Omit
`--allow-install` when installation is forbidden; dependencies are then explicitly
skipped. Source builds require the additional `--allow-source-build` flag.

UMAP uses the upstream Euclidean embedding. Leiden and Louvain operate on an
explicit weighted union kNN graph; this differs from Seurat SNN or Scanpy fuzzy
graphs. Exact graph construction has a documented work bound. Alternatively supply
the original weighted graph directly:

```powershell
java -jar build/cli/omicsmatic-0.3.7.jar cell-embed --method leiden `
  --nodes nodes.tsv --graph edges.tsv --resolution 1 --seed 17 `
  --python build/omics-cell-tools-env/Scripts/python.exe --out build/review-graph
```

`nodes.tsv` has one `obs_id` column listing every node, including isolates.
`edges.tsv` has `source`, `target`, `weight` columns in that order. Edges are
undirected and weights must be positive and finite. Self-loops, duplicate/reversed
edges, unknown endpoints and zero-edge graphs are rejected. No graph normalization
or neighborhood inference occurs. The canonical graph and original weights are
retained in `graph.tsv`; session metadata records isolates, objective and seed.
Limits are 100,000 nodes, 1,000,000 edges and 128 MiB per table. Do not combine this
form with `--matrix` or `--neighbors`. Both real engines passed a known two-community
fixture with an isolated node and repeatability checks. For P061 this accepts its
weighted confusion-matrix graph after explicit construction; its upstream matrix
construction and biological biclustering interpretation remain separate steps.

Harmony requires
metadata with an explicit batch column and the exact observation universe.

**Skipped and failed attempts remain visible.** A missing/incompatible dependency
produces `analysis-status.json`, `WARNINGS.md`, process logs and a manifest, returns
status 3 and publishes no successful `results.tsv`. Other execution failures
return 2 with recovery instructions. Installation success is separate from
analysis validation. See [WARNINGS.md](WARNINGS.md) for this environment's outcome.

### BWA and Bowtie 2 read mapping

The [read-alignment guide](ALIGNMENT_WORKFLOWS.md) covers sealed reference indexes,
official Bowtie 2 small/large binaries, unmodified-source BWA MEM/backtrack,
gzipped single/paired reads, sample metadata, exact primary-read validation and
actionable runtime/build failures. It connects reviewed paper settings to typed
options and distinguishes the separate, still-missing BWA-MEM2 implementation.

### SAMtools and BCFtools alignment/variant workflows

The [HTS workflow guide](HTS_WORKFLOWS.md) covers native Java FASTA indexing plus eleven typed source commands:
BAM selection, sorting/indexing, flagstat, a complete fixmate/markdup pipeline,
raw pileup, diploid/haploid variant calling, normalization, QUAL soft filters,
sample selection and variant statistics. It documents pinned Windows setup,
paper-specific settings, model choices, preserved outputs and exact skip/error
recovery actions. These are tested upstream 1.24 operations; published versions
and unexposed pipeline steps remain separate work.

### Picard alignment processing and QC

`alignment-tools` runs the official [Picard 3.5.0 release](https://github.com/broadinstitute/picard/releases/tag/3.5.0)
as a separate Java application. Its published JAR SHA-256 is checked before use;
it requires Java 17 or newer. This adapter exposes four operations, with typed
options and strict SAM/BAM checks; it does not implement all Picard programs.

```powershell
python tools/literature/install_picard.py --allow-download
java -jar build/cli/omicsmatic-0.3.7.jar alignment-tools --method sort `
  --input aligned.sam --picard build/omics-picard/picard.jar `
  --create-index true --out build/review-sorted
java -jar build/cli/omicsmatic-0.3.7.jar alignment-tools --method mark-duplicates `
  --input build/review-sorted/alignment.bam --picard build/omics-picard/picard.jar `
  --remove-duplicates true --out build/review-deduplicated
java -jar build/cli/omicsmatic-0.3.7.jar alignment-tools --method validate `
  --input build/review-deduplicated/alignment.bam --picard build/omics-picard/picard.jar `
  --out build/review-validation
java -jar build/cli/omicsmatic-0.3.7.jar alignment-tools --method alignment-summary `
  --input build/review-deduplicated/alignment.bam --reference reference.fa `
  --picard build/omics-picard/picard.jar --out build/review-alignment-metrics
```

Sorting defaults to coordinate order; `--sort-order queryname` is also checked.
Duplicate marking requires both a coordinate header and actual coordinate order;
it marks rather than removes by default. `--remove-duplicates true` requests removal.
Upstream default base-quality scoring/read-name parsing apply. Choose optical pixel
distance for your instrument explicitly (`--optical-distance`, default 100;
Picard recommends 2500 for relevant patterned flowcells). Review upstream warnings
and `duplication_metrics.txt`; PCR duplicates and optical duplicate estimates need
assay and read-name context. P007 used Picard 3.0.0 for ATAC-seq/CUT&Tag PCR duplicate
removal; our 3.5.0 fixture validation does not establish older-version equivalence.

Alignment summary requires a local FASTA and matching `.fai` and `.dict` sidecars;
their hashes are retained. CRAM/reference retrieval, RNA metrics and read-group
editing are outside this adapter. Default memory is 2048 MiB, sortable records
in memory 100,000 and timeout 3600 seconds; change the typed options to suit the
available resources. Temporary spilling remains inside the retained result bundle.

**Read the status and warnings.** A missing/wrong JAR or unavailable Java skips
with CLI status 3. Installation is explicit: omit `--allow-download` if forbidden;
the helper preserves unmanaged or corrupt installations and explains how to recover.
Execution failures return 2, quarantine partial outputs and publish no `results.tsv`.
Validation runs preserve their findings in `validation.txt`: warnings return 0,
errors return **4**, and both create prominent `WARNINGS.md`. Status 4 means the QC
ran and found errors; correct them before downstream analysis. Other upstream
warnings are promoted to `WARNINGS.md` and the console. Commands, version probe,
package checksum, input/output counts, hashes and logs are retained. See the
[upstream command documentation](https://broadinstitute.github.io/picard/command-line-overview.html)
for biological and sequencing-platform decisions.

The executable fixture also exercised paired reads: two complete pairs with one
duplicate pair; removal retained two aligned records, one of each mate, and full
mate validation passed. Evidence: `picard-paired-validation.json` and its retained
SAM/BAM/metrics bundles. On newer JVMs Picard may emit native-access warnings even
with JDK compression selected. They remain visible in `WARNINGS.md`; use a Java
17/21 runtime through `--java JAVA` if those warnings occur. They do not by
themselves mean the analysis failed.

### Sequencing quality control and adapter trimming

`sequence-qc` executes pinned Cutadapt 5.2, FastQC 0.13.0 and MultiQC 1.35. It
uses typed options, independent input/output validation, retained commands,
dependency versions/environment snapshots, source hashes and upstream logs.
Install only in an allowed environment:

```powershell
python tools/literature/install_cell_dependencies.py --profile sequence --allow-install
python tools/literature/install_fastqc.py --allow-download
```

These helpers use private directories and preserve existing unmanaged data.
The FastQC release archive must match the publisher SHA-256 before extraction;
the installed release retains its license, configuration and dependency files.
Existing verified dependencies can be used when further installation is
forbidden. Failed/forbidden installation returns an explicit skip and recovery
steps; successful installation is separate from successful analysis.

Input reads are unwrapped, four-line IUPAC DNA/RNA FASTQ, plain or gzip, using
Phred+33. The command checks every sequence/quality length and both mates'
identities/order after removing terminal `/1` or `/2`. It does not infer quality
encoding. Each read is limited to ten million bases; processing streams without
retaining the reads in memory.

```powershell
java -jar build/cli/omicsmatic-0.3.7.jar sequence-qc --method cutadapt `
  --python build/omics-sequence-tools-env/Scripts/python.exe `
  --reads R1.fastq.gz --reads2 R2.fastq.gz `
  --adapter3 AGATCGGAAGAGC --adapter3-2 AGATCGGAAGAGC `
  --minimum-length 20 --quality-cutoff 20 --out build/trimmed

java -jar build/cli/omicsmatic-0.3.7.jar sequence-qc --method fastqc `
  --fastqc-home build/omics-fastqc/FastQC `
  --reads R1.fastq.gz --reads2 R2.fastq.gz --out build/read-qc

java -jar build/cli/omicsmatic-0.3.7.jar sequence-qc --method multiqc `
  --python build/omics-sequence-tools-env/Scripts/python.exe `
  --reports qc-reports.tsv --out build/combined-qc
```

Adapter sequences are assay inputs; the examples do not infer the correct
sequence for a library. The Cutadapt workflow exposes regular 3-prime adapters,
3-prime quality trimming, `--cut-left` on both mates, minimum length, overlap,
error rate and cores. Paired reads are discarded together if either mate fails
minimum length. Original upstream processing order applies: a fixed cut inside
Cutadapt is not the same as P001's separate fixed-cut step after adapter removal.
Linked/5-prime adapters and demultiplexing require further integration. Outputs
include compressed trimmed FASTQ, `cutadapt.json`, `cutadapt.log` and validated
read-count summaries.

FastQC is launched through its compiled Java entry point, without a Python
launcher. It retains per-file HTML/ZIP reports and a module-status table, and
checks the report version, filename and read total. **WARN/FAIL quality flags
remain visible in `WARNINGS.md` and are not converted into an execution failure
or automatic read removal.** Interpret the modules in the assay/library context
before using the reads downstream.

The MultiQC manifest has columns `sample_id`, `fastqc_zip`, `cutadapt_json`;
provide one or both paths in each row, relative to the manifest or absolute.
Sample IDs are unique ignoring case and contain 1–100 ASCII letters, digits,
underscore, dot or hyphen. Reports are explicitly copied and hashed; scanning
is restricted to those staged inputs. Naming is explicitly mapped to sample
IDs, then exact identities and unscaled raw read counts are checked against
the sources. This prevents silent overwrites when original FASTQ filenames
coincide. Limits are 10,000 rows, 64 MiB per report and 2 GiB total staging.
The HTML and central raw JSON exports remain available. MultiQC AI summaries,
version checks and MegaQC uploads are disabled. `MULTIQC_*` environment overrides
are excluded from child processes; discovered standard user config files are
hashed in the environment snapshot, and naming/output identity checks still
apply.

Unavailable/incompatible dependencies return status 3 with a persisted skip.
Other failures return status 2. Both retain actionable diagnostics; generated
partial analysis outputs are quarantined under `partial/` and no successful
`results.tsv` is published. A completed FastQC run can carry QC findings while
returning status 0. Use a new output directory after correcting the cause.

Real upstream tests cover exact and partial adapter matches, quality tails,
minimum-length filtering, paired fixed cuts/order, low-quality FastQC flags,
and two-sample aggregation with colliding original filenames and different
read counts. The first MultiQC fixture exposed its 1.35 export-layout change;
the adapter now validates the actual `report_saved_raw_data` export. This is a
documented workflow subset, not a claim that every cited package version or
paper-specific option is reproduced.

### Native post-adapter fixed trimming

`sequence-qc --method trim-fixed` performs fixed-span clipping directly in Java.
It exposes the P001 FASTX-Trimmer role as an independent post-adapter step:

```powershell
java -jar build/cli/omicsmatic-0.3.7.jar sequence-qc --method trim-fixed `
  --reads build/trimmed/trimmed_R1.fastq.gz --first-base 2 `
  --out build/post-adapter-clipped
```

Positions are one-based and inclusive on the supplied read. `--last-base 0`
(default) retains through the end; a specified end beyond the read is clamped.
`--minimum-length` defaults to one. Missing/short retained spans are discarded.
With `--reads2`, both mates use the same span and the pair is discarded if
either fails. Headers and clipped qualities are preserved; plus lines are
canonicalized. Empty retained output produces a prominent warning and count
summary. Invalid inputs quarantine partial outputs and return status 2.

The public API is `FixedReadTrimmer.clip(read, options)`, supported by streaming
`FastqIO.Reader`/`Writer`. Eighty frozen results compare against actual Cutadapt
5.2 fixed-cut/length/filter runs, independently checking coordinates, quality
alignment and filtered identities. Fixtures/provenance are under
`src/test/resources/fixed-trim`; refresh with
`tools/literature/verify_fixed_trim.py`. This independently implemented span
operation uses FASTX-Trimmer-like coordinates; full FASTX-Toolkit programs,
FASTA and Phred+64 modes are outside its contract.

### Explicit R Harmony engine on Windows

The R Harmony 2.0.5 engine installs and runs on this Windows environment. The
failed harmonypy 2.1.0 attempt remains a separate Python-engine skip. Select
the R engine explicitly; no automatic result substitution occurs.

```powershell
& 'C:/Program Files/R/R-4.6.1/bin/Rscript.exe' --vanilla `
  tools/literature/install_harmony_dependencies.R `
  build/omics-harmony-r build/literature-review/harmony-r-dependency allow

java -jar build/cli/omicsmatic-0.3.7.jar cell-embed --method harmony --engine r `
  --rscript 'C:/Program Files/R/R-4.6.1/bin/Rscript.exe' `
  --r-library build/omics-harmony-r --matrix pca.tsv `
  --metadata cells.tsv --batch batch --seed 1 --out build/harmony-r-results
```

Adjust the Rscript path to the installed R runtime. The helper checks the pinned
version, installs only required dependencies in a private library, and preserves
an unmanaged existing library. Replace `allow` with `forbid` to prohibit new
installation. CRAN Windows binaries avoid the Python package's MSVC build issue;
installed package versions, paths and checks are retained. Missing or incompatible
dependencies still skip with status 3 and explicit recovery actions.

Input PCA/metadata are headered TSVs with the same unique `obs_id` universe;
metadata is aligned by ID. At least two nonblank batches and finite nonzero
observation rows are required. Limits are 4–100000 observations, 256 components,
five million input coordinate values, ten million observation-cluster entries,
and 128 MiB per input table. Default clusters are
`min(100,max(2,round(N/30)))`, deliberately avoiding the upstream one-cluster
default on tiny datasets. Parameters include `--theta 2 --lambda 1 --sigma 0.1
--iterations 10 --early-stop true`; this adapter uses fixed positive lambda
and one core. Optional `--clusters` and a nonnegative 32-bit seed are explicit.

Outputs preserve IDs/order and all coordinate dimensions. R session/package
versions, effective settings, the upstream algorithm-options object, exploratory
before/after batch centroids, commands and hashes accompany the corrected
coordinates. The adapter records the requested iteration/early-stop settings
without claiming an independently verified convergence state. Upstream warnings
remain visible. Real tests check deterministic repeat, metadata reordering,
batch-shift reduction and retained independent cell-type signal on a balanced
synthetic fixture. This does not establish parity with Python/legacy Harmony
or prove valid correction when batch and biology are confounded.

## Reproduce the catalog

```powershell
python -m unittest discover -s tools/literature -p 'test_*.py'
python tools/literature/collect_omics_review.py --workers 3 --limit-per-journal 160
python tools/literature/audit_catalog.py
python tools/literature/render_review.py
```

For a registry expansion after freezing the cohort, use
`python tools/literature/enrich_fixed_catalog.py` followed by the audit and
renderer. It retains all 250 paper identities and records added/removed tool
observations in `catalog-enrichment.json`.

The first run downloads public source texts into the ignored build cache. Later
runs re-extract cached sources. Do not run `gradlew clean` before the offline
catalog audit unless you intend to reacquire the source cache and optional
environment. The full-source audit checks all 250 DOI/source identities and every
published paragraph hash. `SHA256SUMS` covers the published catalog bundle.

The [implementation queue](implementation-plan.md) and `tool-inventory.json`
distinguish missing tools, related existing methods, existing adapters/lookups,
and newly validated subsets. Complete the remaining integrations and semantic
coverage review before marking the overall goal complete.

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>


## MALT family source types and required actions

Three source-reviewed tool additions retain separate provenance: MALT and HOPS have main-article JATS anchors; MaltExtract is named in the P002 supplementary DOCX, section 3.3. Its `evidence_source_kind` is `supplementary-docx`, and paragraph index 246 is zero-based over all Word paragraphs, including empty ones. It is not a main-article paragraph. MALT's four supplementary supporting pointers identify the separate custom 0.5.2 reference-building/screening role. The version is 0.5.2 followed by superscript citation 61; the concatenated text is not version 0.5.261.

These additions improve the catalog and add no whole-tool or biological credit. The source-tested MALT 0.4.1 development controller does not fulfill the separate 0.5.2 role. Complete HOPS and MaltExtract operations remain unfinished; their unreported versions, settings and resource choices remain unknown. See `MALT_ALIGNMENT.md` and `MALT_HOPS_PAPER_ROLES.md`.

**Required action:** match the declared source version and operation, qualify a permitted runtime, provide the complete dated reference/mapping and query populations, and retain original warnings and failures. If any prerequisite is unavailable or cannot be installed, skip its dependent analysis. A small software-control index does not reproduce the historical 91-spirochete or 7,508-genome bacterial analyses. Insufficient-read candidates remain unassessable.

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>

</details>
