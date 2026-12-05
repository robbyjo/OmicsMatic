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

Use the pinned runtime for HMC fits. Inspect reference cell type, model design, divergences and posterior uncertainty. CIBERSORTx bulk deconvolution in P046 and P148 remains pending.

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

Check WARNINGS.md and select the paper’s edition, reference, algorithm and library pairing. BWA-meth for bisulfite data remains pending. Confirm the unusual release identifiers in P203 and P248 before rerunning them.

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

| Paper / label | Individually reviewed source use |
| --- | --- |
| P086 / combat | Names ComBat_seq for cross-laboratory transcriptome batch adjustment. The paper attributes it to DESeq2 and describes transformed/z-scored data; the actual function is supplied by sva and expects counts. |
| P108 / combat | Uses ComBat from sva 3.46.0 to remove collection-site effects from continuous variance-stabilized gene and isoform expression in the adult brain reference panel. |
| P108 / sva | Uses the sva 3.46.0 package as the provider of ComBat site-batch correction; the paragraph separately describes HCP latent factors. |
| P128 / combat | Uses longitudinal ComBat to harmonize repeated hippocampal volumes while preserving age, sex, race/ethnicity and diagnostic status. |
| P176 / sva | Uses surrogate-variable adjustment in RNA-seq. The linked author script calls svaseq on DESeq2-normalized counts with a genotype full model and intercept-only null model, then includes SV covariates in differential expression. |
| P185 / sva | Uses SVA 3.46.0 in the cartilage methylation analysis and reports no significant surrogate variables after accounting for batch. |

---

# Current original FlashPCA genetic-PCA checkpoint

250 frozen papers; 453 labels and 492 provider definitions; 178 scoped families (35 native, 143 upstream), 1,848 individually reviewed uses and 886 pending uses. FlashPCA replaces an earlier generic method-overlap label with one original-runtime family; 247 labels remain missing. Four distinct primary roles and cited method families are reviewed. Only P240 explicitly reports2.0; other exact author versions remain unresolved. This is source-build qualification, not a released binary, website deployment or completion of the full goal.

**Warnings and required actions:** Require COMPLETED.json and successful fresh flashpca-tools --verify; inspect WARNINGS.md, input/output audits, original logs and failures. SKIP3: supply or install the named permitted prerequisite, then retry NEW paths; dependent analysis is skipped. FAIL2: fix the named source/runtime/input, numerical, capacity or cancellation cause and retry NEW paths; no partial result admitted. Commands install nothing. Official static downloads crashed on the qualified host; tested unchanged-source builds are separate private runtimes. Native matrix residual checks are not a formal global top-k certificate. Preserve producing JARs, bindings, source, inputs and failed attempts.

See [workflow guide](../../flashpca-tools.md), [all four source roles](../flashpca-source-audit/ROLES.json) and [qualification](../flashpca-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

| Paper | Reviewed use | Reported version |
| --- | --- | --- |
| P023 | FlashPCA2 computes twenty rare-variant PCs from a uniformly sampled rare-variant panel (MAC >20, MAF <1%) for the All of Us burden analysis; sixteen supplied common PCs are separate. | None |
| P115 | FlashPCA generates twenty genetic PCs for a 337,129-person UK Biobank ancestry subset; the PCs and genotyping-array covariates enter downstream PLINK2 GWAS models. | None |
| P118 | FlashPCA computes twenty PCs plus eigenvalues, loadings and variance explained for 337,126 unrelated white British UK Biobank participants using 68,619 LD-pruned common SNPs. | None |
| P240 | FlashPCA2.0 computes ATLAS genetic PCs after genotype QC; the source explicitly describes MAF <15% and HWE p>0.001, followed by a separate K-nearest-neighbor ancestry assignment using 1000 Genomes. | 2.0 |

---

# Current native MatrixEQTL additive checkpoint

250 frozen papers; 453 named labels and 492 provider definitions; 177 scoped families (35 native, 142 upstream), 1,844 individually reviewed uses and 890 pending uses. MatrixEQTL adds one bounded native additive family by replacing an earlier method-overlap label; the missing-label count remains 247. Four primary-paper roles are reviewed without claiming whole-paper reproduction. This is source-build qualification, not a released binary, website deployment or completion of the full goal.

**Warnings and required actions:** Require analysis-status.json result_admitted=true and inspect WARNINGS.md. SKIP3: supply the named permitted prerequisite or allow execution and retry NEW output; dependent work is skipped. FAIL2: fix the named input, integrity, numerical, cancellation or capacity cause and retry NEW output; no partial result admitted. Native analysis needs no R installation. Keep producing JARs, captured inputs and failed attempts. Package BH is not author permutation FDR; stratum populations, counted allele, PEER/PC preparation and block-permutation plans must be explicit.

See [workflow guide](../../matrixeqtl-native.md), [all four source roles](../matrixeqtl-source-audit/ROLES.json) and [qualification](../matrixeqtl-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

| Paper | Reviewed use | Reported version |
| --- | --- | --- |
| P169 | Matrix eQTL 2.3 fits cis expression associations in GTEx transverse-colon and SOCCS mucosa cohorts; the study separately prepares expression residuals, restricts loci/MAF and combines associations for SMR. | 2.3 |
| P185 | MatrixEQTL 2.3 tests cis methylation QTLs within 500 kb after explicit genotype-PC, methylation-PC, sex and batch adjustment; significance uses FDR or Bonferroni from the total tested-pair count. | 2.3 |
| P213 | MatrixEQTL supplies stratified SNP-gene effect estimates and standard errors for comparison across sexes and cell types; the paper then applies chromosome-level FDR, lead selection and an opposite-sex consistency filter. | None |
| P219 | MatrixEQTL 2.3 tests adjusted skin-methylation residuals against genotypes, retaining cis p<1e-3 and trans p<1e-5; twenty genotype permutations preserve twin pairs within zygosity groups for subsequent empirical FDR. | 2.3 |

---

# Current GraphTyper joint-calling checkpoint

250 papers, 453 named labels, 492 providers and 2,734 observations; 1,840 reviewed / 894 pending uses. 176 scoped families: 34 native +142 upstream. GraphTyper adds one scoped upstream joint-calling family and four reviewed source roles, with no new observations or extra native-family credit. 247 labels remain missing. The full goal remains active.

**Warnings and required actions:** WARNINGS AND REQUIRED ACTION: require COMPLETED.json and exact-producer fresh replay; inspect every original log, warning and native reference/alignment/index/VCF audit. Missing/forbidden prerequisites produce SKIP3 and skip dependent analysis: supply/install where permitted and retry NEW paths. Invalid/changed source, reference, indexes, samples, data or runtime, failed calling/QC, cancellation or capacity exhaustion produce FAIL2 with no complete result. Preserve all attempts and exact producing JARs. Do not repair sample/contig identities, silently reinterpret reported HQ criteria, reconstruct raw quality features from rounded VCF values, or substitute sorted merge for a failing no-sort policy without an explicit choice. The v1.4 internal version and fixed human header lengths remain retained. Cell Ranger stays excluded; MaxQuant stays pending with runtime analyses skipped. Literature HTMLs remain withheld from Pages.

See [workflow guide](../../graphtyper-tools.md), [all four source roles](../graphtyper-source-audit/ROLES.json) and [qualification](../graphtyper-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

| Paper | Reviewed use | Reported version |
| --- | --- | --- |
| P116 | Used GraphTyper v2.7.5 for joint variant calling after duplicate and genome-coverage screening of sequenced samples; VEP consequence annotation and reported variant-information criteria were separate steps. | 2.7.5 |
| P132 | Used GraphTyper v1.4 for joint variant calling from Icelandic and UK Biobank whole-genome data before long-range phasing and imputation into the corresponding genotyped cohorts for CH GWAS. | 1.4 |
| P149 | Used GraphTyper to identify and jointly call SNPs and indels in Icelandic, Scandinavian and US sequencing datasets before cohort-specific phasing, imputation and migraine association analyses. Code availability identifies v2.0-beta and GPLv3. | 2.0-beta |
| P152 | Used GraphTyper v2.7.1 with GATK HaplotypeCaller in whole-genome variant processing. The analysis preparation also excluded variants failing a previously published GraphTyper HQ definition before PGEN conversion and association analysis. | 2.7.1 |

---

# Current velocyto counting checkpoint

250 papers, 453 named labels, 492 providers and 2,734 observations; 1,836 reviewed / 898 pending uses. 175 scoped families: 34 native +141 upstream. Velocyto adds one scoped upstream counting family and four reviewed source roles, with no new observations or extra native-family credit. 248 labels remain missing. The full goal remains active.

**Warnings and required actions:** WARNINGS AND REQUIRED ACTION: require completed capture and exact-producer fresh replay; inspect original logs and input/reference/mask/count audits. Missing/forbidden prerequisites produce SKIP3 and skip dependent analysis: supply/install where permitted and retry NEW paths. Invalid/changed data/source/runtime, failed model/QC, cancellation or capacity exhaustion produce FAIL2 with no complete result. Preserve every attempt. Do not drop cells/reads to fit uint16, repair CB/reference identities, patch original peek or repeat parsing, or substitute S+U+A for S+U. Review explicit Counter API uint64 as different integer behavior. Preserve exact JARs and effective runtime roots/symlink targets. Cell Ranger remains excluded; MaxQuant pending with runtime analyses skipped. Literature HTMLs remain withheld from Pages.

See [workflow guide](../../velocyto-tools.md), [all four source roles](../velocyto-source-audit/ROLES.json) and [qualification](../velocyto-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

| Paper | Reviewed use | Reported version |
| --- | --- | --- |
| P051 | Generated spliced/unspliced count data with velocyto v0.17.17 from BD Rhapsody alignments after antibody-alignment removal and MA-to-UB UMI-tag preparation, using mouse GRCm38/gencodevM19 annotation. Experiments were concatenated; Seurat/scVelo performed later selection, normalization and stochastic velocity modeling. | 0.17.17 |
| P064 | Counted spliced and unspliced gene-expression matrices from each supplied single-cell/single-nucleus BAM with velocyto, summed those two matrices to form each sample total, then concatenated samples within species. | None |
| P117 | Used velocyto.py v0.17.17 to generate spliced and unspliced count matrices; scVelo v0.2.4 supplied stochastic transcriptional dynamics and PAGA transition analysis for the selected mouse cell clusters. | 0.17.17 |
| P228 | Reported generating spliced/unspliced read counts with Velocyto from existing Cell Ranger output. Subsequent scVelo analysis was invoked through the separate R package velociraptor. | None |

---

# Current Popcorn workflow checkpoint

250 papers, 453 named labels, 492 providers and 2,734 observations; 1,832 reviewed / 902 pending uses. 174 scoped families: 34 native +140 upstream. Popcorn adds one scoped hybrid upstream family and five reviewed source roles, including one recovered uppercase observation. 249 labels remain missing. The full goal remains active.

**Warnings and required actions:** WARNINGS AND REQUIRED ACTION: inspect original logs, full input/output audits and failure files. Require completed capture plus exact-producer fresh replay. Missing/forbidden prerequisites produce SKIP3 and skip dependent analysis: supply/install only where permitted and retry NEW paths. Invalid/changed data/source/runtime, failed model/QC, cancellation or capacity exhaustion produce FAIL2 with no complete result. Preserve all attempts. Do not clamp rho, repair identifiers, change score M, collapse effect/impact mode or substitute a null-zero test/bootstrap for original null-one/jackknife. Reference compute requires explicit single-chromosome ordered consistent panels. Keep exact JARs and effective runtime roots/symlink targets. Literature HTMLs remain withheld from Pages. RFMix SIS-dependent work remains skipped, Cell Ranger excluded and MaxQuant pending with runtime analyses skipped.

See [workflow guide](../../popcorn-tools.md), [all five source roles](../popcorn-source-audit/ROLES.json) and [qualification](../popcorn-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

| Paper | Reviewed use | Mode / reported version |
| --- | --- | --- |
| P035 | Estimated genetic-impact correlations for psychiatric traits across European, East Asian and African ancestry groups using Popcorn and ancestry-specific 1000 Genomes references; comparisons included several African reference choices. | genetic-impact / None |
| P105 | Used Popcorn v1.0 with precomputed European/East Asian 1000 Genomes covariance scores, HapMap3 variants and MHC exclusion to estimate cross-ancestry peptic-ulcer correlations. Methods say genetic effect; results use genetic-impact notation, so the command mode remains ambiguous. | unresolved-effect-vs-impact / 1.0 |
| P112 | Generated European/African 1000 Genomes cross-ancestry covariance scores with POPCORN, then correlated the African-ancestry cannabis use disorder GWAS with traits having available allele frequencies and sample counts. | unreported / None |
| P150 | Estimated European/East Asian metabolic-syndrome genetic-effect correlation with Popcorn v1.0, MAF above 0.01 and precomputed European/East Asian 1000 Genomes Phase3 scores; the stated target is correlation of per-allele effects. | genetic-effect / 1.0 |
| P199 | Benchmarked Popcorn alongside Logica and XPASS in simulated LD-independent regions and real cross-ancestry traits. The methods explicitly run compute followed by fit -v; they use Popcorn correlation estimates and SEs to derive an additional null-zero Wald test, while Popcorn reports a null-one test. | not-established-from-default-description / None |

---

# Current standalone WASP workflow checkpoint

250 papers, 453 named labels, 492 providers and 2,733 observations; 1,827 reviewed / 906 pending uses. 173 scoped families: 34 native + 139 upstream. WASP adds one scoped original mapping family; 250 labels remain missing. The full goal remains active.

**Warnings and required actions:** WARNINGS AND REQUIRED ACTION: inspect all original logs and input/output audits, require completion plus exact-producer fresh replay, and retain every attempt. Missing/forbidden prerequisites produce SKIP3 and skip dependent analysis; supply/install the named software or input only where permitted and retry NEW paths. Invalid/changed bytes, QC/native disagreement, cancellation or resource exhaustion produce FAIL2 and no complete result. Native BAM audits retain records/maps in JVM memory; declared capacities do not reserve heap or establish whole-genome scale. Source quality/orientation conventions, unordered paired CIGAR comparison and partial-GT masking remain explicit; lossy converter truncation and retained wrong-chromosome matches fail admission. Empty final BAM skips downstream analysis. RFMix SIS-dependent analysis remains SKIPPED; legacy RFMix1.5.4 remains unavailable and v2 is not a substitute. Cell Ranger remains excluded; MaxQuant remains pending with runtime analyses skipped. ConstructASCATFiles/PREASCAT permission remains pending. Literature HTMLs remain withheld from Pages.

See [WASP workflow guide](../../wasp-tools.md), [source roles](../wasp-source-audit/ROLES.json) and [qualification](../wasp-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

| Paper | Reviewed interpretation | Runtime scope |
| --- | --- | --- |
| P007 | Applied the paper-linked Hornet modification of WASP to retain stable allele-swapped remapping positions in hybrid-species expression analysis. | FULL_HORNET_PIPELINE_PENDING_NATIVE_ALLELE_COMPONENT_AVAILABLE |
| P073 | Used the built-in STARsolo WASP mode with a prepared sample VCF, then selected unique proper pairs passing that filter in barcode/UMI-aware RNA processing. | STARSOLO_BUILT_IN_MODE_PENDING |
| P157 | Explicitly omitted the GTEx WASP and z-score filters when preparing the study sQTL analysis; this mention does not describe running WASP for that step. | OMITTED_STEP_NO_WASP_RUNTIME_REQUIRED |
| P187 | Removed allelic mapping bias from donor/cell-type pseudobulk ATAC BAMs using WASP0.3.4; remapped with BWA-mem0.7.17 -M -I250,150 as the authors stated approximation of Cell Ranger alignment. | SCOPED_ORIGINAL_STANDALONE_MAPPING_AVAILABLE_AUTHOR_RECIPE_UNQUALIFIED |

---

# Current RFMix workflow checkpoint

250 papers, 453 named labels, 492 providers and 2,733 observations; 1,825 reviewed / 908 pending uses. 172 scoped families: 34 native + 138 upstream. RFMix adds one scoped original-v2 upstream family; 251 labels remain missing. The full goal remains active.

**Warnings and required actions:** SIS-dependent analysis SKIPPED: inspect original logs and output audits; require exact-producer fresh replay before using MSP/FB/Q. P041 reports v1.5.4, whose original runtime remains unavailable/skipped; v2 is not a substitute. Supply a permitted provenance-backed v1.5.4 archive or retain that skip. P142 version remains unreported. P229 reported 0.2 cM windows differ from inspected current 50/5 SNP defaults: declare actual settings and never infer author equivalence. Missing/forbidden prerequisites produce SKIP3; install only where permitted or supply the named input/runtime/helper/index. Invalid/changed data, runtime, producer, model/QC, cancellation or resource exhaustion produce FAIL2 with no complete result; preserve attempts, correct the cause and retry NEW paths. Original upstream academic-use terms apply. Cell Ranger remains excluded; MaxQuant remains pending with runtime analyses skipped. ConstructASCATFiles/PREASCAT code-use permission remains pending. Literature HTMLs remain withheld from Pages.

See [RFMix workflow guide](../../rfmix-tools.md) and [qualification](../rfmix-validation/QUALIFICATION.json). Earlier checkpoints below are historical.

| Paper | Reported version | Reviewed use | Runtime scope |
| --- | --- | --- | --- |
| P041 | 1.5.4 | Used RFMix1.5.4 local ancestry to retain genomic regions where both haplotypes were Indigenous Australian or Papuan and mask other ancestry; used estimates to verify global ancestry and support ancestry-specific demographic analyses. | Legacy v1.5.4 skipped; v2 is not a replacement. |
| P142 | unreported | Ran RFMix separately by chromosome with three reference groups of92 individuals each (European, African and Native American), using TOPMed SNPs with MAF>0.05. Averaged per-locus local ancestry to obtain chromosome-level African ancestry for association with mosaic chromosomal alterations. | Scoped v2 adapter; exact author recipe remains unqualified. |
| P184 | 2 | Used RFMix v2 genetic-ancestry estimates during MHIB cohort curation to exclude participants whose inferred ancestry disagreed with self-reported ethnicity. RFMix was explicitly excluded from the Diet Network performance benchmark; introductory/discussion comparisons are separate from this curation role. | Scoped v2 adapter; exact author recipe remains unqualified. |
| P229 | 2 | Used RFMix v2 local ancestry on Eagle-phased Omani genotypes and phased1000Genomes GRCh38 references, reporting10 EM iterations,10 admixture generations and default0.2cM windows. Reused ancestry output for excess-ancestry summaries, MultiWaver2.0 tract dating and ABC summary statistics. | Scoped v2 adapter; exact author recipe remains unqualified. |

---

# Current supplementary PDF evidence checkpoint

250 papers, 453 named tool labels, 492 providers and 2,733 observations; 1,821 reviewed / 912 pending uses. 171 scoped families remain: 34 native + 137 upstream. ConstructASCATFiles and PREASCAT are now canonical supplement-backed observations; neither receives implementation credit. 252 labels remain missing. The full goal remains active.

**Warnings and required actions:** SKIP3: ConstructASCATFiles/PREASCAT runtime analyses are skipped pending applicable license or permission from their own analysis-code rights holders. Obtain that permission before preparing and validating a private runtime, or retain the skip. Neither was installed, executed or redistributed. A bundled third-party license does not cover the authors' own code. Paper versions are unreported; inspected repository commits are not asserted author versions. The PDF parser reports a cross-reference table correction; original PDF bytes are unchanged, and the diagnostic identities/counts are retained. Raw PDFs/page text remain private. Missing permitted PDF/XML/parser prerequisites skip source validation (exit 3); changed evidence fails (exit 2). Restore the exact source/parser or correct a new reviewed locator in NEW paths; do not refresh old seals. Cell Ranger remains excluded; MaxQuant runtime remains skipped/pending. Literature HTMLs remain withheld from Pages.

See [PDF evidence guide](../SUPPLEMENTARY_PDF_EVIDENCE.md). Earlier status checkpoints below are historical.

---

# Omics and GWAS paper catalog

250 papers; 405 named tools; 2479 paper-tool observations.

Window: 2023-10-23 through 2026-10-23, inclusive. No extension was required.

This is a purposive open-access full-text sample, not a systematic or representative literature review. Methods-section extraction and context checks supply source-linked tool uses. The registry-bounded inventory can omit software or choose a partial description; semantic completeness review remains open. A related OmicsMatic method does not establish upstream package equivalence.

[Searchable offline view](../../../site/literature-review.html) · [Tool inventory](tool-inventory.json) · [Implementation queue](implementation-plan.md) · [Warnings and next actions](WARNINGS.md)

## P001: NAC controls nascent chain fate through tunnel sensing and chaperone action

Nature · 2025-12-22 · [DOI](https://doi.org/10.1038/s41586-025-10058-2) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13043293/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | The results and multiple figures credit AlphaFold models for structural comparisons involving the nascent polypeptide-associated complex. The article explicitly names multimer modeling. | Discussion |
| Bowtie 1 | Used Bowtie 1.3.1 to exclude ribosomal-RNA reads and align retained reads against the study transcript reference based on WBcel235 gene isoforms. | Methods / Data analysis / Data processing |
| Cutadapt | Removed adapter sequence from demultiplexed ribosome-profiling reads using Cutadapt 1.4.2, before the separate fixed-base trimming step. | Methods / Data analysis / Data processing |
| FASTX-Toolkit | Removed the first 5-prime nucleotide after adapter trimming, using FASTX-Trimmer. | Methods / Data analysis / Data processing |
| riboWaltz | Estimated ribosome-profiling offsets; the analysis excluded fragment lengths without triplet periodicity. | Methods / Data analysis / Data processing |
| STAR | Aligned membrane-fractionation RNA-seq to the study transcript reference; counts supported translation-efficiency and membrane-bound RNA comparisons. | Methods / Data analysis / Membrane fractionation and RNA-seq |

XML SHA-256: `645d5c15b9ceea344d5be2d58a19ccbc7466093b40c8fdfef9d4ac9ebad1f076`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P002: Ancient genomes reveal a deep history of Treponema pallidum in the Americas

Nature · 2024-12-18 · [DOI](https://doi.org/10.1038/s41586-024-08515-5) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11964931/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ADMIXTURE | Estimated ancestry-component proportions for ancient human individuals using continental reference populations and, separately, Indigenous American reference populations; both panel analyses selected K=5 by minimum cross-validation error. | Methods / Human ancestry analyses |
| AdmixturePlotter | Used AdmixturePlotter alongside ADMIXTURE to compare cross-validation errors and handle ancestry-component results for continental and Indigenous-American panels, both reporting K=5. | Methods / Human ancestry analyses |
| BEAST | Bayesian phylogenetic inference and divergence analysis. | Methods / Molecular dating |
| BEDTools | The authors summarized the fraction of each investigated gene covered and plotted the gene-level results. | Methods / Virulence factor analysis |
| BWA | The human ancestry analysis mapped preprocessed reads to GRCh37 with BWA 0.7.12 and a seed length of 32. A separate historical screening workflow lists BWA 0.7.17. | Methods / Human ancestry analyses |
| HOPS | Used the HOPS workflow to assess pathogen candidates from MALT screening and damage-related profiles. Candidates with too few reads to assess remained unassessable; this did not establish absence. | Methods / Computational screening for T. pallidum DNA |
| MALT | Used MALT within eager/HOPS for ancient-pathogen screening against a stated 2017 database. Separately built a 91-spirochete custom index and screened 36214 sequencing datasets with MALT 0.5.2, BlastN/SemiGlobal, identity 90%, up to 25 alignments per query and 100000 per reference, followed by target extraction and a separate bacterial rescreen. | Methods / Computational screening for T. pallidum DNA |
| MaltExtract | Used MaltExtract on custom-screening RMA6 output to identify Treponema pallidum subsp. pallidum candidates. Extraction was followed by manual summary/damage assessment and a separate screen against 7508 bacterial genomes. | Supplementary information / 3.3 Candidate identification and RMA extraction; supplementary DOCX: https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41586-024-08515-5/MediaObjects/41586_2024_8515_MOESM1_ESM.docx |
| Nextflow | Used Nextflow21.04.1 to orchestrate nf-core/eager2.4.4 for ancient-DNA read processing, human-read removal and HOPS assessment of MALT output. The described pipeline includes adapter/quality trimming, mapping, MAPQ filtering, duplicate removal and damage profiling. | Methods / Computational screening for T. pallidum DNA |
| nf-core | Reusable sequencing analysis pipelines. | Methods / Computational screening for T. pallidum DNA |
| nf-core/eager | Processed ancient-DNA shotgun and human-enriched capture data using nf-core/eager 2.3.4, coordinating preprocessing/mapping and ANGSD contamination estimation. | Methods / Human ancestry analyses |
| SAMtools | The study used SAMtools to filter ancient alignments by mapping quality. Its separate human ancestry analysis used pileup output for downstream genotype sampling. | Methods / Human ancestry analyses |
| SnpEff | Variant consequence annotation. | Methods / Virulence factor analysis |
| TreeAnnotator | Posterior tree summary and maximum clade credibility trees. | Methods / Molecular dating |

XML SHA-256: `7970057057eb527abb957f1fb9b21306dc3c3eeb89dcdc4aa3b874df7ee15965`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P003: An integrated view of the structure and function of the human 4D nucleome

Nature · 2025-12-17 · [DOI](https://doi.org/10.1038/s41586-025-09890-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12804090/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Avocado | Reused downloaded Avocado-imputed epigenomic P-value tracks from the 4D Nucleome portal for comparisons with SPIN states. | Methods / Processing other epigenomic data |
| BEDTools | BEDTools measured signal across genomic bins, intersected binding sites with cell-type-specific boundaries and shuffled initiation zones within replication-timing strata. Other comparisons summarized insulation, accessibility and expression signal at the zones. | Methods / GAM methods and data processing / GAM data window calling and sample quality control |
| Bowtie 2 | Mapped GAM libraries to hg38 with defaults and removed low-quality, nonunique and duplicate alignments. A separate ChIP/CUT&RUN analysis used 2.2.9 defaults. Two further CUT&RUN analyses used local alignment. | Methods / GAM methods and data processing / GAM data sequence alignment |
| cooltools | Chromosome conformation analysis. | Methods / Compartment analysis |
| CrossMap | Genome-assembly coordinate conversion with format-specific interval, alignment and variant handling. | Methods / Consensus chromatin-state annotations for H1 and HFFc6 cells |
| Cutadapt | Removed adapters from CUT&RUN reads before local Bowtie 2 alignment. The H1 cell CUT&RUN marks were processed this way for the replication initiation-zone analysis. | Methods / Chromatin dataset processing |
| deepTools | Computed CUT&Run coverage after Cutadapt, local Bowtie2 mapping and SAMtools quality/duplicate/ENCODE-blacklist filtering; HOMER supplied the later1Mb IZ-centered average profiles. | Methods / Chromatin dataset processing |
| FIMO | Scanned hg38 with FIMO for JASPAR POU2F1-SOX2 MA1962.1 and FOSL1-JUND MA1142.1 sites at P < 1e-5. Selected sites overlapping cell-type-specific Micro-C TAD boundaries with bedtools, then replaced motifs with random sequence for Akita in silico mutagenesis. | Methods / Methods for predicting Hi-C maps from sequence (Akita) |
| HISAT2 | Mapped H1-cell RNA-seq reads to hg38 with HISAT2 before SAMtools quality filtering and bedtools coverage/signal extraction at initiation zones and random regions. | Methods / IZ integration with chromatin and transcription |
| Integrative Genomics Viewer (IGV) | Plotted the CUT&Run chromatin profile with IGV and the WashU browser across the reported chromosome2 interval20404583–58108703. | Methods / Chromatin dataset processing |
| Leiden | Partitioned chromatin-loop neighbor graphs at resolution 0.5, varying k from 50 to 2,000 in steps of 50, then combined the partitions. | Methods / UMAP projection and clustering of chromatin loops |
| MACS | Generated CUT&RUN peaks and P-value tracks with MACS3 after hg38 Bowtie2 alignment. Compared SPIN-state signal with the genome-wide expectation using log2(mean state signal / mean genome signal). | Methods / Processing other epigenomic data |
| MAPS | PLAC-seq chromatin-interaction calling. | Methods / Identification of chromatin loops in different platforms |
| RSEM | Estimated gene-level expected counts from alignment BAM files using RSEM; NOIseq separately normalized them to RPKM. | Methods / Categorization of genes by expression levels |
| SAMtools | The authors used SAMtools for alignment quality filtering in both assays and for duplicate and blacklist filtering in CUT&Run. They attributed coverage calculations to other tools. | Methods / Chromatin dataset processing |
| t-SNE | Mapped six standardized chromatin-structure measurements into two dimensions with scikit-learn; perplexity 80, 300 iterations, seed 123. | Methods / Dimension reduction of structural features with t-SNE |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / UMAP projection and clustering of chromatin loops |

XML SHA-256: `ba8bdba91bac062550a30b47fa2f0dba8a5caef915fedf15ee341d4c5bda6370`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P004: Emergence of replication timing during early mammalian development

Nature · 2023-12-20 · [DOI](https://doi.org/10.1038/s41586-023-06872-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10781638/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | The authors used bamtobed to extract read coordinates and intersect to count reads in contiguous 50-kb windows in two procedures. | Methods / Single-cell Repli-seq read alignment and quality control filtering |
| Bowtie 2 | Mapped embryonic reads locally to mm10. A separate GRCm38 analysis used very-sensitive end-to-end paired alignment, retained mapped reads and required concordance with inserts of 10–500 bp. | Methods / Single-cell Repli-seq read alignment and quality control filtering |
| Cutadapt | Used Cutadapt 3.4 on both mates of public chromatin sequencing reads, supplying CTGTCTCTTATA and AGATCGGAAGAGC as alternate adapters on each mate and requiring a 20-base minimum length. Trimmed reads were aligned to GRCm38 with Bowtie 2. | Methods / Analysis of public chromatin datasets |
| DESeq2 | Used DESeq2 1.34.0 to compare ATAC-seq accessibility in 50-kb bins between alpha-amanitin-treated and untreated samples, retaining bins with adjusted P<0.05. The same analysis describes CPM/log-transformed profiles separately. | Methods / Analysis of public chromatin datasets |
| SAMtools | The first procedure marked duplicates with fixmate, sorting and markdup, then retained properly paired nonduplicate alignments with MAPQ at least 20. A separate procedure used a threshold of 12. | Methods / Single-cell Repli-seq read alignment and quality control filtering |

XML SHA-256: `4ecc5a42095be0ab3723128d5bf6bf892f2171c86abec4835ea0aa7bf64b6bfb`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P005: Lesion-remote astrocytes govern microglia-mediated white matter repair

Nature · 2025-12-17 · [DOI](https://doi.org/10.1038/s41586-025-09887-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823418/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Loupe Browser | Used Loupe to annotate spots lying on tissue before Space Ranger processing. | Methods / Spatial transcriptomics analysis |
| bcl2fastq | Used Bcl2fastq2 2.17 to demultiplex a NovaSeq S2 run. A separate NovaSeq X Plus workflow named Bcl2fastq2 without an edition. | Methods / Astrocyte ribosome-associated mRNA isolation, RNA-seq and analysis |
| cell2location | Spatial cell-type deconvolution. | Methods / Spatial transcriptomics analysis |
| Cell Ranger | Aligned sample snRNA-seq FASTQs with CellRanger against mm10-2020-A before independent cell/gene QC and analysis. | Methods / snRNA-seq data analysis |
| DIA-NN | Data-independent acquisition proteomic quantification. | Methods / CCN1 co-immunoprecipitation / Proteomic data analysis |
| edgeR | Count-based differential expression analysis. | Methods / Astrocyte ribosome-associated mRNA isolation, RNA-seq and analysis |
| Enrichr | Gene-set enrichment. | Methods / Astrocyte ribosome-associated mRNA isolation, RNA-seq and analysis |
| Harmony | Harmony corrected batches after library normalization and log transformation. The retained dataset contained 230,620 nuclei from 35 samples for cell-type analysis. | Methods / snRNA-seq data analysis |
| HTSeq | Used HT-seq 0.6.0 to determine RNA-seq read counts after STAR alignment to mouse mm10. Subsequent gene filtering and differential expression used separate expression criteria and edgeR. | Methods / Astrocyte ribosome-associated mRNA isolation, RNA-seq and analysis |
| MetaboAnalyst | Compared DIA-NN protein groups from CCN1 and control co-immunoprecipitates with unadjusted two-sided t-tests in MetaboAnalyst 6.0. The two reported significance thresholds select different proteins in Supplementary Data 5. | Methods / CCN1 co-immunoprecipitation / Proteomic data analysis |
| NicheNet | The authors ranked candidate ligands in mouse spinal-cord single-nucleus RNA data. They restricted ligands to enriched astrocyte subclusters, selected microglial receiver subtypes using NMF and compared receiver-enriched targets with all expressed receiver genes. | Methods / snRNA-seq data analysis |
| Scrublet | Removed predicted doublets independently per sample, after mitochondrial/count and gene-prevalence QC; concatenation, normalization to 10000, logarithm and Harmony followed. | Methods / snRNA-seq data analysis |
| Space Ranger | Processed manually annotated tissue spots and aligned mouse spinal-cord reads against mm10-2020-A. Loupe supplied the initial spot annotation. | Methods / Spatial transcriptomics analysis |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Astrocyte ribosome-associated mRNA isolation, RNA-seq and analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Spatial transcriptomics analysis |

XML SHA-256: `e77488573a78e002932ba5dd67336204b01eed1e60235a00b4e57c442179e74e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P006: Lithocholic acid binds TULP3 to activate sirtuins and AMPK to slow down ageing

Nature · 2024-12-18 · [DOI](https://doi.org/10.1038/s41586-024-08348-2) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12222023/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | The authors linked five AlphaFold Protein Structure Database entries. The human TULP3 model supplied a structure for AutoDock Vina, and the linked models also supported structural alignments. | Methods / Determination of the binding sites of TULP3 for LCA |
| AutoDock Vina | Molecular docking. | Methods / Determination of the binding sites of TULP3 for LCA |
| PyMOL | Illustrated AutoDock Vina docking results for LCA and AlphaFold-predicted TULP3 using PyMOL v2.5. | Methods / Determination of the binding sites of TULP3 for LCA |

XML SHA-256: `745aee7367f340c234f320ce930e9b9e3b7d53db9cb48086cf5efdc9e45850d1`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P007: The gene-regulatory evolution of the human skeleton

Nature · 2026-09-23 · [DOI](https://doi.org/10.1038/s41586-026-11053-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668659/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Listed BCFtools alongside BEDTools and VCFtools in largely GRCh37 analyses of skeletal regulatory variation. The paper assigns coordinate conversion to liftOver. | Methods / MPRA design / Library design |
| BEDTools | BEDTools, VCFtools and BCFtools were named together for analyses conducted primarily on GRCh37. UCSC liftOver handled changes of assembly. | Methods / MPRA design / Library design |
| Bowtie 2 | Used very-sensitive alignment in two reporter-library analyses. The first required proper pairs on the same test sequence and MAPQ ≥6 for either mate. The second required proper pairs, MAPQ ≥20 for both mates and a perfect 15M CIGAR and MD 15. Separately mapped chromatin reads to GRCh38 with dovetailing and inserts up to 700 bp. | Methods / Chondrocyte ATAC-seq and CUT&Tag |
| DESeq2 | Tested expression differences using a DESeq2 likelihood-ratio model including cell condition and species. Repeated analysis after aligning to human and ape references, adjusted P values by BH and described fold-change shrinkage. Cross-reference agreement and direction filters selected final genes. | Methods / Identification of gene expression differences |
| fastp | Removed adapters and described quality trimming of 80-bp paired-end ATAC-seq/CUT&Tag reads with fastp 1.0.1 defaults before Bowtie2 mapping. | Methods / Chondrocyte ATAC-seq and CUT&Tag |
| FastQC | Checked the quality of paired-end chondrocyte ATAC-seq and CUT&Tag reads before fastp trimming. | Methods / Chondrocyte ATAC-seq and CUT&Tag |
| FIMO | Generated reference and alternative allele FASTA sequences centred on each variant, with length set by the longest supplied motif, and ran fimo --text --thresh 1e-4 for TFs expressed in chondrocytes. To compare both alleles when one lacked a reported match, separately recomputed PWM scores for all sequences and calibrated P values empirically against background scores; differential binding was human minus ancestral log score. A separate coding-TF analysis reported FDR > 0.05 for ZFAT/ZFHX4. | Methods / TF-binding sites / Predicted-motif-based approach (FIMO) |
| Hornet | Ran the Hornet modified-WASP workflow linked by the paper to filter allele-swapped reads for stable remapping positions in hybrid human/chimpanzee or human/gorilla expression analysis. | Methods / Identification of gene expression differences |
| MACS | Called ATAC-seq and CUT&Tag peaks using MACS3 3.0.1 on GRCh38 paired-end alignments after fastp, Bowtie2 and Picard duplicate removal; reported BAMPE, human genome shortcut, nomodel and q-value 0.05. | Methods / Chondrocyte ATAC-seq and CUT&Tag |
| MEME | Downloaded JASPAR 2024 CORE vertebrate nonredundant frequency matrices in MEME format. Chose one representative per TF by assay provenance, then original nsites and motif length. | Methods / TF-binding sites / Predicted-motif-based approach (FIMO) |
| Picard | Removed duplicate ATAC-seq and CUT&Tag reads with MarkDuplicates 3.0.0. The allele-specific expression analysis used Picard 2.18.27 with RANDOM duplicate scoring. | Methods / Chondrocyte ATAC-seq and CUT&Tag |
| RepeatMasker | Excluded candidate human substitutions overlapping low-complexity, simple and satellite RepeatMasker regions downloaded from UCSC, alongside separate TRF and ENCODE region filters. | Methods / MPRA design / Library design |
| STAR | Aligned hybrid-cell reads independently against the human/chimpanzee or human/gorilla references using STAR 2.7.11b, MD/NH tags, unique mapping, GTF junctions and sjdbOverhang 149. Repeated mapping with first-round splice junctions before separate duplicate removal and allele-swap mapping-bias controls. | Methods / Identification of gene expression differences |
| UCSC liftOver | Converted coordinates between genome assemblies during MPRA library design; GRCh37 was otherwise the stated reference. | Methods / MPRA design / Library design |
| WASP | Used a modified WASP pipeline to retain reads mapping to the same position after in silico allele swapping in cross-species hybrid-cell allele-specific expression analysis; indel-overlapping reads were discarded separately. | Methods / Identification of gene expression differences |

XML SHA-256: `43d758034dbfdfb6c544ff9c48b4fea6d41503aac53586732200e568af88c25c`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P008: Spatiotemporal cellular map of the developing human reproductive tract

Nature · 2025-12-17 · [DOI](https://doi.org/10.1038/s41586-025-09875-2) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893920/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ArchR | The authors built tile and gene-score matrices, scored doublets and used ArchR for per-library QC, iterative LSI, clustering and embedding before annotation. The paper specifies at least 3,500 fragments and TSS enrichment 10. The notebook applies log10(nFrags) >= 3.25 and TSS enrichment >= 8 followed by the default doublet filter. | Methods / Analysis of scATAC–seq data / Per-library analyses |
| cell2location | Spatial cell-type deconvolution. | Methods / Analysis of 10x Visium data / Estimation of cell-type abundances per Visium spot using matched scRNA-seq data |
| CellBender | Inferred and subtracted ambient RNA contamination from each scRNA-seq expression matrix using CellBender after STARsolo alignment and quantification. | Methods / Analysis of scRNA-seq data / Per-library analyses |
| CellPhoneDB | Used reported CellphoneDB5.1 method3 with Seurat positive cell-type/sex markers and an at-least10% expression criterion, restricting mesenchymal corpus-spongiosum–urethral-epithelium pairs to same-sex microenvironments at8–14PCW. Also used method3 for four Wolffian/Müllerian cell types at6–8PCW in one microenvironment. | Methods / Analysis of scRNA-seq data / Cell–cell interaction analysis from scRNA-seq data |
| Cell Ranger | Processed scATAC-seq libraries with Cell Ranger ATAC v2 for read filtering, alignment, barcode counting and cell calling against the 10x GRCh38 reference v3.1.0. | Methods / Analysis of scATAC–seq data / Per-library analyses |
| CellTypist | Reference-based cell-type classification. | Methods / Analysis of scRNA-seq data / In vivo–in vitro comparison |
| Enrichr | Gene-set enrichment. | Methods / Analysis of scRNA-seq data / In vivo–in vitro comparison |
| Harmony | Harmony integrated individual organs with theta zero, corrected donor or mouse effects separately by species, provided organoid embeddings for neighbourhood comparisons, and corrected donor effects in chromatin topic models. | Methods / Analysis of scRNA-seq data / Per-organ analyses |
| Leiden | Clustered genes to identify cycling signatures and cells for per-library analysis. Also clustered ATAC neighborhoods and a donor-corrected topic manifold for accessibility comparisons. | Methods / Analysis of scRNA-seq data / Per-library analyses |
| MACS | Called cell-type pseudobulk ATAC peaks with MACS2 through pycisTopic, then constructed consensus regions for topic modelling, donor correction and motif analyses. | Methods / Analysis of scATAC–seq data / Integrative analysis of scRNA-seq and scATAC–seq data |
| Milo | Single-cell neighborhood differential abundance. | Methods / Analysis of scRNA-seq data / Human–mouse comparison of external genitalia |
| Nextflow | Wrapped per-library scRNA-seq preprocessing in a two-process Nextflow pipeline and per-sample scATAC-seq analyses in another Nextflow script for parallelization and reproducibility. A separate ISS pipeline performs projection/stitching, optical-flow registration, CellPose segmentation and PoSTcode decoding into expression matrices. | Methods / Analysis of ISS data / Preprocessing |
| pycisTarget | Searched transcription-factor motifs in the union of differential-accessibility regions and binarized topic regions. | Methods / Analysis of scATAC–seq data / Integrative analysis of scRNA-seq and scATAC–seq data |
| pycisTopic | Generated cell-type pseudobulk MACS2/consensus ATAC peaks, fit LDA topic models, selected models by pycisTopic metrics and obtained regions for motif analysis. | Methods / Analysis of scATAC–seq data / Integrative analysis of scRNA-seq and scATAC–seq data |
| Scanpy | Single-cell expression processing and analysis. | Methods / Analysis of 10x Visium data / Scoring of the fetal fallopian tube decreasing signature in adult data |
| SCENIC+ | Multiomic regulatory-network tools and motif reference resources. | Methods / Analysis of scATAC–seq data / Integrative analysis of scRNA-seq and scATAC–seq data |
| Scrublet | Called doublets per library using Scrublet with a cited two-step diffusion procedure; the source reports a greater-than-40-percent Scrublet-score filter alongside gene and mitochondrial QC. | Methods / Analysis of scRNA-seq data / Per-library analyses |
| scVI | Applied scVI to three integrated developmental views using 7,500 highly variable genes, 30 latent variables and two hidden layers to mitigate donor batch effects. | Methods / Analysis of scRNA-seq data / Integration of scRNA-seq libraries |
| Seurat | Used for cell clustering; marker or differential-expression analysis; cell annotation. | Methods / Analysis of scRNA-seq data / Cell–cell interaction analysis from scRNA-seq data |
| Slingshot | Lineage and pseudotime inference. | Methods / Analysis of scRNA-seq data / Trajectory inference and differential expression along trajectories |
| souporcell | Deconvolved genotypes in multiplexed developmental libraries and assigned cells to donors after ambient RNA correction. Scrublet handled a separate doublet screen. | Methods / Analysis of scRNA-seq data / Per-library analyses |
| SoupX | TF-IDF marker ranking identified genes characteristic of each cluster. | Methods / Analysis of scRNA-seq data / Per-library analyses |
| Space Ranger | Aligned the Visium barcode grid to each human H&E capture image and classified spots as tissue or background. The resulting abundance matrix went to Squidpy. | Methods / Analysis of 10x Visium data / Per-library analyses |
| Squidpy | Spatial neighborhood and expression analysis. | Methods / Analysis of 10x Visium data / Per-library analyses |
| STARsolo | Aligned each single-cell RNA-seq library to human GRCh38 2020-A and generated initial mRNA quantification/QC with default STARsolo, before CellBender ambient-RNA subtraction, Souporcell donor assignment and Scrublet doublet calling. | Methods / Analysis of scRNA-seq data / Per-library analyses |
| tradeSeq | Fit gene-expression GAMs to Slingshot pseudotimes and lineage weights during duct emergence and to measured or imputed anatomical axes. Tested association within lineages and selected tissue-specific spatial genes. | Methods / Analysis of scRNA-seq data / Trajectory inference and differential expression along trajectories |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Analysis of scRNA-seq data / Per-library analyses |

XML SHA-256: `792ff0b362991b7300468688b3d8e83c611b8c0848de179549300764e829fd0a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P009: Spatial transcriptomic clocks reveal cell proximity effects in brain ageing

Nature · 2024-12-18 · [DOI](https://doi.org/10.1038/s41586-024-08334-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798877/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| SpaGE | SpaGE supplied missing clock genes using the training expression reference and 15 principal vectors. Negative predictions were clipped for that clock-transfer step. SpaGE also served as a separate predictor alongside Tangram in TISSUE. | Methods / TISSUE imputation |
| TISSUE | TISSUE wrapped SpaGE and Tangram, used 10-fold cross-validation and four gene groups, and used 100 multiple imputations for tests. Targeted signature comparisons report the SpaGE-based P values. | Methods / TISSUE imputation |
| Enrichr | Gene-set enrichment. | Methods / TISSUE differential gene expression analysis and pathway enrichment |
| gseapy | Used GSEApy1.0.4 Enrichr with GO_Biological_Process_2023 on separately upregulated/downregulated TISSUE differential-expression lists; the later Methods passage specifies mouse organism and all imputed genes as background. | Methods / TISSUE differential gene expression analysis and pathway enrichment |
| Leiden | Used Scanpy Leiden at 0.5 for initial cell clusters and recursively subdivided clusters with mixed cell-type markers, using batch-balanced neighborhoods. | Methods / Cell-type clustering and identification |
| Scanpy | Used for expression normalization; cell clustering. | Methods / Cell-type clustering and identification |
| Scrublet | Applied Scrublet separately per MERFISH experiment with a score cutoff of 0.18, before segmentation-volume and expression filters and volume/total-count normalization. | Methods / Cell segmentation and MERFISH data preprocessing |
| Squidpy | Spatial neighborhood and expression analysis. | Methods / Cell proximity effects of ageing and rejuvenation |
| Tangram | TISSUE ran Tangram and SpaGE as separate expression predictors with single-cell RNA references. For differential genes the authors required P < 0.05 and the same effect direction with both imputations. | Methods / TISSUE imputation |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Cell-type clustering and identification |

XML SHA-256: `2941b45e600f691aa74a50fd21aab7fdaedc8334713e21b88e5762361df94686`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P010: Transient hepatic reconstitution of trophic factors enhances aged immunity

Nature · 2025-12-17 · [DOI](https://doi.org/10.1038/s41586-025-09873-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893904/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| StarDist | Trained a StarDist 3D model on manually labelled composite images, then predicted segmentations for each field of view. | Methods / STARmap data analysis |
| CellPhoneDB | Used the Squidpy integration of CellPhoneDB and OmniPath to evaluate time-dependent receptor–ligand shifts; related mean pair values to time with Spearman correlation and Bonferroni correction, then visualized increasing/decreasing interactions. | Methods / Receptor–ligand analysis |
| Cell Ranger | Processed and aligned 5-prime single-cell sequencing reads to mouse GRCm39/mm39 using CellRanger v7.1.0 in the dissociated-cell and B16-OVA TIL experiments. | Methods / Dissociated scRNA-seq and data preprocessing |
| Harmony | The authors integrated blood T-cell samples within each age group using RunHarmony on PCs 1–20 with orig.ident. They used the resulting reduction for neighbours and UMAP and recalculated a T-cell subset embedding. | Methods / scRNA-seq analysis of circulating T cells |
| Scanpy | Used for expression normalization. | Methods / STARmap data analysis |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / scRNA-seq analysis of circulating T cells |
| Squidpy | Spatial neighborhood and expression analysis. | Methods / Receptor–ligand analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / scRNA-seq analysis of circulating T cells |
| OmniPath | Used OmniPath through Squidpy together with its CellPhoneDB integration to identify time-dependent receptor–ligand interactions, followed by temporal Spearman correlations, Bonferroni correction and visualization. | Methods / Receptor–ligand analysis |

XML SHA-256: `0a03a6d37c2754eeac3b5b2b5f04972b65fff7a274e54f3648db9ea255942a5e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P011: MMEJ repair of breaks at TA repeats maintains ecDNA and cancer fitness

Nature · 2026-09-23 · [DOI](https://doi.org/10.1038/s41586-026-11048-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645644/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BAMscale | Generated reads-per-million-normalized coverage tracks for END-seq visualization/downstream analysis using BAMscale. | Methods / END-seq analysis |
| BEDTools | The authors converted BAM files to BED, intersected END-seq peaks with simple repeats and intersected tumor junctions with TA-rich repeats. | Methods / END-seq analysis |
| Bowtie 2 | Aligned trimmed reads to hg19. Subsequent processing excluded mitochondrial and ENCODE blacklist alignments. | Methods / END-seq analysis |
| BWA | Mondrian aligned DLP+ single-cell whole-genome reads with BWA-MEM in Isabl before DeStruct called structural variants jointly across samples. | Methods / Direct library preparation |
| DeStruct | Called structural variants jointly across four DLP+ populations with DeStruct, then retained sample-specific events and required at least three supporting reads outside specified amplicon chromosomes. | Methods / Direct library preparation |
| ICE Analysis | Estimated CRISPR-Cas9 FANCM knockout efficiency using ICE Analysis version 3 on Sanger sequencing of the targeted cut site, with weekly monitoring. | Methods / Direct library preparation |
| Isabl | Used the Isabl platform to host/orchestrate the Mondrian single-cell DNA analysis workflow. | Methods / Direct library preparation |
| MACS | Called END-seq peaks with MACS2 2.2.7.1 after hg19 alignment and BAM-to-BED conversion: keep all duplicates, no model, shift -50, extension 100, q-value 0.001 and fold-enrichment cutoff 5. | Methods / END-seq analysis |
| Mondrian | Processed DLP+ single-cell whole-genome sequencing with the publicly available Mondrian pipeline, including BWA-MEM alignment and joint DeStruct calling within Isabl. | Methods / Direct library preparation |
| RepeatMasker | Intersected amplicon junction coordinates with TA/AT-rich repeats from the UCSC RepeatMasker track using BEDTools 2.31.1 and each dataset's hg19 or hg38 reference. | Methods / Sequence analysis of the breakpoint of rearrangement junctions in human tumours |
| Trimmomatic | Trimmed END-seq reads with Trimmomatic0.39 before Bowtie2 alignment to hg19. The paragraph does not specify trimming steps or thresholds. | Methods / END-seq analysis |

XML SHA-256: `d726c83286905d60fbca3f0c218db7c67a575dc6b8922a05c04ff2fda2b3886e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P012: The PfRCR complex bridges malaria parasite and erythrocyte during invasion

Nature · 2023-12-20 · [DOI](https://doi.org/10.1038/s41586-023-06856-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10794152/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | LSRFortessa acquisition associated with erythrocyte/singlet/infection gates for parasite-growth assays. | Methods / Parasite growth assay |
| AlphaFold | The malaria study reports a local AlphaFold2 installation. A methods passage specifies version 2.1.1 and describes the predictions' contribution to interpretation of cryo-EM data. | Article body |
| ChimeraX | Used ChimeraX for structural visualization, inspection and model comparisons. | Methods / Model building and refinement |

XML SHA-256: `b9d8f60a2730819b0468fc9db5395368cd55566e731b211338ab87120ccff876`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P013: Nucleosome fibre topology guides transcription factor binding to enhancers

Nature · 2024-12-18 · [DOI](https://doi.org/10.1038/s41586-024-08333-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BSgenome | The authors used getSeq on the positive strand of the extended nucleosome ranges to supply sequences for strand-specific motif analysis. | Methods / Bioinformatics / Motif position analysis on TF-bound nucleosomes |
| seqPattern | seqPattern motifScanHits counted strand-specific motif hits; plotMotifOccurrenceAverage summarized their positions for both single nucleosomes and nucleosome arrays. | Methods / Bioinformatics / Motif position analysis on TF-bound nucleosomes |
| Biostrings | Biostrings reverseComplement supplied reverse-orientation position-weight matrices for motif counting and the strand-resolved heat maps around nucleosome dyads. | Methods / Bioinformatics / Motif position analysis on TF-bound nucleosomes |
| seqMINER | Joined differential gene IDs to the UCSC refGene mm9 TSS list distributed by seqMINER and exported BED coordinates for TF enrichment profiles. The authors reported that 4–5% of each gene set had no match. | Methods / Bioinformatics / Gene expression analysis |
| AlphaFold | The authors used the COSMIC2 portal and AlphaFold-Multimer to predict a complex from the DNA-binding domains of MYC, MAX and TFAP2C. PyMOL aligned the model to an experimental structure. | Methods / Bioinformatics / Protein structure visualization |
| APBS | Calculated protein electrostatic surface charge with the APBS plugin in PyMOL after separate structure prediction and alignment steps. | Methods / Bioinformatics / Protein structure visualization |
| BEDOPS | Converted signal from WIG to BED with wig2bed and used bedmap to quantify RPGC-normalized tag density in 301-base windows around MACS2 summits. | Methods / Bioinformatics / Read density analysis |
| BEDTools | One-base Micro-C junctions became a genomecov bedGraph. Other analyses excluded blacklist overlaps, extended summits, measured Jaccard similarity, merged labeled peaks, found nearby peaks and extracted foreground and background sequences. | Methods / Bioinformatics / ChIP–seq peak calling |
| Bowtie 2 | Mapped ChIP-seq, ATAC-seq and MNase-seq to mm9 using the very-sensitive preset and single- or paired-end input appropriate to each library. | Methods / Bioinformatics / Sequencing data processing and alignment |
| CentriMo | Used CentriMo after MEME/DREME discovery to check whether the enriched motifs were centrally enriched relative to the described background sequences. | Methods / Bioinformatics / Motif discovery |
| Cutadapt | Trimmed embryonic stem-cell H1 ChIP–seq reads and their matched inputs using a specified 3′ adapter and Phred cutoff 30 before mouse-genome alignment. | Methods / Bioinformatics / Sequencing data processing and alignment |
| deepTools | Generated RPGC1x tracks with bamCoverage,10bp bins and extendReads, excluding chromosomeX from normalization. Used center-referenced10bp matrix bins over±1kb, original region order, missing-as-zero and per-bin sums; plotHeatmap/plotProfile rendered matrices. bigwigCompare subtracted RPGC input from H1 signal. | Methods / Bioinformatics / Gene expression analysis |
| DESeq2 | Used DESeq2 1.22.2 after excluding genes with zero counts in all samples, estimated size factors and produced regularized-log values. Compared samples with MEFs at 72 h using results with lfcThreshold=1, altHypothesis=greaterAbs and alpha=0.05; transformed values supported exploratory comparisons. | Methods / Bioinformatics / Gene expression analysis |
| DREME | Discovered short motifs with DREME inside the reported MEME-ChIP workflow, using pipeline options -dreme-e 0.00001 and -dreme-m 20, before positional enrichment and motif comparison. | Methods / Bioinformatics / Motif discovery |
| FastQC | Inspected sequencing quality before adapter and low-quality-base trimming in the chromatin sequencing workflow. | Methods / Bioinformatics / Sequencing data processing and alignment |
| featureCounts | Used the R featureCounts interface in RsubRead to quantify mouse RNA-seq against UCSC mm9 GTF, combining single- and paired-end count tables. | Methods / Bioinformatics / Gene expression analysis |
| FitHiChIP | FitHiChIP used Micro-C contact matrices and MACS2 broad peaks to call significant loops. The authors specified 1-kb bins, a 1-kb to 2-Mb distance range, coverage-bias regression, merged interactions and a 0.01 q-value. | Methods / Bioinformatics / Micro-C loop calling and cis-interactions between ChIP–seq peaks |
| GenomicRanges | Genomic-range containers and overlap operations in R. | Methods / Bioinformatics / Motif analysis on TF-bound nucleosome arrays |
| GREAT | The study assigned mouse ChIP peaks to genes with GREAT's mm9 single-nearest-gene rule and a 1,000-kb cap. The authors intersected the resulting target gene identifiers with differential expression lists. | Methods / Bioinformatics / Genomic intervals |
| Integrative Genomics Viewer (IGV) | Generated genome-track screenshots in Integrative Genomics Viewer from genome-coverage-normalized(RPGC) data. | Methods / Bioinformatics / Genome tracks visualizations |
| IRanges | IRanges extended one-base dyads to 160-base fragments and supplied the symmetric windows used for heat maps and motif-position density plots. | Methods / Bioinformatics / Motif position analysis on TF-bound nucleosomes |
| MACS | Called ChIP-seq narrow peaks/summits against input DNA at q-value 0.01 and broad TF peaks with bedGraph output, broad cutoff 0.1, no model and extension 200. Used MACS2 summits for subsequent fixed-width signal aggregation. | Methods / Bioinformatics / ChIP–seq peak calling |
| MEME | Used a local Linux MEME-ChIP workflow on central 200-bp ChIP-seq peak sequences, with 200-bp background regions 1 kb upstream, blacklist filtering, a Markov model and JASPAR motifs. MEME and DREME discovered motifs, CentriMo checked central enrichment, and Tomtom compared known motifs. Reused discovered PWMs in separate nucleosome scans and positional summaries. | Methods / Bioinformatics / Motif discovery |
| MEME-ChIP | Ran meme-chip on central 200-bp ChIP-seq sequences with upstream background regions, a Markov model and JASPAR. Reported -nmeme 600, -meme-mod zoops, -meme-minw 6, -meme-maxw 18, -meme-maxsize 50000000, -dreme-e 0.00001 and -dreme-m 20. Reused the discovered PWM for nucleosome motif scans. | Methods / Bioinformatics / Motif discovery |
| Nextflow | Used the Nextflow distiller-nf pipeline for mm9 Micro-C alignment and processing, with make_pairsam=False, drop_readid=False, --add-columns mapq --walks-policy mask and max_mismatch_bp=1. Produced balanced multi-resolution cooler files at the listed100bp–10Mb resolutions; merged15U/20U libraries with pairtools. | Methods / Bioinformatics / Sequencing data processing and alignment |
| Picard | Applied MarkDuplicates to remove duplicate reads, retaining duplicates for the MNase-seq and RNA-seq assays. SAMtools merged replicates. | Methods / Bioinformatics / Sequencing data processing and alignment |
| PyMOL | Visualized a mononucleosome based on PDB5NL0 with PyMOL v3.0; separately aligned the predicted MYC/MAX-TFAP2C complex to PDB8J0K with align and calculated electrostatic surface charge using the APBS plugin. | Methods / Bioinformatics / Protein structure visualization |
| Rsubread | Used the Rsubread featureCounts function with an mm9 UCSC-gene GTF, choosing paired- or single-end settings for each sample, before combining the count tables with cbind and performing separate DESeq2 analysis. | Methods / Bioinformatics / Gene expression analysis |
| SAMtools | The authors sorted and converted alignments to BAM, merged sequencing replicates and separately combined alignments within each MNase concentration before nucleosome calling. | Methods / Bioinformatics / Sequencing data processing and alignment |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Bioinformatics / Sequencing data processing and alignment |
| Tomtom | Compared motifs discovered by MEME/DREME to canonical JASPAR motifs with Tomtom in a MEME-ChIP analysis. | Methods / Bioinformatics / Motif discovery |
| UCSC bedGraphToBigWig | Converted bedtools genomecov bedGraph of one-base Micro-C contact junctions to bigWig, then used that track as a deepTools sample input. | Methods / Bioinformatics / Read density analysis |
| UCSC bigWigToWig | The study converted RPGC-normalized ChIP-seq and ATAC-seq bigWigs to WIG before wig2bed and BEDOPS quantified signal under peak summits. | Methods / Bioinformatics / Read density analysis |

XML SHA-256: `4787955e5434581fd5843e30b9ebacc89fb4cac5b4021de23d36ddfdd0d91eda`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P014: Palaeometabolomes yield biological and ecological profiles at early human sites

Nature · 2025-12-17 · [DOI](https://doi.org/10.1038/s41586-025-09843-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851940/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| MaxQuant | Mass-spectrometry proteomic identification and quantification. | Methods / Proteomics analysis |

XML SHA-256: `3113c865c0d28488d22c790f0a412262f0f14d1492d46e5c9a5bbf898eb64b76`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P015: Timely TGFβ signalling inhibition induces notochord

Nature · 2024-12-18 · [DOI](https://doi.org/10.1038/s41586-024-08332-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11735409/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Cell Ranger | Aligned chick reads to a custom GRCg6a.101 10x reference and posterior-neuruloid reads to human GRCh38-3.0.0 using CellRanger v4.0.0. | Methods / Chick scRNA-seq analysis |
| DropEst | Generated chick droplet RNA counts using DropEst 0.8.6 in the preprocessing workflow. | Methods / Chick scRNA-seq analysis |
| Harmony | The authors explicitly used harmonypy to integrate chick scRNA-seq across developmental stages and posterior neuruloid datasets across conditions before clustering. | Methods / Chick scRNA-seq analysis |
| Leiden | Methods report Leiden at 3.5 after chick stage integration and merging of marker-similar groups. The Results describe Louvain for cell types. | Methods / Chick scRNA-seq analysis |
| Louvain | The Results attribute embryonic chick cell types to Louvain and marker expression. The corresponding Methods describe Leiden at 3.5. | Single-cell analysis of developing trunk |
| Scanpy | Single-cell expression processing and analysis. | Methods / Chick scRNA-seq analysis |
| Scrublet | Removed predicted chick-cell doublets by developmental stage with Scrublet thresholds between 0.2 and 0.3 after CellRanger or DropEst count generation. | Methods / Chick scRNA-seq analysis |
| Slingshot | Lineage and pseudotime inference. | Methods / Chick scRNA-seq analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Chick scRNA-seq analysis |

XML SHA-256: `a7b157b15a421557819879f6e5b98d8157313bf114b4ce05a7674c83b812ba30`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P016: RNA-mediated symmetry breaking enables singular olfactory receptor choice

Nature · 2023-12-20 · [DOI](https://doi.org/10.1038/s41586-023-06845-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10765522/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Bowtie 2 | Mapped adapter-trimmed reads to mm10 with defaults, extending the maximum fragment size to 1,000 bp for ATAC-seq. | Methods / ATAC-seq / ATAC-seq data processing |
| BWA | BWA aligned trimmed Dip-C libraries before the dip-c package generated haplotype-imputed single-cell contacts. | Methods / Dip-C generation / Dip-C and data preprocessing |
| Cell Ranger | Demultiplexed multiome data with cellranger-arc mkfastq, built an mm10 reference with extended olfactory-receptor GTF annotations using mkref, and aligned with count. | Methods / Multiome generation / Generation of aligned multiome data |
| Cutadapt | Removed adapters before STAR alignment of mouse RNA-seq and before Bowtie 2 alignment of ATAC-seq. Cutadapt 1.17 separately trimmed Dip-C reads before BWA alignment and single-cell contact processing. | Methods / ATAC-seq / ATAC-seq data processing |
| DESeq2 | Used DESeq2-normalized RNA-seq gene counts for expression comparisons and MA plots between control and knockout mice, identifying changes at adjusted P<0.05. Normalized counts also supported gene-expression displays; PCA excluded Olfr genes. | Methods / RNA-seq / RNA-seq data processing and analysis |
| HOMER | Called mm10 ATAC open-chromatin regions with HOMER region mode, a 150-bp fragment size and 300-bp peak size; generated replicate-merged 1-bp signal tracks normalized to ten million reads, with the reported 4-bp upstream Tn5 shift and paired-end fragment extension. | Methods / ATAC-seq / ATAC-seq data processing |
| Nextflow | Used the distiller Nextflow pipeline to align Hi-C/HiChIP reads to mm10, retain uniquely mapped reads with MAPQ>30 and remove duplicates, then bin contacts with cooler. The source lists Java8, Nextflow and Docker requirements and pools two to three replicates after individual-replicate comparison. | Methods / In situ Hi-C, liquid Hi-C and H3K27ac HiChIP / In situ Hi-C, liquid Hi-C and HiChIP alignment and data preprocessing |
| Picard | Identified PCR duplicates with Picard. SAMtools removed the marked reads and applied the mapping-quality filter. | Methods / ATAC-seq / ATAC-seq data processing |
| PyMOL | Reported three-dimensional reconstruction of Dip-C models in PyMOL v2.5.3, following a cited prior procedure. | Methods / Dip-C generation / Dip-C and data preprocessing |
| SAMtools | RNA-seq and ATAC-seq used a MAPQ threshold of 30. Picard identified PCR duplicates and SAMtools removed them in the latter workflow. | Methods / RNA-seq / RNA-seq data processing and analysis |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Multiome generation / Generation of aligned multiome data |
| Signac | Used Signac 1.6.0 with Seurat 4.1.0 for downstream analysis of joint single-nucleus accessibility and expression data after Cell Ranger ARC processing. | Methods / Multiome generation / Generation of aligned multiome data |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / RNA-seq / RNA-seq data processing and analysis |

XML SHA-256: `1d7aea455ed0d0bc55bf1eae2a7f006b8f0d1f980be46c5673479114bff121ee`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P017: Functional and evolutionary significance of unknown genes from uncultivated taxa

Nature · 2023-12-18 · [DOI](https://doi.org/10.1038/s41586-023-06955-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10849945/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ColabFold | The authors used ColabFold to predict structures for representative proteins from their FESNov families. | Methods / Structural predictions |
| DIAMOND | Used sensitive DIAMOND protein and translated-nucleotide searches to assess gene-family novelty, expression evidence, ecological distribution, functional matches and representative family abundance. Reported E-value thresholds were generally below0.001; different steps specify query coverage above50%, target coverage at least50%, or coverage without an explicit denominator. | Methods / Detection of protein clusters specifically from uncultivated taxa |
| HyPhy | Ran HyPhy BUSTED with the paper’s stated default settings on back-translated codon alignments and previously reconstructed FastTree2 trees. Retrieved the reported full-codon-model dN/dS summary and discarded gene families with values above 0.5. | Methods / Calculation of dN/dS |
| t-SNE | Visualized log-transformed gene-family abundances with scikit-learn after DIAMOND-based homologue mapping and prevalence-based family/sample selection. | Methods / Ecological distribution of gene families |

XML SHA-256: `30ec0e5d53a74c8542bbad741265fdc9b5cce616a96020c80a8c67d81b29bf1c`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P018: Astrocyte CCN1 stabilizes neural circuits in the adult brain

Nature · 2025-12-17 · [DOI](https://doi.org/10.1038/s41586-025-09770-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823447/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Azimuth | Reference mapping and cell annotation. | Methods / In vivo two-photon imaging / Binocular zone confirmation |
| Cell Ranger | Mapped snRNA-seq reads to mm10 with CellRanger count v8.0.1 and separately aggregated biological replicates with CellRanger aggr v8.0.1 using reported default normalization. | Methods / Single-nucleus RNA sequencing / Data preprocessing |
| clusterProfiler | Performed bulk GSEA on genes ranked by descending log2 fold change against GO, Reactome and KEGG; bulk ORA used up/down DEG lists and genes with mean FPKM above one in at least one group. Applied BH-adjusted P below 0.05 and q below 0.01 for bulk ORA; separate nuclear enrichGO used 4.12.6. | Methods / Bulk RNA sequencing / Processing and analysis / Pathway analysis |
| DESeq2 | Called DESeq2 1.14.1 through HOMER 4.10 getDiffExpression.pl, using the described default normalization and replicate-based dispersion handling. Selected differentially expressed genes at BH-adjusted P<0.05. | Methods / Bulk RNA sequencing / Processing and analysis / RNA-sequencing mapping, analysis and statistics |
| GSEA | Ranked gene-set enrichment. | Methods / Bulk RNA sequencing / Processing and analysis / Pathway analysis |
| Harmony | Seurat IntegrateLayers used Harmony with the SCT assay to integrate runs before dimensional reduction and clustering. | Methods / Single-nucleus RNA sequencing / Data preprocessing |
| MapMyCells | The authors submitted their count AnnData to Allen MapMyCells for hierarchical mapping to the 10x Whole Mouse Brain taxonomy CCN20230722. They imported class, subclass and supertype labels into Seurat and excluded neuronal types outside visual cortex. | Methods / Single-nucleus RNA sequencing / Clustering using MapMyCells |
| sctransform | Used Seurat 5.1 SCTransform defaults for clustering and visualization after CellRanger 8.0.1 aggregation; differential expression and other analyses used a separately NormalizeData-processed RNA layer. | Methods / Single-nucleus RNA sequencing / Data preprocessing |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Single-nucleus RNA sequencing / Data preprocessing |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Bulk RNA sequencing / Processing and analysis / RNA-sequencing mapping, analysis and statistics |
| UCell | Used UCell 2.8.0 to score myelin and lipid-metabolism gene sets in mouse single-nucleus data, followed by Wilcoxon tests and Holm correction for the signature comparisons. | Methods / Single-nucleus RNA sequencing / Gene signatures |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Single-nucleus RNA sequencing / Data preprocessing |

XML SHA-256: `481dd1887424526f042a1651da067eb836e52d1a90ac370277b468a13acc6e9b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P019: Single-nucleus transcriptome-wide association study of human brain disorders

Nature · 2026-09-23 · [DOI](https://doi.org/10.1038/s41586-026-10836-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600940/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PredictDB | Used PredictDB cross-validation metrics to select genetically imputable genes by ancestry, pooling cell types for FDR adjustment. | Methods / Training of snTIMs / Genotype and gene expression quality control for TIM training / Training of cell-type-specific PrediXcan models |
| dreamlet | Aggregated nuclei by individual and cell type and fitted precision-weighted expression models to obtain Pearson residuals for transcriptome-wide association analyses. | Methods / Training of snTIMs / Genotype and gene expression quality control for TIM training / Gene expression quality control |
| FastQTL | Permutation-based molecular QTL mapping. | Methods / Training of snTIMs / Genotype and gene expression quality control for TIM training / Gene expression quality control |
| FUMA | Used FUMA SNP2GENE/MAGMA to define previously known gene-trait associations alongside bulk DLPFC S-TWAS. The known set is their union after FDR correction across traits. Set gene type to all, custom MHC coordinates 28477797–33448354 and symmetric 50 kb windows after GRCh37 liftover. | Methods / Enrichment of novel genes |
| KING | Genetic kinship and relatedness estimation. | Methods / I-TWAS and snGReX-PheWAS in MVP / MVP genotype quality control |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / Comparison of MG AD snTWAS with differential gene expression signatures associated with AD pathology |
| MAGMA | Defined previously known gene-trait associations using FUMA SNP2GENE/MAGMA and bulk TWAS, with FDR across traits; gene type all, custom MHC coordinates and symmetric50kb windows. | Methods / Enrichment of novel genes |
| mashr | Class-level S-snTWAS shrinkage uses Z proxies with SE1, missing Z0/SE1e10, data-driven covariances, and excludes EUR Endo/mural. Specificity counts LFSR<=0.05 conditions and retains counts from one through five among six conditions. | Methods / mash Analysis |
| Minimac | Used MVP Release 4 genotypes whose core processing imputed against TOPMed using SHAPEIT4 4.1.3 and Minimac4 before ancestry-specific GWAS/TWAS genotype QC. | Methods / I-TWAS and snGReX-PheWAS in MVP / MVP genotype quality control |
| MungeSumstats | Used liftover within MungeSumstats to convert GWAS summaries to GRCh37 as required by FUMA/MAGMA before defining novel gene-trait associations. | Methods / Enrichment of novel genes |
| PEER | Latent confounder estimation. | Methods / Training of snTIMs / Genotype and gene expression quality control for TIM training / Gene expression quality control |
| PLINK | Used PLINK for several separate genotype workflows: an ancestry-specific 1000 Genomes LD panel for GWAS-summary imputation; MVP genotype QC and sex checks; ROSMAP sample/variant QC and IBD relatedness; and staged FACS-MG QC, LD pruning and genetic PCs. The LD panel reports --ld-window-kb 1000000, --ld-window 1000, --maf 0.01 and --ld-window-r2 0. FACS-MG reports --indep-pairwise 1000 10 0.02, followed by 50 5 0.02. | Methods / I-TWAS and snGReX-PheWAS in MVP / MVP genotype quality control |
| PrediXcan | Genetically predicted expression association. | Methods / Training of snTIMs / Genotype and gene expression quality control for TIM training / Training of cell-type-specific PrediXcan models |
| scVI | Used shared genes and scvi-tools reference models for PsychAD-to-ROSMAP class/subclass label transfer: five hidden layers, ten latent variables, annotation training for 20 epochs with at least 100 cells/cluster/epoch, then 100 transfer epochs. | Methods / Out-of-sample validation of PsychAD snTIMs / Validation of class-level PsychAD snTIMs in ROSMAP |
| SHAPEIT | Used MVP Release 4 genotypes whose data core pre-phased and imputed against TOPMed with SHAPEIT4 v4.1.3 and Minimac4 before the study-specific ancestry and GWAS/TWAS quality control. | Methods / I-TWAS and snGReX-PheWAS in MVP / MVP genotype quality control |
| smartpca | Genetic ancestry principal components. | Methods / I-TWAS and snGReX-PheWAS in MVP / MVP genotype quality control |

XML SHA-256: `67a35ac2cd25950973379382addff05cb689b1a4b1424c71ec1e54b7e8b01209`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P020: Fasting boosts breast cancer therapy efficacy via glucocorticoid activation

Nature · 2025-12-10 · [DOI](https://doi.org/10.1038/s41586-025-09869-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| msigdbr | The study obtained Hallmark gene sets with msigdbr 7.5.1 for clusterProfiler GSEA on ranked human MCF7 xenograft expression changes. The GR and PR activity signatures came from separate sources. | Methods / RNA-seq analyses |
| BWA | BWA aligned xenograft ChIP-seq reads to GRCh38. The authors subsequently filtered by mapping quality, marked duplicates and called peaks. | Methods / ChIP–seq |
| ChIP_Zwart | Processed ChIP-seq through ChIP_Zwart 0.1.2, including alignment, MAPQ/duplicates, input-controlled MACS2 peaks and downstream signal/differential/annotation analyses. | Methods / ChIP–seq |
| ChIPseeker | Annotated genomic locations of ChIP-seq peaks with ChIPseeker 1.26.2, defining promoters from 2 kb upstream to 1 kb downstream of the transcription start site. | Methods / ChIP–seq |
| clusterProfiler | Ran GSEA on xenograft DEGs ranked by log2 fold change using Hallmark, GR and PR signatures, with pvalueCutoff 0.05 and BH correction. The clinical post/pre analysis instead ranked by absolute log10 P times the fold-change sign and used permutation inference. | Methods / RNA-seq analyses |
| deepTools | Used deepTools2.5.3 within ChIP_Zwart0.1.2 for reported FRiP/normalized ChIP-seq signal and tornado plots; bigwigCompare averaged RPGC1x replicate tracks within each condition. | Methods / ChIP–seq |
| DESeq2 | Used DESeq2 1.22.2 for RNA-seq differential expression with adjusted P<0.05 and absolute log2 fold change>1. A separate human post-versus-pre analysis used a DESeq2 negative-binomial Wald test and BH correction before pathway analyses. | Methods / RNA-seq analyses |
| DIA-NN | Data-independent acquisition proteomic quantification. | Methods / Proteomics |
| DiffBind | Differential binding or accessibility across peak-count libraries. | Methods / ChIP–seq |
| GSEA | Ranked gene-set enrichment. | Methods / RNA-seq analyses |
| GSVA | Estimated single-sample pathway activities with GSVA, compared paired post- and pretreatment tumors with Wilcoxon tests, and correlated glucocorticoid-receptor and Hallmark signatures across samples. | Methods / RNA-seq analyses |
| HISAT2 | Mapped paired 51-bp MCF7 xenograft RNA-seq reads to hg38/GRCh38 using HISAT2 2.1.0 before HTSeq count 0.5.3 and DESeq2 1.22.2 differential expression. | Methods / RNA-seq analyses |
| HTSeq | Used HTSeq count 0.5.3 to calculate gene-level read counts after HISAT2 alignment to human hg38/GRCh38. DESeq2 and downstream gene-set analyses were separate. | Methods / RNA-seq analyses |
| MACS | Used MACS2 2.1.2 in the ChIP_Zwart 0.1.2 workflow to call peaks over input ChIP-seq controls and retain q-values below 0.01, before differential binding and annotation. | Methods / ChIP–seq |
| Picard | Marked duplicates with MarkDuplicates after BWA alignment and a MAPQ threshold of 20, before peak calling. | Methods / ChIP–seq |

XML SHA-256: `a49fb2508352ef4d9c68d4f91f317ce500811d59680d824c9ce5b602219becc4`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P021: Lifespan single-cell transcriptomic atlas of the human prefrontal cortex

Nature · 2026-09-23 · [DOI](https://doi.org/10.1038/s41586-026-10271-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600939/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| crumblr | Modeled subclass nucleus abundance across the lifespan after transforming counts and estimating precision weights. Used covariate-adjusted fits for age effects and within-age-group variance analysis. | Age-related changes in nucleus composition |
| dreamlet | Aggregated donor-by-subclass pseudobulks and used voom processing, fitVarPart and differential expression models across age groups in the lifespan cortex atlas. | Remodelling of the DLPFC across the lifespan |
| BD FACSDiva | Collection during fluorescence-activated sorting of frozen-brain nuclei for downstream profiling. | Methods / FANS protocol and snRNA-seq hashing from frozen brain tissue |
| BayesSpace | Loaded nine published spatial domain labels, averaged module PC1 within each sample and domain, then averaged the available sample means within each domain. | Methods / Validation of traDEG modules with spatial transcriptomics |
| Enrichr | Gene-set enrichment. | Methods / Age-associated transcriptomic changes |
| Harmony | The authors describe Harmony 0.1 during atlas integration. In a separate Pegasus step they called pg.run_harmony on regressed PCs, grouped by Source, with 20 maximum iterations and 30 retained components. | Methods / Preprocessing of the snRNA-seq dataset / Data integration |
| Leiden | Grouped nuclei by cell type on a neighbor graph built from Harmony-corrected principal components. | Methods / Preprocessing of the snRNA-seq dataset / Data integration |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / Age-associated transcriptomic changes |
| MAGMA | Used MAGMA gene z-scores to weight disease genes for scDRS1.0.1; scDRS used200 matched control sets and gene-specific technical-noise weighting. | Methods / Single-cell polygenic disease risk score |
| mashr | mashr0.2.79 with adapted dreamlet run_mash shrinks age-associated effects across nine EN, seven IN and four glial subclasses. Group scores multiply 1-LFSR, require nominal P<0.05 in at least two group members, and select scores>0.9. Tau expression specificity and enrichment are separate downstream analyses. | Methods / Degree of sharing across the EN, IN and glial subclasses |
| Monocle | Used Monocle3 1.0.0 on the reported UMAT embedding to reconstruct lineage trajectories and select shortest paths; a modified graph_test with covariates identified trajectory-associated genes. | Methods / Pseudotime analysis and dynamically expressed gene identification and downstream analysis |
| Scanpy | Single-cell expression processing and analysis. | Methods / Preprocessing of the snRNA-seq dataset / Rigorous quality-control pipeline |
| scDRS | Used scDRS1.0.1 to compute nucleus-level disease scores in DLPFC lifespan data from MAGMA gene z-score weights and gene-specific technical noise. Requested20 mean and20 variance bins; used200 mean/variance-matched control sets, vs weighting and normalized control-score output. | Methods / Single-cell polygenic disease risk score |
| SCENIC+ | Multiomic regulatory-network tools and motif reference resources. | Methods / Inference of transcriptional regulators of pseudotime gene modules |
| Scrublet | Used Scrublet 0.2.3 with 10 principal components independently per batch; subsequent downsampling to 1000 UMIs, CPM and log transformation were separate. | Methods / Integrated analysis of lifespan replication dataset / Integration and annotation |
| scVI | Used scvi-tools 1.2.0 to transfer class and subclass annotations from an in-house reference cohort after multi-dataset snRNA-seq preprocessing. | Methods / Integrated analysis of lifespan replication dataset / Integration and annotation |
| STARsolo | Aligned pooled multiplexed single-nucleus RNA-seq reads to hg38 using STARsolo 2.7.9a before genotype-based donor demultiplexing and concordance checks. | Methods / Preprocessing of the snRNA-seq dataset / Computational processing and demultiplexing |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Preprocessing of the snRNA-seq dataset / UMAP |
| variancePartition | Estimated age-associated variance in subclass-specific cortical expression and normalized nucleus counts across four age groups. The expression analysis called dreamlet fitVarPart. The composition code fits log2(age + 1) to residuals from a covariate model. | Methods / Quantification of variance in age |
| voom | Mean-variance weights for expression linear models. | Methods / Pseudobulk data aggregation and covariate selection |

XML SHA-256: `d6e691fbafe8e1c42b7a5dbfab7d06ad9e456f833141e7d1b54c2cba9107b1cd`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P022: Determining structures of RNA conformers using AFM and deep neural networks

Nature · 2024-12-18 · [DOI](https://doi.org/10.1038/s41586-024-07559-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779638/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PyMOL | Linked two Pep-Fold ARM structural models in parallel using PyMOL v2.0 bond building before coarse-grained simulation. | Methods / Peptide design, synthesis of P46 and modelling |

XML SHA-256: `5ccba4c1d2d0484d1d2333343940709f098753424084a66bf821e1f6d514c220`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P023: Causal modelling of gene effects from regulators to programs to traits

Nature · 2025-12-10 · [DOI](https://doi.org/10.1038/s41586-025-09866-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893915/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | The closest module assigned lead variants to an overlapping gene or to a gene with the nearest transcription start or end. The authors separately excluded HLA genes. | Methods / Pathway enrichment analysis of GWAS and LoF top hits / Clumping of GWAS top variants. |
| Bowtie 2 | Aligned trimmed ATAC-seq reads to hg19 for peak analysis, including Jurkat data. | Methods / Linkage disequilibrium score regression |
| clusterProfiler | Used enrichGO and enricher to compare GO and Hallmark enrichment among MCH GWAS and loss-of-function hits, with GO sets of 20–2,000 genes. Also tested the top 200 Perturb-seq genes using genes expressed in K562 cells as background. | Methods / Pathway enrichment analysis of GWAS and LoF top hits / Pathway enrichment analysis. |
| FlashPCA | Genetic principal components. | Methods / LoF burden test in the All of Us cohort |
| HMMRATAC | Used MACS3 3.0.3 hmmratac to call ATAC narrow peaks for RPE1/Jurkat after preprocessing and duplicate filtering. | Methods / Linkage disequilibrium score regression |
| LDSC | Used for SNP heritability estimation; annotation-stratified genetic enrichment. | Methods / Linkage disequilibrium score regression |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / Estimation of gene-regulatory effects from Perturb-seq |
| LOFTEE | Selected high-confidence loss-of-function sites using Ensembl VEP with LOFTEE for the All of Us rare-variant burden analysis; restricted analyzed variants to MAF <1%. | Methods / LoF burden test in the All of Us cohort |
| MACS | Filtered ATAC duplicates with MACS3 3.0.3 and used its hmmratac program to call narrow peaks for RPE1 and Jurkat. Separately reused MACS2 -log10(q) peak strengths in distance-decayed transcription-factor-to-gene regulation scores. | Methods / Linkage disequilibrium score regression |
| PLINK | Used PLINK 1.90b5.3 --clump to select independent GWAS variants with P=5e-8, r2=0.01 and a 10-Mb window. Subsequently merged lead SNPs within 100 kb, retained the smallest-P lead, annotated nearby protein-coding genes using bedtools and excluded HLA. | Methods / Pathway enrichment analysis of GWAS and LoF top hits / Clumping of GWAS top variants. |
| REGENIE | Ran REGENIE LoF gene-burden tests in All of Us using HapMap SNPs from ACAF for step 1, inverse-normal phenotypes in both steps, age/sex/interactions, 16 common-variant and 20 rare-variant PCs. Masks used MAC > 5 and MAF < 1%. | Methods / LoF burden test in the All of Us cohort |
| Trim Galore | Removed adapters from downloaded RPE1 and Jurkat ATAC-seq SRA reads with TrimGalore 0.5.0 before Bowtie2 alignment to hg19 and MACS3 hmmratac peak calling. Other cell types used supplied ENCODE peaks. | Methods / Linkage disequilibrium score regression |
| UCSC liftOver | Converted 830 ENCODE K562 transcription-factor ChIP-seq narrowPeak coordinate sets to hg19 for annotating gene programs. | Methods / Datasets / ChIP–seq data. |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Estimation of gene-regulatory effects from Perturb-seq / Co-expression with marker genes. |
| Ensembl VEP | Variant consequence annotation. | Methods / LoF burden test in the All of Us cohort |

XML SHA-256: `6e73911d0eb7e9d54023ecc3c0d216106778b58c3bc62c8248c9f3232abb4c70`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P024: Single-cell atlas of transcriptomic vulnerability across brain disorders

Nature · 2026-09-23 · [DOI](https://doi.org/10.1038/s41586-025-09573-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| crumblr | Applied precision-weighted centered log-ratio compositional analysis to disease-associated shifts in cell fractions, evaluated replication and used fractions in mediation analyses. | Methods / Compositional variation analysis using crumblr |
| dreamlet | Stacked subclass pseudobulk assays, partitioned gene-expression variance, tested differential expression across brain disorders and combined estimates across brain sources with meta_analysis. | Cross-disorder variation of gene expression |
| BD FACSDiva | FANS collection of frozen-brain nuclei for downstream profiling. | Methods / Isolation and FANS of nuclei from frozen brain specimens with hashing |
| BCFtools | Merged study genotypes with GRCh38 v2a 1000 Genomes genotypes for ancestry assignment. PLINK 2 performed filtering, LD pruning and PCA. | Methods / Processing of genotypes |
| Beagle | Estimated haplotypes across the selected MAPT/17q21.31 genotypes after PCA and three-cluster haplotype grouping; the source reports one burn-in and 23 phasing iterations. | Methods / MAPT locus haplotyping |
| CellBender | Checked possible ambient RNA contamination with CellBender within the snRNA-seq quality-control pipeline. | Methods / Processing of snRNA-seq data / QC |
| Harmony | Harmony removed sequencing-batch effects. Corrected PCA embeddings supplied neighbourhood graphs across successive rounds of cell-class and subclass clustering. | Methods / Processing of snRNA-seq data / Batch correction |
| KING | Genetic kinship and relatedness estimation. | Methods / Processing of genotypes |
| LDSC | Used for cross-trait genetic correlation. | Methods / Co-heritability analysis |
| Leiden | Clustered nuclei before doublet screening, then recalculated features and neighborhoods recursively for class, subclass and subtype annotation. Also used clusters for a separate quality-control and label-transfer analysis. | Methods / Defining cellular taxonomy using iterative clustering / Hierarchical cellular taxonomy |
| MAGMA | Mapped GWAS signals using35kb upstream/10kb downstream gene-body windows, then selected the top1000 MAGMA z-score weights for scDRS across multiple traits. The source names g1000_eur.bim and NCBI38.gene.loc. | Methods / Genetic heritability analysis of polygenic risk |
| mashr | MASH integrates gene/cell-type effects across disease contrasts. Paragraph84 cites P104 via reference168 for composite nonzero-effect testing; it reports all eight disease contrasts and shared scores>=0.05. The inspected downstream author script separately removes shared genes at scores>=0.01 before correlations. | Methods / Evaluation of shared disease signatures |
| Monocle | Compared pseudotime from py-monocle, described in the paper as a Monocle 3 Python wrapper, with neural-network predictions and Palantir in microglia; tried 200 eligible starting cells and retained the highest Braak-stage correlation. | Methods / Trajectory analysis using neural network models / Comparison to traditional trajectory inference methods |
| PLINK 2 | Used explicitly named PLINK (v.2.0) to calculate ancestry PCs after MAF>=0.01, HWE P>=1e-10, variant missingness<=0.01, high-LD-region exclusion and LD pruning with a 1000-kb window, step 10 and r2=0.2. The later EUR set uses autosomal biallelic variants, imputation R2>0.8, HWE P>=1e-6, missingness<=0.02 and ancestry-specific ALFA MAF>=0.01. PLINK 2 also computes AD PRS from separately estimated PRS-CS-auto weights, including and excluding APOE. | Methods / Processing of genotypes |
| PRS-CS | Inferred Alzheimer disease SNP weights with PRS-CS-auto using a developers' 1000 Genomes LD panel and reported a=1,b=0.5,1000 iterations,500 burn-in and thinning5; PLINK2 then computed individual scores. | Methods / PRS calculation |
| Scanpy | Single-cell expression processing and analysis. | Methods / Processing of snRNA-seq data / Alignment |
| scDRS | Applied scDRS after MAGMA across neurological and other GWAS traits, using the top1000 gene weights sorted by z-score and reported default scDRS settings. The AD GWAS excluded APOE; MAGMA annotation used35kb upstream/10kb downstream windows with named1000Genomes EUR and NCBI38 files. | Methods / Genetic heritability analysis of polygenic risk |
| Scrublet | Applied Scrublet to infer further doublets after initial quality filtering, normalization/log transformation and an initial Leiden clustering. | Methods / Processing of snRNA-seq data / Doublet detection |
| scVI | Used scANVI for RADC-to-Xenium label transfer after restricting the reference to shared panel genes: five layers,30 latent variables,20 reference epochs with at least 100 cells/cluster/epoch and 100 transfer epochs. | Methods / Spatial validation of cellular taxonomy / Class label prediction |
| Squidpy | Spatial neighborhood and expression analysis. | Methods / Spatial validation of cellular taxonomy / Definition of rough laminar layers within tissue |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Processing of snRNA-seq data / Alignment |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Defining cellular taxonomy using iterative clustering / Hierarchical cellular taxonomy |
| Vireo | Matched genotypes to demultiplex pooled human brain nuclei after STARsolo alignment to hg38 and before aggregating per-library cell counts. | Methods / Processing of snRNA-seq data / Alignment |
| py-monocle | Computed pseudotime using py-monocle for the Monocle3/Palantir comparison, with 200 eligible roots and selection by Braak-stage correlation. | Methods / Trajectory analysis using neural network models / Comparison to traditional trajectory inference methods |
| Palantir | Ran Palantir as a trajectory-inference comparator on the microglial subset, excluding adaptive and perivascular macrophage cells. In each of200 repeats, a starting cell was sampled among donors with Braak stage0, CERAD score1 and no dementia or mild cognitive impairment. The starting cell yielding the highest Pearson correlation between inferred pseudotime and observed Braak stage was retained for the reported comparison with the neural-network predictions. | Methods / Trajectory analysis using neural network models / Comparison to traditional trajectory inference methods |

XML SHA-256: `95f294a27bf20b44f42ea8b780e347b1cd16849df0e48ee9745ac43600cd7c07`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P025: Earliest modern human genomes constrain timing of Neanderthal admixture

Nature · 2024-12-12 · [DOI](https://doi.org/10.1038/s41586-024-08420-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11839475/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| KIN | KIN analyzed 1240k on-target sites in specimens above 0.05× coverage, using contamination estimates from AuthentiCT or hapCon_ROH. The authors merged specimens assigned to the same individual and reran the analysis. | Methods / Detection of biological kinship and inbreeding |
| BEDTools | The study overlapped inferred Neanderthal segments with the shared intervals of published Neanderthal and Denisovan ancestry deserts. | Methods / Neanderthal ancestry |
| Bowtie 2 | Aligned merged reads of at least 30 bp to an HLA reference in local mode. Investigators inspected unambiguous alignments and reconstructed haplotype consensus sequences. | Methods / Y-chromosome and phenotypes |
| BWA | A named network-aware BWA fork aligned demultiplexed ancient reads to hg19 with study-specific mismatch, gap and seed settings. Library duplicates were handled separately. | Methods / DNA extraction and sequencing |
| GATK | Realigned indels before calling ancient human genotypes from reads filtered by base quality and length. The authors used a stricter length threshold for error-sensitive analyses. | Methods / Data processing, general filters and genotyping |
| SAMtools | The ancient human DNA libraries used a MAPQ threshold of 25 and library-specific length cutoffs obtained from a separate analysis. | Methods / Data processing, general filters and genotyping |
| snpAD | Estimated ancient-DNA substitution-error profiles and genotype frequencies, then called the most likely genotype per site/chromosome in the Zlaty kun and Ranis13 high-coverage genomes. | Methods / Data processing, general filters and genotyping |

XML SHA-256: `3dabca1b006902b4626ef32f25970a049a0a8db449693cab72232e96e8f80bdd`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P026: Structure and mechanism of the Zorya anti-phage defence system

Nature · 2024-12-11 · [DOI](https://doi.org/10.1038/s41586-024-08493-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11946911/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ColabFold | A comparative analysis in the paper explicitly used ColabFold v1.5.2. | Article body |
| ilastik | The authors used ilastik for detecting microscopy foci and segmenting cell areas in time-lapse images. | Methods / TIRF microscopy acquisition and data evaluation |
| AlphaFold | The bacterial defence study reports using AlphaFold2 and AlphaFold3. A separate methods passage credits ColabFold v1.5.2 for comparative modeling. | Article body |
| APBS | Generated electrostatic maps with the APBS electrostatics plugin in PyMOL for structural figure preparation. | Methods / Figure preparation |
| ChimeraX | Used ChimeraX during structural model analysis and for comparison figures. | Methods / Model building and validation |
| MaxQuant | Mass-spectrometry proteomic identification and quantification. | Methods / MS data analysis |
| PyMOL | Manually adjusted ZorA-tail conformations in PyMOL v2.5, inspected predicted structures with v2.5.4 to identify tail starts, prepared figures with v2.5.4/v3.0.2 and calculated electrostatic maps with the APBS plugin. | Methods / Model building and validation |

XML SHA-256: `a187abeddf33a0f8370df96cf901492dd9a4d099d3a940545d5ebdc873432daf`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P027: An RNA splicing system that excises DNA transposons from animal mRNAs

Nature · 2025-12-10 · [DOI](https://doi.org/10.1038/s41586-025-09853-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12779559/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PeptideProphet | Filtered peptide hits to 1% false discovery rate in the FragPipe workflow. | Methods / IP–MS |
| MSFragger | Searched the human SwissProt database for proteins co-immunoprecipitating with CAAP1. The study specified 10 ppm precursor and 0.04 Da product mass tolerances and its digestion and modification rules. | Methods / IP–MS |
| FragPipe | Used FragPipe 18.0 to run the search and postprocess spectra from the CAAP1 co-immunoprecipitation experiment. | Methods / IP–MS |
| AlphaFold | The authors name AlphaFold3 and the AlphaFold Server for protein-interaction modeling. Extended Data Fig. 10 calls the illustrated model an AlphaFold Multimer prediction. | Article body |
| BCFtools | Used SAMtools and BCFtools 1.13 for variant identification after aligning C. elegans reads. GATK subsequently genotyped the mapping SNPs. | Methods / EMS screening and whole-genome sequencing |
| Bowtie 2 | Mapped reads to a combined repetitive and structural RNA reference. Unaligned reads were passed to STAR for alignment to the C. elegans genome. | Methods / RIP–seq |
| BWA | BWA-MEM aligned C. elegans whole-genome sequencing reads to WBcel235/ce11 before SAMtools and BCFtools variant analysis. | Methods / EMS screening and whole-genome sequencing |
| CLAPAnalysis | Processed paired RIP-seq through a Snakemake workflow based on CLAPAnalysis with modified alignment parameters: Trim Galore/FastQC, Bowtie2 repetitive-RNA subtraction, STAR genomic alignment and Picard duplicate removal. | Methods / RIP–seq |
| FastQC | Used 0.11.8 for paired-end RIP-seq quality assessment and 0.12.1 in the separate nf-core RNA splicing workflow. Trim Galore handled trimming in both. | Methods / RIP–seq |
| GATK | Genotyped mapping SNPs and identified mutations absent from the parental mapping strains. SAMtools and BCFtools contributed to the preceding variant analysis. | Methods / EMS screening and whole-genome sequencing |
| IsoQuant | Long-read transcript model identification, correction and quantification. | Methods / Long-read nanopore sequencing and SOS splicing analysis |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / RIP–seq |
| minimap2 | Aligned ONT reads for splicing analyses using minimap2 2.22--r1109dirty: -ax splice -C 0 for SOS, and default -ax splice for hybrid/SOS/F19B2.5.2 UTR analyses. | Methods / Long-read nanopore sequencing and SOS splicing analysis |
| Nextflow | Used Nextflow24.04.4 with nf-core/rnasplice1.0.4 to orchestrate FastQC0.12.1, TrimGalore0.6.7, STAR2.7.9a and rMATS4.1.2 against C.elegans WBcel235/ce11. Differential splicing uses absolute delta-PSI>=0.05 and P<0.05, followed by boxplots. | Methods / Illumina sequencing and alternative splicing analysis |
| nf-core | Reusable sequencing analysis pipelines. | Methods / Illumina sequencing and alternative splicing analysis |
| Picard | Removed PCR duplicates with MarkDuplicates after STAR alignment. | Methods / RIP–seq |
| PyMOL | Illustrated the selected highest-scoring AlphaFold3 multimer/docking prediction using PyMOL v2.5.8. | Methods / AlphaFold3 multimer prediction |
| rMATS | Used rMATS 4.1.2 after STAR alignment of C. elegans reads to quantify alternative splicing events. Selected events with absolute delta PSI at least 0.05 and raw P below 0.05. | Methods / Illumina sequencing and alternative splicing analysis |
| SAMtools | The authors named SAMtools and BCFtools together for variant identification in C. elegans alignments. | Methods / EMS screening and whole-genome sequencing |
| Snakemake | Analysis workflow execution. | Methods / RIP–seq |
| STAR | Aligned paired RIP-seq reads remaining after Bowtie2 repetitive-RNA removal to C. elegans ce11 using STAR 2.7.9a, local ends, minimum matched bases/score 100, unique mapping, noncanonical-junction removal, BySJout filtering and retained unmapped reads. | Methods / RIP–seq |
| Trim Galore | Trimmed paired RIP-seq adapters with TrimGalore 0.6.2 before CLAPAnalysis. A distinct nf-core/rnasplice 1.0.4 workflow used TrimGalore 0.6.7 for adapter/low-quality RNA-seq filtering, followed by STAR and splicing analysis; FastQC versions differ between these workflows. | Methods / RIP–seq |

XML SHA-256: `5c7736fa8079efb345b09556dc4290f29b89ffc1ea02f7c7026616798b8c6fa1`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P028: The structure of apolipoprotein B100 from human low-density lipoprotein

Nature · 2024-12-11 · [DOI](https://doi.org/10.1038/s41586-024-08467-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11839476/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ColabFold | The methods state that ColabFold provided the AlphaFold2 implementation used in the apoB100 structure analysis. | Methods / Model building, refinement and analysis |
| AlphaFold | The authors distinguish AlphaFold2 structure predictions for apoB100 from an AlphaFold3 server analysis of a potential complex. The methods identify ColabFold for the earlier prediction workflow. | Atomic model of apoB100 |
| ChimeraX | Visualized human LDL cryo-EM maps and models with ChimeraX 1.6.1 and clustered the N-terminal domain by its AlphaFold prediction-error matrix. | Methods / Cryo-electron microscopy / Data processing |
| Jalview | UniProt BLAST produced the apoB100 alignment. The authors used Jalview to display it. | Methods / Sequence analysis |

XML SHA-256: `6b3c7c80d635ca977fcf37f0707536890bcbb3498345dca7c16d332002d5a6be`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P029: A direct role for a mitochondrial targeting sequence in signaling stress

Nature · 2025-12-10 · [DOI](https://doi.org/10.1038/s41586-025-09834-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7618714/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | The authors attribute their structural interaction model to AlphaFold3 in the results and Figure 5d. | Defining essential features of MTSMge1 |
| BCLConvert | Demultiplexed the NextSeq 2000 paired 59-base reads before the DRAGEN RNA app aligned them to the R64-1-1 yeast reference. | Methods / Gene expression analysis |
| DESeq2 | Used DESeq2 1.48.1 with described default settings for differential gene expression from featureCounts-derived RNA-seq counts. | Methods / Gene expression analysis |
| DIA-NN | Data-independent acquisition proteomic quantification. | Methods / Sample processing for Mass Spectrometry (MS) analysis |
| DRAGEN | Aligned demultiplexed yeast paired-end reads to S. cerevisiae R64-1-1 with the DRAGEN RNA app on BaseSpace. Rsubread featureCounts produced the gene counts. | Methods / Gene expression analysis |
| featureCounts | Quantified yeast RNA-seq against R64-1-1 using Rsubread featureCounts after BCLConvert demultiplexing and DRAGEN RNA processing. The paragraph reports Rsubread 2.23.2 with R 4.4.1. | Methods / Gene expression analysis |
| Jalview | The authors aligned yeast Mge1 orthologs with MAFFT, calculated conservation and viewed the alignment in Jalview 2.11.3.2. Figure 5a shows a five-residue window and Extended Data Fig. 7a shows column scores. | Methods / Evolutionary analysis |
| MAFFT | Aligned Saccharomyces MGE1 homolog protein sequences with 7.505 using local pairwise alignment and a 1,000-iteration maximum; Jalview then calculated conservation and displayed the alignment. | Methods / Evolutionary analysis |
| Rsubread | Quantified yeast gene-level reads using Rsubread featureCounts, reporting Rsubread 2.23.2 and R 4.4.1 after separate BCL Convert and DRAGEN RNA processing. | Methods / Gene expression analysis |

XML SHA-256: `e4a97689207af74f04de28e08e53fd28f02f5589e0be6aa1fc53d12589ae281d`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P030: Template and target-site recognition by human LINE-1 in retrotransposition

Nature · 2023-12-14 · [DOI](https://doi.org/10.1038/s41586-023-06933-5) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830416/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | The human LINE-1 study identifies a predicted AlphaFold model as a structural input for interpreting the experimental map. | Article body |
| ChimeraX | Used ChimeraX for model visualization, structural alignment and comparison. | Methods / Model building and refinement |

XML SHA-256: `520c2fca114e60be3cab04225f3fcd0d843f29ad217fe67ea696541939aab4cc`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P031: Human gut M cells resemble dendritic cells and present gluten antigen

Nature · 2025-12-10 · [DOI](https://doi.org/10.1038/s41586-025-09829-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872457/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | Analysis and display jointly assigned with FlowJo in organoid flow-cytometry experiments. | Methods / Flow cytometry analysis |
| clusterProfiler | Performed mature-M-cell versus enterocyte GSEA using log2 fold changes and KEGG/all-GO gene sets version 7.4. | Methods / Bulk RNA sequencing of M cell organoids |
| DESeq2 | Used DESeq2 1.26.0 on raw counts in human M-cell single-cell analysis and on mouse M-cell/enterocyte comparisons, and separately analyzed bulk M-cell organoid RNA-seq. Reported context-specific fold-change/P cutoffs; the statistics section describes a two-sided negative-binomial Wald test. | Methods / Re-analysis of primary human intestinal scRNA-seq datasets |
| Enrichr | Gene-set enrichment. | Methods / Re-analysis of primary human intestinal scRNA-seq datasets |
| GSEA | Ranked gene-set enrichment. | Methods / Bulk RNA sequencing of M cell organoids |
| Scanpy | Single-cell expression processing and analysis. | Methods / Re-analysis of scRNA-seq datasets of mouse intestinal tissue- or organoid-derived M cells |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Sample preparation and scRNA-seq analysis of M cell organoids |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Sample preparation and scRNA-seq analysis of M cell organoids |

XML SHA-256: `5b4d5ab5efcec7e09d836e2cd6e45388588aef1e37683e10fa5f6e242fcb415e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P032: Central control of dynamic gene circuits governs T cell rest and activation

Nature · 2024-12-11 · [DOI](https://doi.org/10.1038/s41586-024-08314-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| influential | The authors report influential 2.2.7 together with ggraph for visualizing connections. Both archived directed-network figure scripts load influential. | Methods / Perturb-seq analysis |
| ggraph | The authors used ggraph 2.1.0 and influential 2.2.7 to visualize connections among differentially expressed genes. Their figure scripts call ggraph and map graph attributes onto the plotted nodes and edges. | Methods / Perturb-seq analysis |
| igraph | The authors' Figure 3 R script constructs directed graphs with supplied vertices and explicitly calls igraph::as_data_frame to recover the edge table. The Figure 4 script constructs directed graphs with inferred vertices. | Archived Figure 3 directed-network R script |
| msigdbr | The authors retrieved all human sets with msigdbr 7.5.1 and selected gs_name and gene_symbol for clusterProfiler GSEA in two conditions. Figure 5e names the MYC_UP.V1_UP set. | Methods / Bulk RNA-seq analysis |
| GenomicAlignments | Counted imported BigWig intervals separately over TSS and gene-body features with summarizeOverlaps in IntersectionNotEmpty mode. The released function adds one to each count and divides each by its inclusive region width. | Methods / Polymerase pausing analysis |
| Subread suite | Used featureCounts from Subread 2.0.1 to count deduplicated alignments against GENCODE v41 basic. | Methods / Bulk RNA-seq analysis |
| bcl2fastq | Generated CUT&RUN FASTQ files with bcl2fastq 2.19 and the explicit --minimum-trimmed-read-length 8 setting. | Methods / CUT&RUN analysis |
| BEDTools | The authors converted paired BAM reads to BEDPE, filtered same-chromosome short pairs and used genomecov -bg to generate input tracks for SEACR. | Methods / CUT&RUN analysis |
| Bowtie 2 | Mapped human T-cell reads to GRCh38 with dovetailing. Calibration used a separate reference and disabled both overlap and dovetailing. Both alignments reported 10–700 bp inserts, eight threads, local mode and the literal very-sensitive preset. | Methods / CUT&RUN analysis |
| BWA | The nf-core ChIP-seq workflow used BWA to align trimmed reads to hg38 and mm10 before duplicate, quality and problematic-region filtering. | Methods / ChIP–seq analysis |
| Cell Ranger | Counted Perturb-seq GEX, guide and antibody libraries using cellranger count v7.1.0, expect-cells=45000 and chemistry=SC5P-R2; aggr combined counts across wells. | Methods / Perturb-seq analysis |
| clusterProfiler | Ran GSEA with all human gene sets obtained through msigdbr 7.5.1 in the bulk RNA-seq analysis. | Methods / Bulk RNA-seq analysis |
| Cutadapt | Cutadapt 2.10 trimmed adapters from bulk RNA-seq FASTQs before separate seqtk quality trimming and STAR alignment. Cutadapt 1.18 trimmed CUT&RUN FASTQs before Bowtie 2 alignment. | Methods / Bulk RNA-seq analysis |
| Cytoscape | The bulk RNA-seq Methods name Cytoscape 3.8.2 for displaying the apoptosis pathway after pathway enrichment. In the mass-spectrometry analysis the authors also used Cytoscape to show candidate protein interactions, adding links from STRING. They selected interactions using SAINTexpress and quantified changes with MSstats. | Methods / Bulk RNA-seq analysis |
| deepTools | Used deepTools3.5.5 computeMatrix scale-regions with3kb upstream/downstream,5kb scaled gene bodies and skipZeros, followed by plotProfile perGroup, on scaled STAT5A ChIP-seq bigWigs and expressed-gene BED regions. | Methods / CUT&RUN and ChIP–seq visualization |
| DESeq2 | Used DESeq2 1.32.0 for donor-adjusted RNA/ADT pseudobulk perturbation comparisons. Separate uses include bulk RNA-seq with size factors estimated across all samples, CUT&RUN mark differences and size-factor-scaled tracks, and variance stabilization for activation-gene selection before GSVA scoring. | Methods / Perturb-seq analysis |
| FastQC | Generated per-sample bulk RNA-seq quality metrics alongside RSeQC and MultiQC. | Methods / Bulk RNA-seq analysis |
| featureCounts | Used featureCounts from Subread 2.0.1 to count deduplicated alignments against GENCODE v41 basic. | Methods / Bulk RNA-seq analysis |
| GenomicRanges | Genomic-range containers and overlap operations in R. | Methods / CUT&RUN analysis |
| GSVA | Used GSVA 1.40.1 on a SummarizedExperiment of normalized public RNA-seq counts and a 797-gene activation signature, with a Poisson kernel and gene-set size limits of 10 and 6,000. | Methods / MED12 CAR activation scoring |
| Harmony | Harmony corrected donor-associated variability after PCA of normalized RNA and antibody-derived tag data. | Methods / Perturb-seq analysis |
| MACS | Called CXXC1 and MED12 ChIP-seq peaks with MACS2 2.2.6 callpeak at q-value 0.05 on pooled AAVS1-knockout donor BAMs; used input samples for CXXC1 background and MED12-knockout samples for high-confidence MED12 background. | Methods / ChIP–seq analysis |
| MaxQuant | Mass-spectrometry proteomic identification and quantification. | Methods / Mass spectrometry |
| MSstats | Statistical proteomic differential analysis. | Methods / Mass spectrometry analysis |
| MultiQC | The authors generated per-sample quality metrics using FastQC 0.11.9, RSeQC 3.0.1 and MultiQC 1.9 in their bulk RNA-seq analysis. The Methods distinguish this quality-control stage from count generation and differential-expression testing. | Methods / Bulk RNA-seq analysis |
| nf-core | Reusable sequencing analysis pipelines. | Methods / ChIP–seq analysis |
| RSeQC | The authors generated sample QC metrics with RSeQC 3.0.1 alongside FastQC and MultiQC after UMI deduplication of human T-cell RNA alignments. | Methods / Bulk RNA-seq analysis |
| rtracklayer | Imported spike-in-scaled RNA polymerase II CTD BigWigs for pausing analysis and read scaled tracks for visualization with ggplot2. | Methods / Polymerase pausing analysis |
| SAMtools | SAMtools view converted alignments to BAM while excluding reads with the unmapped flag. BEDTools performed the subsequent paired interval conversion. | Methods / CUT&RUN analysis |
| sctransform | Applied Seurat 4.3.0.1 SCTransform while regressing S.Score and G2M.Score. ADT CLR normalization, HTODemux, Harmony and WNN were separate. | Methods / Perturb-seq analysis |
| seqtk | Trimmed low-quality bases from bulk RNA-seq reads after Cutadapt adapter removal and before STAR GRCh38 alignment. The paper reports seqtk v0.5.0 without a trimming command or quality threshold. | Methods / Bulk RNA-seq analysis |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Perturb-seq analysis |
| souporcell | Ran souporcell_pipeline.py for each well using BAMs, barcodes and reference FASTA. Used shared_samples.py on output VCFs to match donors across wells. | Methods / Perturb-seq analysis |
| STAR | Aligned adapter/quality-trimmed bulk RNA-seq reads to GRCh38 with STAR 2.7.10a before UMI-tools counting/deduplication and featureCounts quantification using GENCODE v41. | Methods / Bulk RNA-seq analysis |
| UMI-tools | Counted UMIs and removed duplicate alignments in bulk human RNA-seq with UMI-tools 1.0.1. The authors then used featureCounts for gene expression. | Methods / Bulk RNA-seq analysis |

XML SHA-256: `b69e9f3d24233ed51dabe954b63664dcbf8e15e7af5d419babb0018173e1ecb6`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P033: The landscape of genomic structural variation in Indigenous Australians

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06842-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733147/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Applied Clair3 and Sniffles2 calls to local reference sequence for each haplotype using consensus 1.12. The authors then extracted sequence around STR sites and used Tandem Repeat Finder for characterization. | Methods / Analysis of STRs |
| BEDTools | BEDTools intersect required full containment of the gene interval in a CNV with an overlap fraction of 1.0. | Methods / Analysis of large CNVs |
| BWA-MEM2 | Mapped matched Illumina short-read libraries to hg38 and T2T-chm13 with BWA-MEM2 2.2.1 and -Y, using sex-specific reference genomes while comparing long-read mappings separately. | Methods / Alignment to reference genome |
| Guppy | Called human genomic reads with Guppy 6.0.1 through Buttery-eel after the instrument data were converted to BLOW5. Excluding reads below mean Q7 retained reads at the cutoff. | Methods / ONT data processing |
| minimap2 | Mapped ONT reads with minimap2 2.22 using -x map-ont -a --secondary=no --MD to sex-specific XY/XO hg38 or T2T-CHM13 references. | Methods / Alignment to reference genome |
| RepeatMasker | Scanned extended variant alleles with RepeatMasker 4.1.2-p1 using -species human -gff -s -norna -nolow, then classified mobile elements with inclusive 75% consensus and variant-coverage thresholds. | Methods / Structural variation repeat classification |
| Sniffles | Called indels and structural variants described as larger than 20 bp with Sniffles2 2.0.2, guided by tandem-repeat annotations, within a custom local STR genotyping workflow. | Methods / Analysis of STRs |
| UCSC liftOver | Mapped structural-variant coordinates from T2T-CHM13 to hg38 before comparisons with gnomAD, deCODE and HGSVC SV sets using reciprocal-overlap categories. | Methods / Comparison to annotations |

XML SHA-256: `8c03b8a89cf60855e270dd75a5c5cfa6fe4d9ca7cbcf0e64cfe471e50db97249`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P034: Neutralizing GDF-15 can overcome anti-PD-1 and anti-PD-L1 resistance in solid tumours

Nature · 2024-12-11 · [DOI](https://doi.org/10.1038/s41586-024-08305-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779642/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / Gene expression analysis of GDFATHER patient biopsies |

XML SHA-256: `2fa4797d9f3f49c8fa17085e25076eb7bc0e73722a979a63e1c9afb15f28a34f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P035: Mapping the genetic landscape across 14 psychiatric disorders

Nature · 2025-12-10 · [DOI](https://doi.org/10.1038/s41586-025-09820-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12779569/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| DEPICT | Gene-set and tissue enrichment of GWAS loci. | Methods / Genomic SEM / Stratified genomic SEM |
| EWCE | Compared EWCE and competitive MAGMA enrichment and averaged their FDR-adjusted P-values for the reported results. | Methods / Functional annotation |
| Genomic SEM | Genetic covariance and structural equation modelling. | Methods / Genomic SEM / Genome-wide models |
| LAVA | After screening 1,093 loci for local SNP heritability in each disorder, the authors tested 24,273 pairs of regional signals with LAVA. They supplied bivariate LDSC intercepts to account for sample overlap. | Methods / LAVA |
| LDSC | SNP heritability, genetic correlation or functional partitioning. | Methods / Genomic SEM / Genome-wide models |
| MAGMA | Used MAGMA.Celltyping in R for competitive genome-wide gene-set regression with 1000Genomes European LD,GRCh37 and35kb upstream/10kb downstream windows; averaged MAGMA and EWCE FDR-adjusted P-values for reported results. | Methods / Functional annotation |
| MAGMA.Celltyping | Used the MAGMA.Celltyping R package for competitive gene-set enrichment with European LD and strand/window-specific gene mapping. | Methods / Functional annotation |
| MiXeR | The authors fitted univariate MiXeR models and selected eight psychiatric disorders for bivariate estimates of shared causal variants, including effects with opposite directions. GWAS power and model fit guided the selection. | Methods / MiXeR |
| PLINK | Used for LD-based variant selection. | Methods / Locus definition and cross-locus overlap |
| Popcorn | Cross-population genetic correlation. | Methods / Cross-ancestry analyses |

XML SHA-256: `7fcb5520e426b53ab60f09e79907f5f2368afcc3d99989eea98fe39c00fbc52e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P036: Somatic evolution following cancer treatment in normal tissue

Nature · 2025-12-10 · [DOI](https://doi.org/10.1038/s41586-025-09792-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13190248/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaMissense | Annotated duplex-sequencing mutations with AlphaMissense and classified scores strictly above 0.56 as putative drivers. The study reported 14 distinct putative BRAF driver mutations across 11 samples from one person. | Methods / Duplex sequencing bioinformatic analyses |
| BWA | BWA-MEM aligned reads after UMI extraction to a GRCh38 reference without alternate contigs. Duplex consensus processing followed separately. | Methods / Duplex sequencing bioinformatic analyses |
| dndscv | Estimated positive and negative selection using a bespoke coding reference for the sequencing panel, with the192-channel opportunity matrix adjusted by per-gene median coverage for each sample, tissue and cohort and zero coverage at blacklisted sites. | Methods / Positive selection analyses |
| NanoSeq | The cancerit NanoSeq 3.5.5 pipeline called somatic variants in normal tissues of individuals exposed to cancer treatment. Whole-genome sequence or a separate NanoSeq sample from the same individual supplied the normal control. | Methods / Duplex sequencing bioinformatic analyses |
| Nextflow | Used a bespoke Nextflow DuplexPipe workflow for duplex FASTQ processing with fgbio2.2.1, UMI extraction using FastqToBam and bwa-mem0.7.17 alignment. The reference is GRCh38 GCA_000001405.15 without alternate contigs and with a U2FA1 mapping patch. | Methods / Duplex sequencing bioinformatic analyses |
| SAMtools | SAMtools sorted reformatted BAM files in template-coordinate order before UMI grouping and duplex consensus calling. | Methods / Duplex sequencing bioinformatic analyses |

XML SHA-256: `31cdaf15cf7c4bbe58add2c4a6e8b0c2edecf1135a9a5c21e667c390351bbd8f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P037: Bioactive glycans in a microbiome-directed food for children with malnutrition

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06838-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10764277/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| bcl2fastq | Demultiplexed pooled NovaSeq 6000 paired-end shotgun metagenomic reads with bcl2fastq. | Methods / MAGs / Short-read shotgun sequencing |
| Bowtie 2 | Aligned trimmed metagenomic read pairs to human hg19 before removing host-derived sequences. | Methods / MAGs / Short-read shotgun sequencing |
| DESeq2 | Used DESeq2 1.34.0 variance stabilization on the unfiltered Kallisto count population before retaining 837 MAGs selected using TPM>5 in more than 40% of 707 samples. Transformed abundances then entered linear mixed models relating MAGs to WLZ. | Methods / Defining the relationship between MAG abundances and WLZ |
| DIAMOND | Aligned predicted MAG proteins and separately predicted gene fragments against a curated protein database with DIAMOND2.0.0; used the50 highest bit-score hits for subsequent domain-boundary clustering and annotation. | Methods / Subsystem-based annotation and prediction of functional capabilities (inferred metabolic phenotypes) of MAGs and cultured P. copri strains |
| edgeR | Count-based differential expression analysis. | Methods / Microbial RNA-seq analysis of MAG gene expression |
| FastQC | Checked microbial RNA-seq quality and adapter contamination both before and after trimming the paired reads. | Methods / Microbial RNA-seq analysis of MAG gene expression |
| fgsea | Ranked WLZ-associated MAG transcripts by fold-change direction times negative log10 P and tested metabolic-pathway transcript sets of at least ten genes across treatment, response-quartile, time and interaction contrasts; used BH q below 0.1. | Methods / Microbial RNA-seq analysis of MAG gene expression |
| ggtree | Phylogenetic tree visualization. | Methods / Constructing a marker-gene-based phylogeny for P. copri MAGs and cultured P. copri isolates |
| GSEA | Ranked gene-set enrichment. | Methods / Determining the effects of MDCF-2 supplementation on the abundances of WLZ-associated MAGs |
| IQ-TREE | Built a maximum-likelihood nucleotide tree from 142 aligned core genes for 34 Bifidobacterium MAGs and 14 reference genomes, using B. gallicum DSM 20093 as the outgroup to refine MAG classifications. | Methods / MAGs / MAG taxonomy |
| kallisto | Used kallisto0.43.0 for metagenomic contig/MAG abundance and metatranscriptomic transcript quantification. DNA TPM prevalence/abundance filters selected837MAGs; later RNA counts excluded rRNA and low-DNA-abundance MAGs. | Methods / Defining the relationship between MAG abundances and WLZ |
| MAFFT | Aligned concatenated nucleotide sequences of 142 core genes from 34 Bifidobacterium MAGs and 14 reference genomes with 7.313 before microseq trimming and IQ-TREE phylogenetic classification. | Methods / MAGs / MAG taxonomy |
| MetaBAT2 | Metagenomic assembly binning and read-depth processing. | Methods / MAGs / Short-read shotgun sequencing |
| Trim Galore | Removed adapters and low-quality sequence using TrimGalore 0.6.4 for shotgun microbial DNA and RNA. Discarded the entire paired observation if either mate was shorter than 50 bases for DNA or 100 bases for RNA; used separate pre/post FastQC checks. | Methods / MAGs / Short-read shotgun sequencing |
| variancePartition | Used TMM normalization, voomWithDreamWeights and dream to estimate treatment and treatment-by-week effects on MAG abundance, with a participant random intercept. The authors used span 0.8 and tested both coefficients with BH adjustment. | Methods / Determining the effects of MDCF-2 supplementation on the abundances of WLZ-associated MAGs |

XML SHA-256: `812e36432230a2cb9fdad7c98df03a2ab9131acdee41ba0847b8aa9c9aa312f7`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P038: TM184C is a GPCR-like regulator of intercellular exchange and autophagy

Nature · 2026-09-09 · [DOI](https://doi.org/10.1038/s41586-026-10993-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13581589/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| MSFragger | Searched human SwissProt using the collision-induced dissociation spectra collected in the experiment. | Methods / MS data acquisition and analysis from gel |
| BD FACSDiva | FACSAria II fluorescence-based selection of astrocyte/PDX stable cell lines. | Methods / Stable cell line generation using lentiviral transduction for imaging |
| AlphaFold | The authors downloaded the AlphaFold database on 20 July 2023 and screened its AlphaFold2 models for structural homology. They name TM-align for comparison and the afdb50-minimal Foldseek database for an additional search. | Methods / Downloading the AF2 v.4 dataset |
| Cytoscape | The authors generated reduced node and edge tables from BLASTp protein-similarity graphs for display in Cytoscape 3.10.3. Supplementary Data 1–3 contain interactive Cytoscape sessions, including a graph of 2,029 human proteins coloured by bitscore, and two views of 2,000 proteins coloured by bitscore and depth or by superkingdom. | Methods / Software used |
| PyMOL | Listed PyMOL v3.4.19 among the software used in the study. | Methods / Software used |

XML SHA-256: `ccafee9b75be7412b12beb07f4a3ac0883682a5b40f0389d3c96f6f09d5e909a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P039: Slide-tags enables single-nucleus barcoding for multimodal spatial genomics

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06837-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10764288/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| CellBender | Used CellBender 0.2.0 for background correction and cell calling in mouse embryo, human brain, tonsil and melanoma; expected cells followed Cell Ranger calls and 40,000 droplets were included, with learning rate 0.00005 when default cell probabilities were inadequate. The same processing was applied to multiome gene-expression counts. | Methods / Slide-tags data preprocessing / snRNA-seq data |
| Cell Ranger | Used GEX v6.1.2 mkfastq/count with include-introns against GRCh38 or mm10, and ARC v2.0.2 mkfastq/count for human multiome data. GEX aggr adjusted sequencing-depth differences; its cell calls/barcodes also supported spatial matching and reproducibility denominators. | Methods / Slide-tags data preprocessing / snRNA-seq data |
| chromVAR | Calculated per-nucleus motif accessibility Z scores through Signac RunChromVAR with chromVAR1.16.0 after constructing motif annotations from human JASPAR2020 motifs. Correlated motif scores with mesenchymal-like scores using Pearson correlation and BH correction, then tested spatial autocorrelation with ape Moran.I and inverse-squared-distance weights. | Methods / Melanoma analysis / ATAC analysis |
| clusterProfiler | Applied enrichGO with default parameters to spatially varying genes with Z above seven, using org.Hs.eg.db 3.16.0 biological-process annotations; selected displayed terms with adjusted P below 1e-8 in at least one cell type. | Methods / Human brain analysis / Identification of layers and layer-dependent gene expression |
| Enrichr | Gene-set enrichment. | Methods / Melanoma analysis / Differential gene expression, differential chromatin gene scores and gene set enrichment analysis |
| Harmony | The authors attributed label transfer from a published human cortex dataset to Harmony and plotted the resulting neuronal subtypes spatially. | Methods / Human brain analysis / Quality control and cell type assignment |
| inferCNV | The authors ran inferCNV 1.3.3 on two expression assays separately: conventional Slide-tags snRNA-seq and the RNA component of 10x multiome. They extracted CellBender-corrected counts from annotated Seurat objects, selected all non-tumour cells as references and compared two spatially separated tumour clusters. The inferred chromosome 6 difference appears in Fig. 4d (multiome) and Extended Data Fig. 8f (snRNA-seq). | Methods / Melanoma analysis / Inferring CNV |
| Louvain | Used Seurat FindClusters on shared-neighbor graphs for Slide-tags, method comparisons and tissue-specific subanalyses. Resolutions included 0.4 in tonsil zonation, 0.5 in CA1 and 0.8 or 1 in other analyses. | Methods / Mouse brain analysis / Quality control and cell type assignment |
| MACS | Recalled ATAC peaks across all cells with the Signac CallPeaks wrapper using MACS2 2.2.7.1, then mapped fragments to peaks/nuclei and removed nonstandard-chromosome and blacklist regions. | Methods / Melanoma analysis / Quality control and cell type assignment / Multiome ATAC and snRNA-seq data |
| RSEM | Described RSEM-derived bulk mouse-brain gene TPM, produced after STAR alignment, as a comparator for Slide-tags and Slide-seq. | Methods / Mouse brain analysis / Comparison of Slide-tags snRNA-seq versus bulk RNA-seq |
| sctransform | Used SCTransform-normalized counts in spatial receptor-ligand expression correlations with a 100-micrometre adjacency definition. | Methods / Tonsil analysis / Spatial receptor–ligand prediction |
| seqtk | Downsampled spatial-barcode FASTQ reads to 25 million records for computational efficiency and consistency, before matching candidate cell barcodes to Cell Ranger/CellBender outputs and spatial barcode coordinates. | Methods / Slide-tags data preprocessing / Spatial barcode data |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Mouse brain analysis / Quality control and cell type assignment |
| Signac | Used Signac 1.9.0 to import ATAC data, call peaks with MACS2 2.2.7.1, and construct FeatureMatrix counts. RunTFIDF and RunSVD provided LSI; the analysis used dimensions 2–30. Created a motif object with human JASPAR2020, ran chromVAR, and computed GeneActivity. | Methods / Melanoma analysis / Quality control and cell type assignment / Multiome ATAC and snRNA-seq data |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Mouse brain analysis / Comparison of Slide-tags snRNA-seq versus bulk RNA-seq |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Mouse brain analysis / Quality control and cell type assignment |

XML SHA-256: `63233a1092cf7fe1c862864ab76af7f4c3ac6c2b5f8005998bc9c35f16eead1d`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P040: PLA2G2D in tumour-draining lymph nodes regulates anti-tumour immunity

Nature · 2026-09-09 · [DOI](https://doi.org/10.1038/s41586-026-10954-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | FACSymphony A5 cytometry acquisition after staining thawed tumor-draining lymph-node cells. | Methods / Flow-cytometry analysis |
| ilastik | The authors trained ilastik with annotated image crops to classify nucleus, cytoplasm and background. CellProfiler subsequently used the pixel classifications to construct cell masks and extract intensities. | Methods / Cell segmentation |
| Cell Ranger | Aligned and quantified GEM-X Universal 3-prime v4 on-chip-multiplexed mouse libraries against GRCm39-2024-A with CellRanger, reported as v9.01. | Methods / Single-cell RNA-seq and data analysis |
| clusterProfiler | Used GSEA with default settings against custom dendritic-cell, macrophage and CD8 T-cell signatures and applied BH correction. | Methods / GSEA |
| DESeq2 | Used DESeq2 1.48.2 for bulk stimulated-T-cell expression differences from HOMER/RefSeq-derived counts, after an expression filter described using RPKM. Selected genes at adjusted P<0.05 and absolute log2FC>0.5. | Methods / Bulk RNA-seq of stimulated T cells |
| GSEA | Ranked gene-set enrichment. | Methods / GSEA |
| Harmony | The authors used Harmony after PCA for sample batch correction and used the first 30 PCs in shared-nearest-neighbour clustering. | Methods / Single-cell RNA-seq and data analysis |
| HOMER | Used HOMER 5.1 analyzeRepeats.pl to calculate raw exon counts and RPKM for RefSeq genes in stimulated CD8 T-cell bulk RNA-seq before DESeq2 1.48.2 differential expression. | Methods / Bulk RNA-seq of stimulated T cells |
| RSEM | Reused log2(x + 1)-transformed RSEM-normalized TCGA counts and phenotype data downloaded from UCSC Xena. | Methods / Analyses of publicly available transcriptome data |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Single-cell RNA-seq and data analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Single-cell RNA-seq and data analysis |

XML SHA-256: `613a8a837a2bbebd1501da55e1f7167296630c8a94477fe415cdea0c273c53ad`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P041: Indigenous Australian genomes show deep structure and rich novel variation

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06831-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733150/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ADMIXTURE | Estimated global ancestry after merging with low-coverage 1000 Genomes and LD thinning, testing K=2..12 with CV and reporting K=6. Separately analyzed ancestry-masked data with K=2..8, with CV supporting K=4/5, and compared structure in other continental cohorts. | Methods / Ancestry inference |
| BCFtools | Called ROH with 1.11 defaults on unmasked datasets, then counted segments longer than one megabase per individual and summed their lengths. | Methods / Runs of homozygosity |
| BEAST | Inferred mitochondrial phylogenies using BEAST before summarizing maximum clade credibility trees. | Methods / Mitochondrial genetic structure and diversity |
| GATK | Called mitochondrial variants with HaplotypeCaller at ploidy one. The study used maternal parent–offspring concordance among its validation checks. | Methods / Mitochondrial genetic structure and diversity |
| KING | Genetic kinship and relatedness estimation. | Methods / Kinship inference |
| PLINK | Used for genotype quality control. | Methods / Genomic variation |
| PolyPhen-2 | Requested PolyPhen scores and predictions from VEP on masked and unmasked data and compared the predicted functional burden of coding variants across populations. | Methods / Genomic variation |
| RFMix | Local ancestry inference. | Methods / Ancestry inference |
| SHAPEIT | Phased genomes with the reported ShapeIT v2.12 at default parameters, using the low-coverage 1000 Genomes reference panel and phase-informative reads. Linked reads were used to estimate switch error rates and select a phasing strategy. | Methods / Haplotype inference |
| SIFT | Requested SIFT scores and predictions from VEP on masked and unmasked data. Counted homozygous nonreference substitutions with SIFT scores below 0.05 per individual and compared populations. | Methods / Genomic variation |
| smartpca | Genetic ancestry principal components. | Methods / Ancestry inference |
| TreeAnnotator | Produced maximum clade credibility tree summaries from the BEAST mitochondrial phylogenetic analysis. | Methods / Mitochondrial genetic structure and diversity |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Population structure |
| Ensembl VEP | Variant consequence annotation. | Methods / Genomic variation |

XML SHA-256: `ae9b254ed9a0725706c14c83dc1242fc7281e48d89adfaa79e2b9032e1ed199d`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P042: Whole-genome landscapes of 1,364 breast cancers

Nature · 2025-12-03 · [DOI](https://doi.org/10.1038/s41586-025-09812-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Processed breast-cancer VCF files with BCFtools 1.9. VEP supplied consequence annotations, and reviewers curated calls in the Inocras genome browser. | Methods / Genomic analysis and interpretation |
| BWA | BWA-MEM aligned breast cancer whole-genome reads to GRCh38 for subsequent genomic analysis. | Methods / Genomic analysis and interpretation |
| CancerVision | Ran whole-genome cancer analysis and interpretation through the CancerVision platform, including mapping, preprocessing and somatic calling. | Methods / Genomic analysis and interpretation |
| DELLY | Structural variant discovery. | Methods / Genomic analysis and interpretation |
| dndscv | Used dNdSCV as one of seven components in IntOGen2023 for protein-coding driver discovery, and used its missense and nonsense selection ratios for a separate driver-role classification. | Methods / Identification of protein-coding driver genes |
| GATK | Combined Mutect2 and Strelka2 calls in breast tumours and matched normals, then applied the study’s read-support, VAF and population filters. | Methods / Genomic analysis and interpretation |
| Mutect2 | Called somatic SNVs and short indels with Mutect2 in GATK 4.0 as part of the CancerVision tumour/normal workflow. | Methods / Genomic analysis and interpretation |
| Strelka2 | Called somatic SNVs and short indels with Strelka2 alongside Mutect2 in the whole-genome cancer analysis. | Methods / Genomic analysis and interpretation |
| Ensembl VEP | Variant consequence annotation. | Methods / Genomic analysis and interpretation |

XML SHA-256: `0b77101ea70ebffaaff42dbf7f46f28824a2ea9bf42e71af721cd20d561ef992`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P043: Single-cell analysis of chromatin accessibility in the adult mouse brain

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06824-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719105/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | The authors combined peaks across cell clusters and used shuffleBed to select genomic background regions outside DNase-hypersensitive sites. | Methods / Identification of reproducible peak sets in each cell cluster |
| BWA | BWA aligned demultiplexed cell-indexed reads to mm10. SnapATAC2 subsequently built fragments for accessibility analysis. | Methods / Processing and alignment of sequencing reads |
| ChIPseeker | Used ChIPseeker 1.34.1 for the genomic-location strategy linking TE-derived candidate cis-regulatory elements to genes within 3 kb flanking regions; cCRE-gene correlation was a separate strategy. | Methods / TE analysis |
| clusterProfiler | Performed GO enrichment with analysis-specific background genes, Fisher exact P values and BH multiple-comparison correction. | Methods / GO enrichment |
| Leiden | Used SnapATAC2 modularity clustering on 50-neighbor chromatin-accessibility graphs. Evaluated resolutions from 0.1 to 2 in increments of 0.1 with silhouette and visual checks. | Methods / Iterative cell clustering / Graph-based clustering |
| MACS | Called peaks from Tn5-corrected cell-cluster pseudobulks, biological replicates, half-read pseudoreplicates and their pool using MACS2 with shift -75, extension 150, no model, summits, SPMR and q-value 0.01. Extended summits to 501 bases and filtered reproducible peaks with score per million at least 5. | Methods / Identification of reproducible peak sets in each cell cluster |
| Monocle | Used Cicero for Monocle 3 to infer cis-co-accessible cCRE pairs per cell subclass, using mm10, default Cicero parameters and 500 kb genomic windows. | Methods / Inference of cis-co-accessible cCREs |
| RepeatMasker | Used HOMER with UCSC mm10 refGene and RepeatMasker annotations to annotate transposable-element overlap at cCREs before separate mixture-model analyses. | Methods / TE analysis |
| Scrublet | Called doublets with the modified Scrublet workflow in SnapATAC2 on selected 500-bp accessibility tiles, with expected rate 0.08 and score cutoff 0.5. | Methods / Doublet removal |
| Seurat | Used for dataset integration. | Methods / Integration analysis with scRNA-seq data |
| SnapATAC2 | The authors converted paired alignments to fragments, filtered nuclei at 1,000 fragments and TSSe 10, and ran modified Scrublet on selected 500-bp tiles with expected doublet rate 0.08. The paper describes a score cutoff of 0.5. The removal script thresholds doublet probability at >0.5. They used weighted spectral embedding, nearest neighbors and iterative Leiden clustering, and computed gene activity from promoter and gene-body accessibility. | Methods / Doublet removal |
| UCSC liftOver | Used reciprocal mouse-human liftOver searches to identify orthologous cCREs, with more than50% of bases mapped; accessibility conservation was then assessed against human cCREs. | Methods / Sequence conserved, chromatin accessibility conserved and mouse-specific cCREs |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Iterative cell clustering / Graph-based clustering |
| Cicero | Predicted cis-co-accessible cCRE pairs separately across 275 subclasses with Cicero for Monocle3, mm10, 500-kb windows and default parameters, followed by shuffled-background score fitting and FDR filtering. | Methods / Inference of cis-co-accessible cCREs |
| fitdistrplus | Fitted a normal distribution to co-accessibility scores from shuffled cCRE matrices for subclass-specific background comparisons. | Methods / Inference of cis-co-accessible cCREs |

XML SHA-256: `f8770e7b1232faedccba9e6bc4ddb1fb4db75a536adeff8473458534dab4d5a1`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P044: Fetal hepatocytes protect the HSPC genome via fetuin-A

Nature · 2024-12-04 · [DOI](https://doi.org/10.1038/s41586-024-08307-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11711094/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | FACSAria III collection/sorting of human Lin-negative CD34-positive and mouse stem/progenitor populations. | Methods / Isolation of human HSPCs |
| Bowtie 2 | Mapped paired CUT&Tag reads to mm10 with very-sensitive end-to-end alignment, no mixed or discordant pairs and 10–700 bp inserts. A second description refers to unique reads and at most two mismatches. | Methods / Cut&Tag data processing |
| BWA | BWA-MEM mapped trimmed ATAC-seq reads and mouse HSPC whole-genome reads to mm10 in separate analyses. | Methods / ATAC-seq data processing |
| ChIPseeker | Annotated the genomic distribution of CUT&Tag peaks with ChIPseeker 1.22.1 after mm10 alignment and MACS2 peak calling. | Methods / Cut&Tag data processing |
| clusterProfiler | Performed Gene Ontology enrichment in the R-loop Cut&Tag analysis after alignment, signal generation, peak calling and peak annotation. | Methods / R-loop Cut&Tag data processing |
| deepTools | Used deepTools3.5.1 bamCoverage for ATAC/CUT&Tag tracks and separate correlation analysis. R-loop CUT&Tag tracks were normalized as reads per million before metaplots; the ATAC pipeline separately applied strand-specificTn5 shifts. | Methods / ATAC-seq data processing |
| DESeq2 | Used DESeq2 1.26.0 to identify differential accessibility in an ATAC-seq peak atlas built around summits extended by 500 bp in each direction. | Methods / ATAC-seq data processing |
| FastQC | Requested FastQC through Trim Galore’s --fastqc option during paired-end mouse RNA-seq preprocessing. The reported version belongs to Trim Galore. | Methods / RNA-seq and analysis |
| HISAT2 | Aligned quality-trimmed paired 150-bp HSPC RNA-seq to mouse mm10 using HISAT2 2.2.1 before GENCODE M25/HTSeq-count 0.13.5 assignment. | Methods / RNA-seq and analysis |
| HOMER | Analysed DNA-binding-factor motifs in differential fetal-hepatocyte ATAC peaks using HOMER 4.11 after the peak atlas was expanded 500 bp on each side of the summit and differential peaks were selected with DESeq2. | Methods / ATAC-seq data processing |
| HTSeq | Used HTSeq-count 0.13.5 with GENCODE mouse vM25 annotation to assign HISAT2-aligned reads to genes. Converted the resulting counts to FPKM and log(FPKM+1) for sample-similarity analysis. | Methods / RNA-seq and analysis |
| Integrative Genomics Viewer (IGV) | Visualized deepTools bamCoverage-normalized ATAC-seq signal in IGV v2.7.0 after mm10 alignment,filtering and strand-specific Tn5 shifts. | Methods / ATAC-seq data processing |
| MACS | Called mouse ATAC peaks with MACS2 2.2.6 after Tn5 offsets using BAM, mouse genome shortcut, no model, shift -100 and extension 200; also used MACS2 2.2.6 for separate CUT&Tag analyses. | Methods / ATAC-seq data processing |
| Picard | Removed duplicate alignments after Bowtie 2 mapping, before deepTools coverage tracks and MACS2 peaks. | Methods / Cut&Tag data processing |
| Spectronaut | Data-independent acquisition proteomic quantification. | Methods / Mass spectrometry analysis |
| Trim Galore | Used TrimGalore 0.6.7 for ATAC-seq adapter removal before BWA. A separate RNA-seq workflow explicitly used quality 20, FastQC, minimum length 20 and stringency 1 before HISAT2 and HTSeq quantification. | Methods / ATAC-seq data processing |

XML SHA-256: `7cfc75f5377145a3602c71ac043dc0370798e2104cb290f87cc20a67bd36e46b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P045: Homo sapiens-specific evolution unveiled by ancient southern African genomes

Nature · 2025-12-03 · [DOI](https://doi.org/10.1038/s41586-025-09811-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872451/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ADMIXTURE | Used unsupervised ADMIXTURE 1.3.0 to estimate ancestry components from pseudohaploidized data for K=2..10, reporting 25 iterations for each K. | Methods / Analysis of pseudohaploidized data |
| BCFtools | Merged per-sample VCFs by chromosome and used annotate with dbSNP 142. Used stats to summarize variants and estimated heterozygosity from heterozygous and total genotype calls. Picard handled genome-build conversion. | Methods / Analysis of complete genomes |
| BWA | The study used bwa aln against hs37d5. SAMtools merged resequenced libraries before PCR duplicate handling. | Methods / Data processing and authentication |
| Picard | Lifted per-chromosome, dbSNP-annotated human variants using LiftoverVcf and the UCSC hg19ToHg38 chain. Removed positions that changed chromosomes. | Methods / Analysis of complete genomes |
| PLINK | Used for genotype quality control; LD-based variant selection. | Methods / Analysis of pseudohaploidized data |
| SAMtools | The authors merged resequenced human libraries before duplicate collapse. A separate Y-chromosome procedure used pileup for haplogroup assignment. | Methods / Data processing and authentication |
| smartpca | Genetic ancestry principal components. | Methods / Analysis of pseudohaploidized data |
| snpAD | Ancient-DNA error-aware genotype calling. | Methods / Analysis of complete genomes |
| SnpEff | Variant consequence annotation. | Methods / Analysis of complete genomes |

XML SHA-256: `7c8702baac1241ce1024443b7ab56c6377a83c2d6469598e3ce05a1d01224609`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P046: 3D epigenome of glial cell types in developing human cortex

Nature · 2026-09-02 · [DOI](https://doi.org/10.1038/s41586-026-10987-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668669/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | The authors merged H3K4me3 anchors, classified regulatory elements by shared or exclusive overlap, linked accessible VISTA elements to genes and filtered variants against accessible regions. | Methods / PLAC-seq library creation and analysis |
| Bismark | Bisulfite sequencing alignment and methylation calling. | Methods / WGBS library creation and analysis |
| Bowtie 2 | Bismark 0.16.2 used Bowtie 2 to map trimmed methylome reads to hg38, with a separate conversion control. | Methods / WGBS library creation and analysis |
| BWA | BWA-MEM aligned raw PLAC-seq reads to hg38 before MAPS contact analysis and alignment-quality filtering. | Methods / PLAC-seq library creation and analysis |
| CellBender | Removed ambient RNA from pooled gel bead-in-emulsions with CellBender 0.3.2 remove-background before downstream oRG scRNA-seq analysis. | Methods / scRNA-seq analysis of oRG |
| Cell Ranger | Used Cell Ranger v9.0.1 multi for cell-barcode calling, read alignment and quality assessment with a custom GRCh38 GENCODE32/Ensembl98 reference containing eGFP. | Methods / scRNA-seq analysis of oRG |
| CIBERSORT | The authors used CIBERSORTx to estimate relative cell fractions in bulk vRG, oRG, OPC and MG libraries. They used matching single-cell RNA data for the reference, B-mode batch correction and 100 permutations. | Methods / Characterizing bulk RNA-seq with scRNA-seq |
| Cytoscape | The authors used cell-type-specific footprint predictions and mapped target genes for each transcription factor. They displayed each factor's network in Cytoscape, restricting the display to differentially expressed genes. | Methods / TOBIAS footprinting analysis and network analysis |
| deepTools | Used deepTools3.5.1 multiBamSummary to summarize reads in a merged peak universe across four ATAC-seq cell types, then clustered samples using Spearman correlations. | Methods / ATAC-seq library creation and analysis |
| DESeq2 | Used DESeq2 for multifactor RNA-seq differential expression accounting for genotype and individual, and regularized-log transformation for clustering. Separately used DiffBind 3.4.11 with DESeq2 for differential accessibility at FDR<0.01. | Methods / RNA-seq library creation and analysis |
| DiffBind | Differential binding or accessibility across peak-count libraries. | Methods / ATAC-seq library creation and analysis |
| edgeR | Count-based differential expression analysis. | Methods / RNA-seq library creation and analysis |
| fastp | Trimmed RNA-seq reads to 100 bp with fastp 0.22.0 before STAR/RSEM. | Methods / RNA-seq library creation and analysis |
| FastQC | Compared raw and trimmed whole-genome bisulfite sequencing reads when checking for end-repair bias in developing human cortex libraries. | Methods / WGBS library creation and analysis |
| Revvity Harmony | Built-in Harmony software on the Opera Phenix Plus identified nuclei and quantified condensed Ki67 puncta in images. | Methods / Immunocytochemistry |
| HOMER | Ran HOMER findMotifsGenome.pl on cell-type-specific cCREs and differentially accessible regions with -size given and otherwise stated defaults, then retained significant-motif TFs with matching-cell-type RPKM greater than 10. | Methods / TF motif enrichment analysis |
| HPRep | Assessed biological-replicate concordance of chromatin-interaction data with HPRep after roughly ten-million-read sample matching. | Methods / PLAC-seq library creation and analysis |
| LDSC | SNP heritability, genetic correlation or functional partitioning. | Methods / LDSC regression |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / RNA-seq library creation and analysis |
| Louvain | Clustered outer radial glial cell profiles with Seurat 5.4.0 after neighbor construction on 30 components, removed low-UMI clusters and repeated clustering. | Methods / scRNA-seq analysis of oRG |
| LS-GKM | Trained a gapped-kmer SVM with LS-GKM gkmtrain and wgkm kernel t=4, held chromosome 2 out for evaluation, retrained and used gkmpredict on all 11-mers for deltaSVM scoring. | Methods / Training the GKM model |
| MACS | Identified cell-type H3K4me3 anchor peaks for the MAPS PLAC-seq pipeline using MACS2 with human genome shortcut, broad mode, disabled local lambda and broad cutoff 0.01 on short-distance interaction reads; merged anchors and evaluated replicates before contact modelling. | Methods / PLAC-seq library creation and analysis |
| MAPS | Called H3K4me3 PLAC-seq interactions with the MAPS pipeline using MACS2-derived anchors, AND/XOR/NOT interaction classes and Poisson-regression modelling. | Methods / PLAC-seq library creation and analysis |
| RSEM | Performed strand-specific RSEM quantification against GENCODE 38 after STAR alignment to hg38. | Methods / RNA-seq library creation and analysis |
| scCODA | Used scCODA for differential cell-composition analysis. | Methods / scRNA-seq analysis of oRG |
| scDblFinder | Single-cell doublet detection. | Methods / scRNA-seq analysis of oRG |
| scDist | Applied scDist 1.1.5 following SCTransform normalization/scaling. | Methods / scRNA-seq analysis of oRG |
| sctransform | Reported SCTransform 0.4.3 normalization/scaling before scDist 1.1.5 differential-state analysis. | Methods / scRNA-seq analysis of oRG |
| Seurat | Used for expression normalization; marker or differential-expression analysis. | Methods / scRNA-seq analysis of oRG |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / RNA-seq library creation and analysis |
| Trim Galore | Trimmed paired WGBS reads using TrimGalore 0.6.6 with Illumina adapter removal, plus 15-base fixed removal from the 5-prime end of read 2 and 3-prime end of read 1; assessed reads with FastQC before and after trimming. | Methods / WGBS library creation and analysis |
| tximport | Imported bulk vRG,oRG,OPC and MG RSEM estimates with tximport for CIBERSORTx cell-composition analysis against a matched single-cell reference. | Methods / Characterizing bulk RNA-seq with scRNA-seq |

XML SHA-256: `06059f0f86607700494cb0b2477f8a9c03605b8c2089576e3b913baac4036be2`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P047: Brain-wide correspondence of neuronal epigenomics and distant projections

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06823-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719087/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ALLCools | Methylome datasets, clustering, integration and differential methylation. | Methods / Mapping and preprocessing |
| BEDTools | BEDTools created 100-kb genome windows. ALLCools counted methylated and total observations per window. | Methods / Mapping and preprocessing |
| cisTarget | Applied recovery-curve cisTarget motif enrichment to cluster hypo-DMRs, normalized motif AUC against the motif collection, and selected motifs with AUC>0.01 and NES>3. | Methods / TF motif enrichment |
| Cluster-Buster | Clustered DNA motif scanning. | Methods / TF motif enrichment |
| Leiden | Jointly clustered integrated methylome, projection and RNA profiles on a 25-neighbor Euclidean graph at resolution 1. | Methods / Integration between snmC-seq, epi-retro-seq and scRNA-seq |
| SCENIC+ | Multiomic regulatory-network tools and motif reference resources. | Methods / TF motif enrichment |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Transfer of cell labels from one dataset to another with weighted k-nearest neighbours |
| Tomtom | Reused the SCENIC+ ensemble motif resource: its authors had clustered 49,504 PWMs from 29 sources into 8,045 clusters using Tomtom distances. The paper then scanned DMRs with Cluster-Buster in SCENIC+. | Methods / TF motif enrichment |
| t-SNE | Visualized integrated principal components from three neuronal epigenomic/transcriptomic datasets; graph construction and Leiden clustering were separate steps. | Methods / Integration between snmC-seq, epi-retro-seq and scRNA-seq |

XML SHA-256: `894cd1e454d83639da755f2847f9dbf66d198fa33e25e2c1903c71a04f8de01e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P048: Evolution of myeloid-mediated immunotherapy resistance in prostate cancer

Nature · 2024-12-04 · [DOI](https://doi.org/10.1038/s41586-024-08290-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779626/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | LSRFortessa X50 acquisition and FACSAria Fusion purification. | Methods / Flow cytometric analysis |
| CellBender | Processed raw human scRNA-seq gene-expression matrices with CellBender 0.1.0 to remove ambient RNA before DoubletDetection and SCANPY analysis. | Methods / Human scRNA-seq analysis |
| Cell Ranger | Processed human scRNA-seq with Cell Ranger v3 against GRCh38 and mouse scRNA-seq with v5 against GRCm38 before separate matrix analysis. | Methods / Human scRNA-seq analysis |
| Harmony | The human scRNA-seq analysis used Scanpy’s Harmony implementation for sample-wise correction, followed by Leiden and UMAP. The mouse analysis repeated the human pipeline through Harmony correction. | Methods / Human scRNA-seq analysis |
| Leiden | Used resolution 1 for myeloid-cell clustering, including Harmony-corrected mouse single-cell data, before annotation and differential expression. | Methods / Mouse scRNA-seq analysis |
| Scanpy | Single-cell expression processing and analysis. | Methods / Human scRNA-seq analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Human scRNA-seq analysis |

XML SHA-256: `4d3d89d8709e715934244d9fae65e42acfeb379072ced500b5a1ed110b8660e6`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P049: Intracellular complement factor H protects neurons during CNS inflammation

Nature · 2026-09-02 · [DOI](https://doi.org/10.1038/s41586-026-10981-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668678/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | FACSAria III sorting of NeuN/RBPMS-positive nuclei for RNA sequencing. | Methods / Human tissue / Nucleus isolation and library preparation |
| AUCell | AUCell scored normalized human retinal ganglion-cell pseudobulks by donor and condition, including four vulnerability groups and 27 subtypes. Modules A–E supplied the signatures. The paper also reports AUCell v1.26 for a distinct mouse neuronal bulk RNA-seq excitotoxicity signature across four culture conditions. | Methods / Human tissue / Analysis of resilient and susceptible RGC subtypes |
| biomaRt | Annotated gene lists with biomaRt2.60.1 in neuronal Cfh-cKO culture RNA-seq analysis. | Methods / Cell culture / RNA-seq analysis of neuronal Cfh-cKO cultures |
| CellBender | Removed ambient RNA and other background from Cell Ranger count matrices with CellBender 0.3.0 using 150 epochs, false-positive rate 0.01 and learning rate 0.0001. | Methods / Human tissue / Data preprocessing and quality control |
| Cell Ranger | Generated sample count matrices with Cell Ranger v7.0.1 against human GRCh38-2020-A, including exonic and intronic reads. | Methods / Human tissue / Data preprocessing and quality control |
| clusterProfiler | Used GSEA of ranked healthy-control cluster markers against top-50 marker sets from three reference retinal datasets for cell annotation. Separately used 4.12.6 for biological-theme enrichment of pseudobulk DEGs and GO analysis of six resilience/susceptibility expression modules. | Methods / Human tissue / Clustering and cell type annotation |
| DESeq2 | Reported DESeq2 1.44 for human retinal pseudobulk comparisons. Additional calls compared resilient/susceptible RGC groups, normalized and regularized-log-transformed five bootstrap populations of 100 nuclei for resilience regression, reanalyzed EAE mouse RNA-seq and analyzed neuronal Cfh-knockout cultures. | Methods / Human tissue / Differential gene expression analysis |
| featureCounts | Counted alignments overlapping annotated mouse gene loci with featureCounts 1.5.1 before differential expression analysis. | Methods / Cell culture / RNA-seq analysis of neuronal Cfh-cKO cultures |
| GSEA | Ranked gene-set enrichment. | Methods / Human tissue / Clustering and cell type annotation |
| Leiden | Initially overclustered nuclei with Seurat FindClusters at 2.5 using neighbors from 50 integrated components for subsequent quality control. | Methods / Human tissue / Data preprocessing and quality control |
| scDblFinder | Single-cell doublet detection. | Methods / Human tissue / Data preprocessing and quality control |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Human tissue / Data preprocessing and quality control |
| STAR | Aligned paired 150-bp neuronal culture RNA-seq reads to mouse mm10 2020A with STAR 2.5.2b default parameters before featureCounts and differential-expression/signature analyses. | Methods / Cell culture / RNA-seq analysis of neuronal Cfh-cKO cultures |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Human tissue / Clustering and cell type annotation |

XML SHA-256: `732746565cfe445be1f1e2f1ce3b459964fc9f5ea28f7147c0b3a26f4f8d18c3`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P050: In vitro production of cat-restricted Toxoplasma pre-sexual stages

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06821-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10781626/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BAMTools | Converted and sorted Bowtie-mapped Toxoplasma ChIP alignments with BAMTools before MACS2 peak calling. | Methods / ChIP coupled with Illumina sequencing / Library preparation, sequencing and data analysis (Arraystar) |
| bcl2fastq | Reported bcl2fastq V3 for demultiplexing multiplexed paired-end ATAC-seq reads before nf-core processing. | Methods / ATAC–seq |
| deepTools | Used computeMatrix reference-point with minThreshold2,10bp bins and averageTypeBins sum for T.gondii ChIP/ATAC gene-centered analysis, followed by profiles/heatmaps and optional k-means. ATAC BAMs were converted with bamCoverage using5bp bins. | Methods / ChIP coupled with Illumina sequencing / Library preparation, sequencing and data analysis (Arraystar) |
| DESeq2 | Used the default DESeq2 analysis in iDEP 0.96 for RNA-seq. A separate ATAC-seq analysis counted peak reads with featureCounts and used DESeq2 with two biological replicates. | Methods / RNA-seq and sequence alignment |
| FastQC | Assessed raw RNA sequencing read quality with FastQC and MultiQC. | Methods / RNA-seq and sequence alignment |
| featureCounts | Counted Toxoplasma gondii ME49 gene-aligned reads with featureCounts after Subread 2.0.1 alignment to ToxoDB release 49. | Methods / RNA-seq and sequence alignment |
| Guppy | Used Guppy high-accuracy basecalling for direct RNA and specified read Q strictly above 7 before long-read alignment. | Methods / Nanopore direct RNA-seq |
| HOMER | Used HOMER annotatePeaks in nf-core analyses to classify Toxoplasma gondii ME49 ChIP-seq and ATAC-seq peak distributions relative to gene features. | Methods / ChIP coupled with Illumina sequencing / Library preparation, sequencing and data analysis (Arraystar) |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / MS-based quantitative analyses of parasite proteomes and AP2 interactomes / Statistical analyses |
| MACS | Called Toxoplasma ChIP-enriched peaks with MACS v2.2 at raw P-value 1e-4 and used generated bedGraph coverage for visualization. A separate nf-core ATAC analysis used broad MACS2 peaks before counts and differential analysis. | Methods / ChIP coupled with Illumina sequencing / Library preparation, sequencing and data analysis (Arraystar) |
| minimap2 | Mapped ONT direct-RNA reads using minimap2 before SAMtools conversion/sorting in the Toxoplasma study. | Methods / Nanopore direct RNA-seq |
| MultiQC | The authors cite FastQC and MultiQC together for assessing raw read quality. | Methods / RNA-seq and sequence alignment |
| nf-core | Reusable sequencing analysis pipelines. | Methods / ChIP coupled with Illumina sequencing / Library preparation, sequencing and data analysis (Arraystar) |
| Picard | Attributed duplicate processing and merged BAMs to Picard within an nf-core workflow. | Methods / ATAC–seq |
| SAMtools | The methods describe conversion of SAM alignments to BAM and sorting, naming 1.4 and 1.4.1 in the same paragraph. | Methods / Nanopore direct RNA-seq |
| Subread suite | Attributed gene-level sequencing counts to featureCounts in the Subread distribution. | Methods / RNA-seq and sequence alignment |
| TPMCalculator | Expression-count and TPM normalization workflow. | Methods / RNA-seq and sequence alignment |
| UCSC bedGraphToBigWig | Sorted MACS2 ChIP-seq pileup bedGraph with sort -k1,1 -k2,2n, then converted it with BedGraphToBigWig for genome-browser visualization and downstream deepTools gene-centred analysis. | Methods / ChIP coupled with Illumina sequencing / Library preparation, sequencing and data analysis (Arraystar) |

XML SHA-256: `2fd4b3123b1b5930fcd5d6e8d5b6bc21edd6f3bcb572a76cbb50e802b77d2cef`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P051: Architecture of the neutrophil compartment

Nature · 2025-12-03 · [DOI](https://doi.org/10.1038/s41586-025-09807-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| RANN | RANN 2.6.2 supplied six nearest neighbors from the x and y coordinates of each spatial spot. The authors excluded distances over 250 units before constructing an undirected graph with igraph. | Methods / Single-cell transcriptomics on human neutrophils / Neighbourhood analysis |
| igraph | The authors used igraph 2.1.4 to connect immediate spatial grid neighbors, 2.1.1 for Louvain on a scran Jaccard graph from human lung cells, and an unspecified igraph edition to represent distance-weighted spatial neighborhoods. | Methods / Single-cell transcriptomics on human neutrophils / Analyses of PDAC and myocardial infarction (MI) models |
| msigdbr | The authors retrieved human Hallmark and C8 gene sets with msigdbr 7.5.1, selecting adult lung cell-type signatures and excluding fetal profiles before AUCell scoring. | Methods / Single-cell transcriptomics on human neutrophils / Spatial analysis of human lung specimens using Visium HD |
| BSgenome | BSgenome.Mmusculus.UCSC.mm10 supplied the reference for peak motif annotation and the chromVAR calculation of per-cell transcription-factor activity. | Methods / Data processing / Motif enrichment analysis |
| StarDist | Invoked H&E and fluorescence StarDist models through bin2cell with 0.1 probability and NMS thresholds. A separate ImageJ plugin segmented DAPI in multiplexed imaging. | Methods / Single-cell transcriptomics on human neutrophils / Spatial analysis of human lung specimens using Visium HD |
| bin2cell | Reconstructed Visium HD lung cells with bin2cell 0.3.2. The study destriped the counts, expanded H&E nuclei by volume ratio, recovered additional cells from a smoothed expression image, then combined bins by joint label. | Methods / Single-cell transcriptomics on human neutrophils / Spatial analysis of human lung specimens using Visium HD |
| Loupe Browser | Removed off-tissue spots before mouse mapping and manually selected human lung HD areas. Passed the exported registration JSON to Space Ranger 3.1.1. | Methods / Single-cell transcriptomics on human neutrophils / Spatial analysis of human lung specimens using Visium HD |
| AUCell | AUCell 1.28.0 ranked gene expression per cell with AUCell_buildRankings and calculated AUC with AUCell_calcAUC. Signatures came from human MSigDB Hallmark sets and adult lung C8 cell-type signatures. The study averaged the scores by cluster with scuttle for visualization. | Methods / Single-cell transcriptomics on human neutrophils / Spatial analysis of human lung specimens using Visium HD |
| bcl2fastq | Reported bcl2fastq 2.20.0.422 for producing sample FASTQ files in a preprocessing description that also names CASAVA and RTA. | Methods / Bulk RNA sequencing of mice and human-derived neutrophils |
| BCLConvert | Generated per-sample FASTQs for pooled mouse neutrophil whole-transcriptome and sample-tag libraries sequenced together on a NextSeq 2000 P2 flow cell (60 and 42 template cycles). | Methods / Single-cell transcriptomics on mouse neutrophils / scRNA-seq of sorted tissue neutrophils |
| chromVAR | Used chromVAR1.28.0 with the BSgenome.Mmusculus.UCSC.mm10 reference to calculate per-cell motif activity scores described as inferred transcription-factor activity from chromatin accessibility. | Methods / Data processing / Transcription factor activity |
| Cutadapt | Processed mouse and human-derived neutrophil RNA-seq reads with Cutadapt 4.9. The authors report Illumina adapter removal, a mismatch allowance of one per ten bases, five-base overlap and 30-base minimum read length before FastQC and RSEM. | Methods / Bulk RNA sequencing of mice and human-derived neutrophils |
| DESeq2 | Used DESeq2 1.30.1 with a likelihood-ratio test to find genes changing across experimental conditions in bulk neutrophil RNA-seq. Pairwise comparisons in the same analysis used limma/edgeR separately. | Methods / Bulk RNA sequencing of mice and human-derived neutrophils |
| edgeR | Count-based differential expression analysis. | Methods / Bulk RNA sequencing of mice and human-derived neutrophils |
| FastQC | Checked processed neutrophil RNA-seq reads after adapter removal and before mouse or human expression quantification. | Methods / Bulk RNA sequencing of mice and human-derived neutrophils |
| GenomicRanges | Genomic-range containers and overlap operations in R. | Methods / Data processing / Merging of the datasets and peak calling |
| GSEA | Ranked gene-set enrichment. | Methods / Single-cell transcriptomics on mouse neutrophils / Signature projection |
| Leiden | Used several resolutions to select functional hubs, sample-specific resolutions of 0.2–0.6 for neutrophil annotation, and 0.5 for spatial analyses integrated with histology and deconvolution. | Methods / Single-cell transcriptomics on human neutrophils / Clustering and annotation |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / Bulk RNA sequencing of mice and human-derived neutrophils |
| Louvain | Partitioned a scran Jaccard shared-neighbor PCA graph for human lung HD data with R igraph 2.1.1 cluster_louvain at several resolutions. | Methods / Single-cell transcriptomics on human neutrophils / Spatial analysis of human lung specimens using Visium HD |
| MACS | Called MACS2 2.2.9.1 peaks through Signac 1.14.0 CallPeaks separately for annotated hubs, retaining cells with prediction score at least 0.7 and excluding blacklist/nonstandard-chromosome peaks. | Methods / Data processing / Merging of the datasets and peak calling |
| Monocle | Applied the Monocle3 pipeline with Batchelor 1.20.0 integration, Monocle3 1.3.7 dimensional reduction/clustering and pseudotime; a separate Wilcoxon test compared immature control and Tgfbr2-mutant cells. | Methods / Single-cell transcriptomics on mouse neutrophils / Velocyto analysis |
| RSEM | Quantified expression with RSEM 1.3.1 using stated default options against GRCm38 or GRCh38, depending on the analysis. | Methods / Bulk RNA sequencing of mice and human-derived neutrophils |
| SAMtools | The adapted preprocessing removed antibody alignments and renamed the UMI tag from MA to UB before running velocyto. | Methods / Single-cell transcriptomics on mouse neutrophils / Velocyto analysis |
| scater | The authors ran scater runPCA on variable genes from quality-filtered lung SingleCellExperiment objects and kept 15 PCs after inspecting the elbow plot. They then used scater runUMAP. Upstream scran selected genes with patient blocking and FDR 0.05. | Methods / Single-cell transcriptomics on human neutrophils / Spatial analysis of human lung specimens using Visium HD |
| scran | Single-cell normalization and variance modelling. | Methods / Single-cell transcriptomics on human neutrophils / Spatial analysis of human lung specimens using Visium HD |
| sctransform | Used Seurat 5.1 SCTransform for spatial PDAC and myocardial-infarction profiles, followed by a top-ten-percent variable-gene choice, scaling, 20-PC analysis and Leiden clustering. | Methods / Single-cell transcriptomics on human neutrophils / Analyses of PDAC and myocardial infarction (MI) models |
| scVelo | RNA velocity analysis. | Methods / Single-cell transcriptomics on mouse neutrophils / Velocyto analysis |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Single-cell transcriptomics on mouse neutrophils / Construction of NeuMap and projection of external data |
| Signac | Used Signac 1.14.0 with Seurat for multiome QC and ATAC annotations. Quantified a common peak set with FeatureMatrix, called group-specific peaks with MACS2 2.2.9.1, then applied RunTFIDF, FindTopFeatures with count cutoff 5, and RunSVD. | Methods / Data processing / Initial quality control and cell filtering |
| SingleR | Reference-based cell annotation. | Methods / Single-cell transcriptomics on mouse neutrophils / Construction of NeuMap and projection of external data |
| Space Ranger | Generated a filtered mm10 expression matrix for mouse samples with 1.3.0. For human lung HD data, supplied GRCh38-2020-A, the human v2 probe set, Loupe registration JSON, H&E and CytAssist images to count 3.1.1. | Methods / Single-cell transcriptomics on human neutrophils / Spatial analysis of human lung specimens using Visium HD |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / In vitro mouse neutrophil culture and analysis |
| velocyto | Spliced/unspliced counting and RNA velocity. | Methods / Single-cell transcriptomics on mouse neutrophils / Velocyto analysis |

XML SHA-256: `9182a4004117036e7be71b48cabb34755f397746ef0fe821dfad01f64fa2c129`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P052: Creating bottom-up RNA transfer vehicles from synthetic protein assemblies

Nature · 2026-09-02 · [DOI](https://doi.org/10.1038/s41586-026-10952-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668671/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | Living-single-cell fluorescence analysis jointly assigned with FlowJo after FACSAria III measurements. | Methods / Validation of STV-mediated transfer of EGFP mRNA by flow cytometry |
| AlphaFold | The synthetic assembly study reports AlphaFold3 server predictions and uses AlphaFold2 predictions in a separate comparison. It also attributes other comparative predictions to ESMFold. | Article body |
| DESeq2 | Reported Azenta RNA-seq differential-expression analysis using DESeq2 after aligning STV-C8 RNA reads to the human transcriptome with STAR. | Methods / Characterization of STV-C8 RNA content |
| g:Profiler | Functional gene-set enrichment. | Methods / RNA and protein gene set enrichment analysis |
| MAFFT | Used the MAFFT add tool to align structure-mined membrane-binding domain proteins to residues visible in the R. norvegicus PHPLCδ X-ray reference 1MAI; reported auto strategy, BLOSUM62, gap opening 1.53 and offset 0.0. | Methods / Sequence and structural alignments of the structure-mined membrane-binding domains |
| MaxQuant | Mass-spectrometry proteomic identification and quantification. | Methods / Characterization of STV-C8 protein content |
| PyMOL | Aligned extracted predicted membrane-binding-domain structures to the rat PHPLCdelta crystal structure PDB1MAI and calculated RMSD with the PyMOL super alignment tool. | Methods / Sequence and structural alignments of the structure-mined membrane-binding domains |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Characterization of STV-C8 RNA content |

XML SHA-256: `6ef0e991748f47a416f8324e742a7c81bbfc2c42bdbefaf6a6ebfc61ebcf5392`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P053: Conserved and divergent gene regulatory programs of the mammalian neocortex

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06819-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719095/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ALLCools | Methylome datasets, clustering, integration and differential methylation. | Methods / Methylome clustering |
| BEDTools | The authors intersected orthologous intervals with human elements to define conservation and used multicov to count reads at peaks and nearby 4-kb windows. | Methods / Droplet paired-tag / Identification of human level 1 (tissue conserved) and level 2 (cell type conserved) CREs |
| Bismark | Bisulfite sequencing alignment and methylation calling. | Methods / Data preprocessing / Mapping and quality control of snm3C-seq data |
| Bowtie 2 | Bismark 0.20 used Bowtie 2 during one-pass snmC and two-pass snm3C mapping in four mammalian species. | Methods / Data preprocessing / Mapping and quality control of snm3C-seq data |
| Cell Ranger | Used cellranger-arc for multiome processing and sense intronic/exonic RNA UMI matrices. Separately, paired-tag libraries used ARC v2.0.0 mkfastq, ATAC v2.0.0 for DNA and GEX v6.1.2 for RNA, followed by manual barcode pairing. | Methods / 10x multiome sequence data processing and clustering |
| cemba-data / YAP | Single-cell methylome and chromatin-contact read mapping workflow. | Methods / Data preprocessing / Mapping and quality control of snm3C-seq data |
| cooltools | Chromosome conformation analysis. | Methods / Domain boundary analysis |
| Cutadapt | The cemba-data preprocessing workflow used Cutadapt 2.10 to demultiplex FASTQ reads into individual cells before read QC, mapping, methylome profiles and chromatin contact calling. | Methods / Data preprocessing / Mapping and quality control of snm3C-seq data |
| DoubletFinder | Single-cell doublet detection. | Methods / 10x multiome sequence data processing and clustering |
| edgeR | Count-based differential expression analysis. | Methods / Droplet paired-tag / GO enrichment analysis |
| Enrichr | Gene-set enrichment. | Methods / Droplet paired-tag / GO enrichment analysis |
| FIMO | Used FIMO 5.5.3 with JASPAR CORE vertebrate motifs to scan hg38 sequences of cCREs and differentially methylated regions. Averaged conservation, divergence or PhastCons scores at motif occurrences and used TFClass annotations. Later averaged motif PhastCons within each peak and weighted peak conservation by cell-type peak activity. | Methods / TF motif scanning |
| gseapy | Used the GSEApy Enrichr module with GO biological process2021 and analysis-specific backgrounds: expressed genes, genes with ABC enhancers, genes tested for cell-type differential expression, or tested genes with an ABC link. | Methods / Droplet paired-tag / GO enrichment analysis |
| Harmony | Harmony corrected donor effects in PCs from SCTransformed data. The first 20 PCs supplied a nearest-neighbour graph for Louvain clustering. | Methods / 10x multiome sequence data processing and clustering |
| HOMER | Used HOMER annotatePeaks.pl with hg38 to annotate transposable-element association and TSS proximity for human DMRs, peaks, loops and boundaries, and repeated TE annotation for mouse ATAC peaks with mm10. | Methods / Droplet paired-tag / Annotation of TEs and TSS proximity |
| LDSC | Used for annotation-stratified genetic enrichment. | Methods / GWAS variant enrichment |
| Louvain | Clustered multiome profiles after donor correction on SCTransformed PCs, using the first 20 PCs for graph construction before subclass annotation. | Methods / 10x multiome sequence data processing and clustering |
| MACS | Called cross-species pseudobulk ATAC peaks with MACS2, reporting BAMPE, shift -75, extension 150, q-value 0.1, bedGraph/SPMR and summits. Extended summits to 500 bases, applied score-per-million at least 2 and excluded blacklist/low-mappability regions before comparative analysis. | Methods / ATAC–seq peak calling and filtering |
| Picard | Listed Picard alongside SAMtools for alignment-file processing and quality control in the cross-species methylome pipeline. | Methods / Data preprocessing / Mapping and quality control of snm3C-seq data |
| SAMtools | The methylome workflow names SAMtools and Picard together for processing and QC of aligned BAM files. | Methods / Data preprocessing / Mapping and quality control of snm3C-seq data |
| scHiCluster | Single-cell chromosome-conformation imputation and analysis. | Methods / Cell- and cluster-level 3D genome analysis / Generating the chromatin contact matrix and imputation |
| sctransform | Used Seurat 4 SCTransform with 3000 highly variable genes; DoubletFinder removed the top ten percent per sample and Harmony/orthologue/RPCA integration followed. | Methods / 10x multiome sequence data processing and clustering |
| Seurat | Used for cell clustering. | Methods / 10x multiome sequence data processing and clustering |
| t-SNE | Used openTSNE to visualize principal components from selected cluster-enriched methylome features, alongside a UMAP view. | Methods / Methylome clustering |
| UCSC liftOver | Mapped human ATAC peaks and DMRs across species with minMatch0.5, and longer10-kb loop anchors/boundaries with minMatch0.3. ATAC targets had to be at most1kb and map back to the same original peak identity. | Methods / Droplet paired-tag / Identification of orthologous sequence elements across species (level 0) |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / 10x multiome sequence data processing and clustering |

XML SHA-256: `09ff276fa0ecc0e114a8e0f9af929fbb974a3124b01ef8ef205ed117198b41fe`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P054: The Microflora Danica atlas of Danish environmental microbiomes

Nature · 2025-12-03 · [DOI](https://doi.org/10.1038/s41586-025-09794-2) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| bcl2fastq | Demultiplexed Illumina libraries with bcl2fastq2 2.20.0 before processing the resulting reads with fastp. | Methods / Short-read metagenomic library preparation, sequencing and processing |
| Cutadapt | After PacBio barcode processing with Lima, Cutadapt 3.4 oriented community rRNA operon reads, removed primers and filtered by length. The authors also used it in scripts that trimmed bacterial and eukaryotic marker-gene fragments before community profiling. | Methods / Bacterial and eukaryotic rRNA gene operon library preparation, sequencing and processing |
| DIAMOND | Searched predicted proteins against curated NarG/NxrA and AmoA/PmoA protein sets using DIAMOND2.1.8 with a reported score cutoff of100, before alignment-score-ratio selection of true-positive sequences and construction of GraftM search packages. | Methods / Gene-centric investigation of short-read metagenomes |
| fastp | Preprocessed paired-end short-read metagenomes with fastp 0.23.2, including PE adapter detection, overlap correction, right-side quality cutting, quality/length filtering and deduplication. | Methods / Short-read metagenomic library preparation, sequencing and processing |
| Guppy | Used super-accurate Guppy 5.0.11 for GridION amplicon reads. A separate UMI consensus workflow produced the downstream consensus sequences. | Methods / Nearly full-length bacterial 16S rRNA gene amplicon library preparation, sequencing and processing |
| IQ-TREE | Used 2.2.0.3 for protein phylogenies with 1,000 ultrafast replicates and ModelFinder-selected LG+R6, LG+F+R10 or LG+F+R8, plus WAG+R for archaeal AmoA. Separately used 2.4.0 with GTR+F+I+R10 on 591 amoA nucleotide sites, and 2.1.2 with WAG+G and 1,000 ultrafast replicates on concatenated GTDB marker proteins. | Methods / Gene-centric investigation of short-read metagenomes |
| MAFFT | Used 7.490 to align NxrA/NarG and AmoA protein sequences before trimAl filtering and IQ-TREE trees. The additional phylogenomic paragraph also uses 7.490 for Nitrobacter-like cytoplasmic NxrA sequences and defined outgroups. | Methods / Gene-centric investigation of short-read metagenomes |
| MetaBAT2 | Metagenomic assembly binning and read-depth processing. | Methods / Metagenomic assembly and binning |
| minimap2 | Mapped selected metagenomic short reads to assemblies using minimap2 2.24 -ax sr, followed by SAMtools 1.16.1 view -Sb -F 2308 and sorting. | Methods / Metagenomic assembly and binning |
| SAMtools | One workflow filtered flags and sorted short-read alignments. A second selected alignments by mapping quality and CIGAR-based query length. | Methods / Metagenomic assembly and binning |
| SingleM | Metagenomic microbial community marker profiling. | Methods / Metagenomic assembly and binning |

XML SHA-256: `36f1b5bf78bf819751b8224a4d682ab83afc0e2e87a1f6a821a53d0a531e80b2`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P055: The molecular cytoarchitecture of the adult mouse brain

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06818-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719111/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| igraph | igraph 1.2.7 represented genes and regional cell types as separate vertex sets. The authors pruned edges with weight below 1.3 and selected core genes with unweighted degree greater than 18. | Methods / Brain preparation / Analyses of activity-dependent gene expression / ARG network |
| CellBender | Used the reported CellBender v.3-alpha during brain-wide snRNA-seq preprocessing after intron-inclusive Cell Ranger alignment, described as removing cells contaminated with ambient RNA. | Methods / Brain preparation / Construction of the brain-wide snRNA-seq dataset / snRNA-seq reads pre-processing |
| Cell Ranger | Demultiplexed and aligned brain-wide snRNA-seq against GRCm39.103 using CellRanger v5.0.1 with an additional include-introns setting. | Methods / Brain preparation / Construction of the brain-wide snRNA-seq dataset / snRNA-seq reads pre-processing |
| Enrichr | Gene-set enrichment. | Methods / Brain preparation / Analyses of activity-dependent gene expression / Transcription factor enrichment |
| fgsea | Tested curated transcription-factor target sets using genes ranked by average Fos correlation in excitatory cells relative to inhibitory background, reversing the inhibitory ranking. Restricted sets to 15–500 genes and used positive one-tailed tests with FDR correction. | Methods / Brain preparation / Analyses of activity-dependent gene expression / Transcription factor enrichment |
| GSEA | Ranked gene-set enrichment. | Methods / Brain preparation / Analyses of activity-dependent gene expression / Transcription factor enrichment |
| Hail | Used Hail Batch with GNU Parallel for large-scale cloud parallelization of the modified RCTD cell-type mapping workflow, reaching thousands of cores. | Methods / Brain preparation / Cell type mapping into the Slide-seq dataset with RCTD / Changes to RCTD for parallelizable throughput |
| Leiden | Warm-started a Constant Potts Model resolution sweep on shared-neighbor graphs during recursive clustering of mouse brain nuclei. Also clustered a separate quality-control network. | Methods / Brain preparation / Clustering of snRNA-seq data / Leiden clustering |
| MAGMA | Used MAGMA1.10 with a10kb annotation window and GRCh37/1000Genomes to produce gene z-scores, then selected top1000 genes for scDRS after human-to-mouse orthologue conversion; reused precomputed scores for many traits. | Methods / Brain preparation / Heritability enrichment with scDRS |
| RCTD | The authors matched regional snRNA-seq reference clusters to Slide-seq beads in doublet models. They changed the optimizer to OSQP, rewrote computational loops in Rcpp, added ridge-based candidate selection, and changed how candidate pairs and assignment confidence were evaluated. They used regional references and gene sets for the large atlas. | Methods / Brain preparation / Cell type mapping into the Slide-seq dataset with RCTD |
| Scanpy | Used for exploratory representation. | Methods / Brain preparation / Clustering of snRNA-seq data / Visualization of clusters |
| scDRS | Used scDRS1.0.2 with reported default settings to investigate GWAS-trait enrichment in snRNA-seq cell types, computing cell-level disease associations against control-gene-score distributions. | Methods / Brain preparation / Heritability enrichment with scDRS |
| Seurat | Used for cell clustering. | Methods / Brain preparation / Clustering of snRNA-seq data / Quality control of clusters |
| t-SNE | Visualized 250 principal components of cluster-subsampled nuclei using openTSNE 1.0.0, perplexity 350 and exaggeration four. | Methods / Brain preparation / Clustering of snRNA-seq data / Visualization of clusters |

XML SHA-256: `d8fcd4d6b75d84050aeb06ece62bd18c715d5a71b2e5cd291bb5e75afcd05fa6`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P056: Decay of driver mutations shapes the landscape of intestinal transformation

Nature · 2025-12-03 · [DOI](https://doi.org/10.1038/s41586-025-09762-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12804087/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| bcl2fastq | Converted NovaSeq 6000 raw sequencing data to FASTQ using the two reported bcl2fastq versions 2.19.1.403 and 2.20.0.422 within the HOLMES workflow. | Methods / INCISE adenoma tissue processing and DNA sequencing |
| biobambam2 | Used biobambam2v2.0.79 for adapter clipping and PCR-duplicate marking in hybrid-capture tumor/normal sequencing. | Methods / Hybridization capture panel sequencing |
| BWA | The authors used BWA for mouse capture, GRCm39 amplicon and shallow mm10 genome data. They separately report 0.7.15 for INCISE human adenoma sequencing. QDNAseq used the shallow genome alignments for copy-number analysis. | Methods / Hybridization capture panel sequencing |
| dndscv | Identified genes under positive or negative selection using a supplied mm10_Ens96_dNdScv.rda reference, with both per-gene-per-sample and coding-per-sample mutation limits set to Inf. | Methods / Identification of driver genes |
| UCSC liftOver | Mapped capture-bait coordinates to mouse GRCm38 before assessing target-gene coverage and downstream tumor/normal variant analysis. | Methods / Hybridization capture panel sequencing |
| Ensembl VEP | Variant consequence annotation. | Methods / Hybridization capture sequencing variant calling and filtering |

XML SHA-256: `43adc653ca98d1d5fb7e866c3e0a89012be1b89f976d820602daa093783ac737`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P057: Structure and operating principles of a monkeypox virus replisome

Nature · 2026-09-02 · [DOI](https://doi.org/10.1038/s41586-026-10937-2) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645618/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | The virology study explicitly reports using AlphaFold 3. The article and figure captions use the abbreviation AF3. | Article body |
| ChimeraX | Named UCSF Chimera X alongside PyMOL for preparation of structure figures. | Methods / Model building, refinement and figure generation |
| PyMOL | Generated replisome structural figures with PyMOL v2.5.4 alongside UCSF ChimeraX. | Methods / Model building, refinement and figure generation |

XML SHA-256: `675976b3e545a787dc4b1e4fc4680056a08534b9a45ab494b7fa826dc26bac6a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P058: A transcriptomic taxonomy of mouse brain-wide spinal projecting neurons

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06817-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719099/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AUCell | The study used SCENIC’s aucell step to score motif-pruned transcription-factor regulons in individual PONS- and MED-enriched spinal-projecting neurons, starting from a merged Seurat count matrix. It averaged and scaled regulon activity within clusters for visualization. | Methods / snRNA-seq / SCENIC |
| CellBender | Removed ambient RNA from each snRNA-seq sample with CellBender 0.2.1 remove-background using reported default parameters, before merging and downstream Seurat processing. | Methods / snRNA-seq / snRNA-seq preprocessing, quality control and removal of second-order nuclei |
| Cell Ranger | Aligned snRNA-seq to mm10-2020-A with CellRanger v6.1.2. Built separate GFP or mScarlet custom references with v5.0.1 mkref and used v6.1.2 in the reported 10x cloud workflow to detect reporter transcripts. | Methods / snRNA-seq / cDNA amplification and library construction |
| cisTarget | Used SCENIC grn, ctx with nes_threshold2.5 and min_genes10, then aucell for SPN regulon activity; downloaded mouse TF resources and the v9 mouse motif-annotation collection from cisTarget resources. | Methods / snRNA-seq / SCENIC |
| Enrichr | Gene-set enrichment. | Methods / snRNA-seq / Differential expression and Gene Ontology analysis |
| Louvain | Used Seurat FindClusters at 0.5, 1, 2 and 3 for nucleus quality control and ROI-level typing. | Methods / snRNA-seq / snRNA-seq preprocessing, quality control and removal of second-order nuclei |
| SCENIC | Single-cell regulatory network inference. | Methods / snRNA-seq / SCENIC |
| sctransform | Applied SCTransform separately to 10x and SSv4 profiles, using 25 versus 30 principal components and an SCT integration workflow with 3000 anchors. | Methods / snRNA-seq / Joint clustering of 10x and SSv4 datasets |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / snRNA-seq / snRNA-seq preprocessing, quality control and removal of second-order nuclei |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / snRNA-seq / cDNA amplification and library construction |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / snRNA-seq / snRNA-seq preprocessing, quality control and removal of second-order nuclei |

XML SHA-256: `75c2262af9c034eff4f733e4f60dd326625ff33c95cd402bd80b7bcf9f8f0608`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P059: A high-resolution transcriptomic and spatial atlas of cell types in the whole mouse brain

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06812-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719114/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | FACSAria II live-cell/neuron single-cell sorting with a 130-micrometer nozzle. | Methods / scRNA-seq / Single-cell isolation |
| Cell Ranger | Aligned scRNA-seq to M21/GRCm38.p6 using CellRanger v6.1.1 and processed separate 10x Multiome libraries with ARC v2.0 using GRCm38 v98 FASTA and GENCODE M23 GTF references. | Methods / scRNA-seq / Sequencing data processing and QC |
| DoubletFinder | Single-cell doublet detection. | Methods / scRNA-seq / Sequencing data processing and QC |
| Leiden | Used Jaccard-weighted shared neighborhoods to cluster and integrate RNA datasets, then derived a hierarchy with transcription-factor markers at several resolutions. | Methods / scRNA-seq / Joint clustering 10xv2 and 10xv3 datasets |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / scRNA-seq / Differential gene expression analysis |
| scVI | Explored nonlinear scVI/scANVI models on downsampled data with substantially enlarged neural networks while investigating performance on a large complex dataset. | Methods / scRNA-seq / Imputation |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / scRNA-seq / Imputation |
| WGCNA | Weighted coexpression networks and modules. | Methods / scRNA-seq / Defining transcription factor co-expression gene modules |

XML SHA-256: `48771a4387270374add8ea5c2127306e44260dc2dc2d82b0ceb358a060ca1b94`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P060: Molecularly defined and spatially resolved cell atlas of the whole mouse brain

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06808-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719103/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ALLCools | Methylome datasets, clustering, integration and differential methylation. | Methods / Integration of MERFISH data with scRNA-seq data |
| CellChat | Used CellChat ligand-receptor database entries for subclass-level analysis after restricting transferred labels to confidence above0.8; calculated a custom communication score on imputed expression. | Methods / Ligand–receptor analysis and analysis of other genes upregulating in interacting cell pairs |
| Leiden | Clustered cells by normalized local vectors of subclass composition to identify spatial modules, then curated boundaries manually. | Methods / Spatial module analysis |
| Scanpy | Used for expression normalization. | Methods / Integration of MERFISH data with scRNA-seq data |
| Scrublet | Applied Scrublet to MERFISH profiles after volume correction and normalization to 250, using a score cutoff greater than 0.25 and removing about four percent. | Methods / Preprocessing of MERFISH data |

XML SHA-256: `4755512c20301eedc928e213114e8280d3d6b216d1dcd7a6c1bb830aa4c4ade6`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P061: Single-cell DNA methylome and 3D multi-omic atlas of the adult mouse brain

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06805-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719113/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ALLCools | Merged ALLC profiles, built BaseDS tensors and called differential methylation. | Methods / Cluster-level DNA methylome analysis |
| BEDTools | The study merged overlapping or bookended differentially methylated regions using merge -d 0 before downstream analysis. | Methods / Cluster-level DNA methylome analysis |
| Bismark | Mapped bisulfite reads in single-cell methylome/chromatin-contact workflows. | Methods / Mapping and primary QC |
| Bowtie 2 | Used Bowtie 2 within Bismark 0.20 for one-pass snmC and two-pass snm3C mapping in single-cell mouse brain data. | Methods / Mapping and primary QC |
| cemba-data / YAP | Ran the YAP single-cell methylome/chromatin-contact mapping pipeline. | Methods / Mapping and primary QC |
| cisTarget | Ran cisTarget separately on positively and negatively correlated DMR sets for each TF, selected motifs at NES>3, and used leading-edge analysis to assign motif occurrence from Cluster-Buster scores. | Methods / GRN analysis / DMR motif scan and TF motif enrichment analysis |
| Cluster-Buster | Scanned grouped motif PWMs over DMRs with hidden Markov models. | Methods / GRN analysis / DMR motif scan and TF motif enrichment analysis |
| Cutadapt | Demultiplexed single-cell FASTQ reads before mapping. | Methods / Mapping and primary QC |
| deepTools | Used deepTools3.5.1 to profile chromosome-domain boundary probabilities at transcripts over±2Mb with25kb bins. | Methods / Cell and cluster-level chromatin conformation analysis / Domain boundary probability and transcript body mC fraction correlation |
| Enrichr | Tested GO enrichment for genes overlapping selected chromatin bins. | Methods / Cell and cluster-level chromatin conformation analysis / Compartment score and mC fraction correlation |
| kallisto | Quantified SMART-seq at isoform level with kallisto using the same GTF-backed transcript models as the transcriptome/methylome analysis,then calculated cell-group TPM and exon PSI from transcript counts. | Methods / Intragenic epigenetic and transcriptomic isoform analysis / Integration and isoform quantification of the SMART-seq dataset |
| Leiden | Used Leiden during methylome clustering and partitioned a weighted overlap/confusion graph at resolution 1 to group RNA and methylome clusters together. | Methods / Atlas-level data integration and cluster annotation / Integration between snmC-seq and scRNA-seq or SMART-seq datasets |
| Picard | Used Picard with SAMtools for BAM processing and QC before methylome profile generation and chromatin contact calling. | Methods / Mapping and primary QC |
| qnorm | Used qnorm0.8.0 to quantile-normalize transcript-body methylation fractions and25kb boundary probabilities along cell subclasses before differential/Pearson analyses. | Methods / Cell and cluster-level chromatin conformation analysis / Domain boundary probability and transcript body mC fraction correlation |
| SAMtools | The single-cell methylome workflow paired SAMtools 1.9 with Picard for BAM processing and quality control. | Methods / Mapping and primary QC |
| Scanpy | Supported iterative Leiden clustering at reported low resolutions. | Methods / Methylome clustering analysis / Methylome clustering |
| SCENIC+ | Supplied motif PWMs and a bundled motif-scanning implementation. | Methods / GRN analysis / DMR motif scan and TF motif enrichment analysis |
| scHiCluster | Imputed contact matrices using convolution and random-walk restart. | Methods / Cell and cluster-level chromatin conformation analysis / Generation of the chromatin contact matrix and imputation |
| Seurat | Adapted anchor finding/scoring for methylome–transcriptome integration. | Methods / Atlas-level data integration and cluster annotation / Integration of methylome and transcriptome profiles |
| SkyPilot | Provisioned cloud analysis environments for large tensor workflows. | Methods / Analysis infrastructures |
| Snakemake | Orchestrated the large-scale analysis workflows. | Methods / Analysis infrastructures |
| STAR | Produced gene-level counts for SMART-seq cross-modality integration. | Methods / Intragenic epigenetic and transcriptomic isoform analysis / Integration and isoform quantification of the SMART-seq dataset |
| Tomtom | Reused SCENIC+ motif clusters created by the SCENIC+ authors from 49,504 PWMs and 29 sources, producing 8,045 clusters based on Tomtom distances. Scanned DMRs separately with Cluster-Buster. | Methods / GRN analysis / DMR motif scan and TF motif enrichment analysis |

XML SHA-256: `f95adca75114b3a845747d11afb578d29e9272a860b2b5161493c841a0f19107`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P062: Aberrant excitatory neuronal ERBB4 promotes Alzheimer’s disease pathology

Nature · 2026-08-26 · [DOI](https://doi.org/10.1038/s41586-026-10964-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668712/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Cell Ranger | Used Cell Ranger v8.0.1 mkfastq to demultiplex BCL files, count against mm10-2020-A for barcode/UMI expression processing and reported clustering/differential expression, then aggr for multiple sequencing runs. | Methods / snRNA-seq analysis |
| GSEA | Ranked gene-set enrichment. | Methods / snRNA-seq analysis |
| gseapy | Reported GSEA through GSEApy1.1.8 after single-cell integration and differential-expression processing, referring to the general package tutorial. | Methods / snRNA-seq analysis |
| Leiden | Used Scanpy Leiden and UMAP defaults to cluster and visualize nuclei after fitting the study representation. | Methods / snRNA-seq analysis |
| MAGIC | Used MAGIC-imputed counts to visualize violin plots in the single-cell workflow. | Methods / snRNA-seq analysis |
| PyWGCNA | Used PyWGCNA for coexpression-network analysis in the single-cell workflow. | Methods / snRNA-seq analysis |
| Scanpy | Single-cell expression processing and analysis. | Methods / Python packages for data analysis |
| Scrublet | Called doublets using scanpy.pp.scrublet with defaults in Scanpy 1.10.4; later Pearson residuals and SysVI analyses were separate. | Methods / snRNA-seq analysis |
| scVI | Reported scvi-tools 1.3.0 and applied SysVI to Pearson-normalized expression and about 3000 highly variable genes, using 100-200 epochs for all-cell integrations and 5-30 epochs for individual cell types selected by reconstruction-loss behavior. | Methods / Python packages for data analysis |
| SysVI | Used SysVI on Pearson-normalized highly variable genes, with 100-200 training epochs for total clusters and 5-30 for individual cell types. | Methods / snRNA-seq analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / snRNA-seq analysis |
| WGCNA | Weighted coexpression networks and modules. | Methods / snRNA-seq analysis |

XML SHA-256: `bcbebc68b9d568732820eb94dd23b42e575f6d5d037d28d9eabf64e4ad83d61f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P063: CD8+ T cell stemness precedes post-intervention control of HIV viraemia

Nature · 2025-12-01 · [DOI](https://doi.org/10.1038/s41586-025-09932-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872466/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | FACSymphony A5 acquisition for phenotypic and peptide-HLA tetramer cytometry. | Methods / Phenotypic cytometry |
| AUCell | The study used AUCell on host single-cell expression to quantify metabolic, immune-response and follicular CD8 T-cell signatures. It used bubble or violin plots to compare signatures across clusters; Fig. 4k presents the follicular signature. | Methods / Single-cell multiomics |
| bcl2fastq | Reported bcl2fastq upstream of Cell Ranger multi processing for GEX, antibody-capture and VDJ libraries. | Methods / Single-cell multiomics |
| Cell Ranger | Used Cell Ranger multi v9.0.0 with GEX GRCh38-2020-A and VDJ GRCh38-alts-ensembl-5.0.0 references for GEX, antibody capture and TCR libraries; surface/hashtag barcodes were Antibody Capture features. | Methods / Single-cell multiomics |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Single-cell multiomics |

XML SHA-256: `ec0dcdc2560ab96a668871d969a4d02fc07a641b5d6b9bf9116358f9ed1b5e51`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P064: Evolution of neuronal cell classes and types in the vertebrate retina

Nature · 2023-12-13 · [DOI](https://doi.org/10.1038/s41586-023-06638-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10719112/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | Sorting NEUN/CHX10-positive nuclei for downstream profiling. | Methods / snRNA-seq / Nuclei isolation and sorting |
| Cell Ranger | Reported Cell Ranger v4.0.0 demultiplexing/alignment for nuclei libraries and v7.0 alignment of scRNA/snRNA datasets to species-specific transcriptomes to obtain BAMs. | Methods / snRNA-seq / Library preparation |
| Harmony | The authors repeated bipolar-cell orthotype analysis with Harmony, Liger and scVI as alternatives to Seurat, comparing shared and species-specific clusters. | Methods / Statistics and reproducibility |
| scVI | Repeated bipolar-cell orthotype analysis using scVI as an alternative to Seurat, alongside Harmony and Liger, and observed additional species-specific orthotypes and unresolved distinctions. | Methods / Statistics and reproducibility |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Computational analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Computational analysis / Integration and clustering to identify species-specific types for photoreceptors, horizontal cells, bipolar cells and RGCs |
| velocyto | Spliced/unspliced counting and RNA velocity. | Methods / Preprocessing of transcriptomic data |

XML SHA-256: `fb21e2378bd808a5120b419e96366a7a2b28e111149e04b18d6c4eeb89d52daa`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P065: Cell-type-directed design of synthetic enhancers

Nature · 2023-12-12 · [DOI](https://doi.org/10.1038/s41586-023-06936-2) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830415/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| bcl2fastq | Demultiplexed sequencing reads using bcl2fastq 2.20 before Trim Galore and custom-reference bwa-mem2 processing. | Methods / OmniATAC-seq |
| BEDTools | BEDTools merged overlapping Cluster-Buster motif hits and generated 500-bp windows every 50 bp across dm6. | Methods / Motif annotation |
| BWA-MEM2 | Mapped trimmed reads to custom hg38 augmented with integrated sequences as extra chromosomes using BWA-MEM2 2.2.1, before SAMtools cleanup and deepTools RPGC tracks. | Methods / OmniATAC-seq |
| cisTarget | Compared TF-Modisco patterns with the cisTarget motif collection using Tomtom to identify similar TF binding sites. | Methods / Motif annotation |
| Cluster-Buster | Clustered DNA motif scanning. | Methods / Motif annotation |
| deepTools | Generated RPGC-normalized ATAC and ChIP bigWigs with deepTools3.5.0 bamCoverage after BWA-MEM2 alignment to ordinary/custom hg38 and SAMtools cleanup. A different paragraph uses the pyBigWig stats library for fly-window means. | Methods / OmniATAC-seq |
| MACS | Called peaks with MACS2 2.1.2.1 callpeak after bwa-mem2 alignment, SAMtools sorting/deduplication and blacklist removal; generated separate RPGC-normalized bigWig tracks with deepTools. | Methods / ChIP–seq |
| pyBigWig | The authors scored γ-KC accessibility with pyBigWig stats in 2,750,893 full 500-base fly-genome windows at 50-base steps. | Methods / Scoring the fly genome |
| SAMtools | The authors attributed sorting, deduplication and removal of blacklisted regions to SAMtools in two chromatin workflows. | Methods / OmniATAC-seq |
| SHAP | Model feature attribution. | Methods / Nucleotide contribution scores |
| Tomtom | Matched TF-Modisco patterns to similar TF-binding motifs with Tomtom using the cisTarget motif collection. | Methods / Motif annotation |
| Trim Galore | Removed adapters with TrimGalore 0.6.7 in separate Omni-ATAC-seq and ChIP-seq workflows before bwa-mem2 mapping and subsequent assay-specific processing. | Methods / OmniATAC-seq |

XML SHA-256: `644c378b160cecd1c5249fcf19e7cab7ce35e80822d0182a54998f83e8084a83`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P066: Insights into longevity and virus-driven adaptation from Myotis bat genomes

Nature · 2026-08-26 · [DOI](https://doi.org/10.1038/s41586-026-10932-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13626957/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| HyPhy | Used aBSREL, reported as 2.5.48, on 15,734 filtered gene alignments and pruned/foreground-labeled mammal trees with --code Universal --branches Foreground. Separately ran BUSTED-MH on multiple orthologue cohorts and HyPhy MEME with --resample 100 to identify diversifying-selection codons in CD45. | Methods / Selection scans and evolutionary rates / aBSREL |
| IQ-TREE | Inferred mammalian species and gene trees across 536 genomes with reported GTR+F3x4+R6, 1,000 ultrafast and SH-aLRT replicates, BNNI, safe mode and saved best-model NEXUS. The inferred species tree was then used in a separate MCMCtree/PAML dating analysis. | Methods / Phylogenetics |
| minimap2 | Aligned masked bat genomes at the assembly level with minimap2 before SyRI structural comparison and plotsr visualization. | Methods / Structural variation |
| plotsr | The authors plotted SyRI structural rearrangements with plotsr after aligning the 22 primary autosomal scaffolds of Nearctic Myotis assemblies using minimap2. | Methods / Structural variation |
| SyRI | The authors aligned oriented, repeat-masked autosomes with minimap2, called structural variation with SyRI and visualized the calls with plotsr. | Methods / Structural variation |

XML SHA-256: `b688f442bff972b85dc77f7c9b9899dac740bfc5bac0f7382dddbcd6994e5bb0`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P067: Targeted design of synthetic enhancers for selected tissues in the Drosophila embryo

Nature · 2023-12-12 · [DOI](https://doi.org/10.1038/s41586-023-06905-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830412/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | The authors generated 1,001-bp windows at 20-bp intervals across dm6 and extracted the corresponding FASTA sequences. | Methods / Deep learning sequence-to-accessibility models / Prediction on full Drosophila genome |
| DeepSTARR | Sequence-based neural prediction of regulatory activity. | Methods / Deep learning sequence-to-accessibility models / Model architecture and training |
| MACS | Called tissue pseudobulk Drosophila sci-ATAC peaks with MACS2 using no model, keep all duplicates, extension 200, shift -100, fly effective-genome shortcut and bedGraph output. | Methods / Processing of pseudo-bulk DNA accessibility data |
| Tomtom | Matched TF-Modisco-derived PWMs to the linked motif-clustering database with tomtom -dist kullback -motif-pseudo 0.1 -text -min-overlap 1. The upstream patterns were trimmed at flanking information content below 0.4. | Methods / Deep learning sequence-to-accessibility models / Motif discovery using TF-Modisco |

XML SHA-256: `535a141b0d00e993c45d6476f4d80ef675e0155b45778a2bba9c0f732ea0aecf`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P068: Long-read sequencing reveals pre-meiotic gene conversion in sperm

Nature · 2026-08-26 · [DOI](https://doi.org/10.1038/s41586-026-10901-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600919/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| FIMO | Detected PRDM9 motifs using FIMO and the PRDM9 A/A PWM supplied by Hinch et al. Scanned recombinant reads and a separate control set of 100,000 randomly sampled CCS reads; retained matches with q < 0.01. | Methods / PRDM9 motif detection in recombinant reads |
| HiFiAdapterFilt | Adapter-contamination filtering for PacBio HiFi reads. | Methods / Read alignment |
| hifiasm | Used hifiasm 0.19.5-r592 in default HiFi-only mode for each sample, yielding a partially phased diploid assembly graph subsequently converted into two FASTA sequence files. | Methods / De novo haplotype-resolved assembly |
| minimap2 | Mapped filtered HiFi reads to both haplotypes using minimap2 2.26-r1175 -ax map-hifi --cs=short --eqx --MD. | Methods / Read alignment |
| SAMtools | The authors excluded secondary and supplementary alignments and selected MAPQ exactly 60 before comparing haplotype mappings. | Methods / Read alignment |

XML SHA-256: `067d2aafd6add9be9d1fc8abda780d58cbe34a6fedd2efa34376d31c483e5159`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P069: Dictionary of immune responses to cytokines at single-cell resolution

Nature · 2023-12-06 · [DOI](https://doi.org/10.1038/s41586-023-06816-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10781646/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Cell Ranger | Processed raw BCL data with the CellRanger v3.0 Gene Expression pipeline for demultiplexing, mm10 alignment and transcriptomic count matrices. | Methods / scRNA-seq data pre-processing |
| clusterProfiler | Assessed Hallmark enrichment of the 30 highest-weight genes in cytokine-responsive NMF programs. Separately ran GO biological-process GSEA on IL-18-minus-PBS mean-expression differences in NK cells and displayed terms with FDR-adjusted P below 0.1. | Methods / Identification of GPs per cytokine treatment and per cell type |
| Louvain | Used 75 principal components for global cell clustering, obtaining 61 non-singleton groups before multiplet removal. | Methods / scRNA-seq data pre-processing |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / scRNA-seq data pre-processing |
| t-SNE | Visualized single-cell cytokine-response profiles using 75 principal components selected after variable-gene filtering; Louvain supplied the global clusters. | Methods / scRNA-seq data pre-processing |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Identification of cellular polarization states |

XML SHA-256: `1f5dc9f2d83bde84f2d970e9c3af4b6586ef50309493d74c8848a55e4a61b3c5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P070: A human embryonic limb cell atlas resolved in space and time

Nature · 2023-12-06 · [DOI](https://doi.org/10.1038/s41586-023-06806-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC7616500/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ilastik | The authors trained an ilastik pixel classifier to identify expressed genes on RNA-ISH images. They counted dual-positive pixels and divided by the number positive for the conditioning gene. | Methods / RNA-ISH colocalization analysis |
| VisiumStitcher | Aligned the peripheral capture areas to the central image, applied exported affine transforms to spot positions, kept spots in overlapping regions and assembled one AnnData object. | Main |
| AUCell | In the pySCENIC 0.10.3 workflow, the authors filtered expression by cell cluster, inferred coexpression modules and assessed motif enrichment before quantifying regulon activity with pyscenic aucell. | Methods / Regulon analysis of transcription factors |
| cell2location | Spatial cell-type deconvolution. | Methods / Deconvolution of human Visium data using cell2location |
| CellPhoneDB | Used CellPhoneDB.org2.1.4 separately for development-stage-matched scRNA-seq datasets; stage-matched Visium data checked spatial distance and expression patterns of ligand–receptor interactions significant atP<0.05. | Methods / Cell–cell communication analysis of human scRNA-seq data |
| Cell Ranger | Aligned and quantified droplet scRNA-seq using Cell Ranger v3.0.2 with human GRCh38-3.0.0 or mouse mm10-2020-A references. | Methods / Alignment, quantification and quality control of scRNA-seq data |
| Leiden | Used Scanpy Leiden defaults to classify cells, subclustered heterogeneous groups and supplied curated clusters to PAGA. | Methods / Clustering and annotation of scRNA-seq data |
| Louvain | Partitioned normalized Visium spots in the digit-region analysis to select spatial clusters for follow-up. | Methods / Digit region analysis of Visium data |
| Scanpy | Used for marker or differential-expression analysis. | Methods / Digit region analysis of Visium data |
| SCENIC | Single-cell regulatory network inference. | Methods / Regulon analysis of transcription factors |
| Scrublet | Computed Scrublet scores per 10x lane, then replaced scores by medians within Scanpy clusters/reclusters and used a right-tail normal approximation, MAD-derived spread and BH adjustment; marker review removed further clusters. | Methods / Doublet detection of scRNA-seq data |
| scVelo | RNA velocity analysis. | Methods / RNA velocity calculations for mesenchymal compartment |
| Space Ranger | Processed sample FASTQs and histology with the GRCh38-3.0.0 reference and the reported internal STAR 2.5.1b. Spot positions from three capture areas were later transformed and stitched. | Methods / Alignment and quantification of human Visium data |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Alignment and quantification of human Visium data |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Data preprocessing and integration of scRNA-seq data |

XML SHA-256: `95a862241ab6a0d94e137e32fdddf4cf5e54469a860271c361cca3ce01a0578f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P071: Ancient DNA from Shimao city records kinship practices in Neolithic China

Nature · 2025-11-26 · [DOI](https://doi.org/10.1038/s41586-025-09799-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| KIN | KIN independently tested relationships through the second degree in the Huangchengtai samples. The authors compared the close-kinship classifications with READ, lcMLkin and segment sharing from ancIBD. | Methods / Relatedness analyses |
| lcMLkin | The authors called genotype likelihoods with the lcMLkin SNPbam2vcf.py script at frequency-filtered, LD-pruned variants. lcMLkin estimated k0, k1 and k2 and the coefficient k1/2 + k2 to classify related pairs. | Methods / Relatedness analyses |
| READ | READ v.2 estimated pairwise P0 across the genome, normalized by the median for each analysis group. The authors used a block jackknife to estimate uncertainty and a separate window width to distinguish siblings from parent–offspring pairs. | Methods / Relatedness analyses |
| ADMIXTURE | Estimated individual ancestry using selected present-day comparison populations and 597,573 LD-pruned SNPs. Tested K=2..10 with ten different-seed runs per K and chose K by the lowest CV error. | Methods / Population structure analysis |
| ancIBD | The authors ran ancIBD on chromosome-merged GLIMPSE2 imputed data from individuals above 0.5× coverage. They counted and summed segments longer than 12 cM to check close kinship. | Methods / Relatedness analyses |
| BWA | The bam2bam workflow used BWA to map merged reads, with treatment-specific alignment settings for samples without UDG. | Methods / Read alignment and variant calling |
| GLIMPSE | Low-coverage sequence genotype imputation. | Methods / Relatedness analyses |
| PLINK | Used for genotype quality control; LD-based variant selection. | Methods / Population structure analysis |
| smartpca | Genetic ancestry principal components. | Methods / Population structure analysis |

XML SHA-256: `0706316643483beae85d52dd959c6615e3f3f1ece9778a7d5b712e6126db9772`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P072: Multi-ancestry genome-wide association meta-analysis of Parkinson’s disease

Nature Genetics · 2023-12-28 · [DOI](https://doi.org/10.1038/s41588-023-01584-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786718/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ANNOVAR | Used FUMA 1.3.8 to annotate Parkinson’s disease discovery summary statistics with ANNOVAR functional annotations. | Methods / Functional annotation and GSEA |
| CADD | Variant deleteriousness annotation. | Fine-mapping identifies six credible sets with single variants |
| CrossMap | Genome-assembly coordinate conversion with format-specific interval, alignment and variant handling. | Methods / MAMA |
| Eagle | Phased 23andMe genotypes using Finch or Eagle2 before Minimac3 imputation with combined 1000 Genomes Phase III and UK10K reference data. | Methods / 23andMe diverse ancestry data |
| FUMA | Used FUMA 1.3.8 to define risk loci with LD thresholds 0.6 and 0.1 and a 250 kb merge distance, then annotate variants with ANNOVAR and run MAGMA gene, gene-set and gene-property analyses. Used MSigDB 7.0 with 16992 terms, GTEx 8 and single-cell expression, BH-FDR below 0.05, conditional reanalysis and default GENE2FUNC follow-up. | Methods / Functional annotation and GSEA |
| LDSC | Used for SNP heritability estimation. | Methods / Estimation of population-specific or shared causal variants at associated loci |
| MAGMA | Used MAGMA gene,competitive gene-set and gene-property analyses with an ancestry-proportioned custom1000Genomes panel,MSigDB7,GTEx8 and single-cell expression. Applied BH-FDR and conditional reanalysis of significant terms. | Methods / Functional annotation and GSEA |
| Minimac | The 23andMe data pipeline phased array genotypes using Finch or Eagle2, then imputed with Minimac3 using a combined 1000 Genomes Phase III/UK10K reference described on GRCh38 before ancestry-stratified Parkinson disease association. | Methods / 23andMe diverse ancestry data |
| MR-MEGA | Used MR-MEGA0.2 with three ancestry axes for multi-ancestry Parkinson disease meta-regression across seven cohorts, distinguished ancestry-related from residual heterogeneity, and used reported per-variant lnBF values for downstream locus fine-mapping. | Methods / MAMA |
| PLINK | Used for genetic association analysis. | Methods / MAMA |
| SMR | Used previously completed European-only multi-SNP SMR results for44 selected genes near novel Parkinson disease loci, restricting tissues and applying FDR0.05 plus removal of signals with reported HEIDI P<0.05. | Methods / Functional annotation and GSEA |

XML SHA-256: `0f0a5a3bcb3a832a58367b749f5899e7dccab771e3a51cb2ead7cf8170e2e138`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P073: Single-cell RNA sequencing of peripheral blood links cell-type-specific regulation of splicing to autoimmune and inflammatory diseases

Nature Genetics · 2024-12-03 · [DOI](https://doi.org/10.1038/s41588-024-02019-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| popscle | Identified popscle v0.1-beta as the source of freemuxlet in blood single-cell preprocessing and donor demultiplexing. | Methods / scRNA-seq data processing and QC |
| freemuxlet | Used freemuxlet within the blood single-cell study’s preprocessing and doublet/donor demultiplexing workflow alongside DRAGEN and Cell Ranger. The methods identify the popscle v0.1-beta repository. | Methods / scRNA-seq data processing and QC |
| HaploReg | Used HaploReg to examine the regulatory chromatin at rs6751481 and rs74258942. Reported a blood-associated promoter and enhancer, respectively. | Results / trans-sQTLs are highly cell-type-specific |
| BCFtools | Merged AIDA genotypes and 2,504 reference samples with BCFtools 1.9 after selecting autosomal nonpalindromic variants. PLINK 1.9 performed PCA. | Methods / Genotype data processing and QC |
| BEDTools | Overlapping exons were merged before calculating the percentage of exonic bases covered by sequencing reads. | Methods / Quantification of mRNA AS |
| Cell Ranger | Reported Cell Ranger v7.0.1 in the initial pooled 5-prime RNA-seq processing/QC workflow with DRAGEN and Freemuxlet, using GRCh38/GENCODE32. A Cell Ranger barcode whitelist was reused for separate STARsolo splicing alignment. | Methods / scRNA-seq data processing and QC |
| coloc | Shared-signal colocalization analysis. | Methods / Complex trait associations |
| deepTools | Used deepTools3.5.1 to visualize read distribution after STARsolo two-pass/WASP alignment, barcode/UMI-aware duplicate handling and selection of unique proper pairs passing WASP. | Methods / Quantification of mRNA AS |
| DRAGEN | Named DRAGEN 3.8.4 with Cell Ranger 7.0.1 and Freemuxlet in the preprocessing and QC workflow for pooled 10x 5-prime PBMC libraries, including doublet identification and demultiplexing. | Methods / scRNA-seq data processing and QC |
| LDSC | Used for SNP heritability estimation; annotation-stratified genetic enrichment. | Methods / Complex trait associations |
| LeafCutter | Quantified pseudobulk intron usage with LeafCutter0.2.9 and prepared sQTL phenotypes with its prepare_phenotype_table.py script, filtering introns with zero counts in more than40% of samples or SD below0.005. Separately used LeafCutter0.2.7 for sex-biased differential splicing and LeafCutter for pairwise ancestry comparisons. | Methods / Quantification of mRNA AS |
| mashr | mashr0.2.79 learns empirical correlation from 20,000 random cis-sQTL tests and data-driven covariances from strong minimum-P tests per gene, then predicts posterior means and LFSR for the strong targets. | Methods / cis-sQTL mapping |
| Picard | Used MarkDuplicates with cell barcodes and UMI tags for splicing quantification after STARsolo and WASP filtering. | Methods / Quantification of mRNA AS |
| PLINK | Genotype QC, association, relatedness, LD or score calculations. | Methods / Genotype data processing and QC |
| QTLtools | Molecular QTL mapping and QC. | Methods / cis-sQTL mapping |
| SAMtools | Custom scripts extracted cells by cell type and donor. SAMtools merge pooled the files from the same individual before junction quantification. | Methods / Quantification of mRNA AS |
| Seurat | Used for dataset integration; exploratory representation. | Methods / scRNA-seq data processing and QC |
| Slingshot | Lineage and pseudotime inference. | Methods / Dynamic intron use and dynamic sQTL mapping in B cell development |
| STARsolo | Aligned RNA-seq to GRCh38/GENCODE v32 with STARsolo 2.7.10a, 1MM barcode-whitelist matching, directional UMI-tools deduplication and two-pass splice discovery. Used per-sample post-QC variants for WASP mapping-bias filtering before separate Picard deduplication and unique/proper-pair selection. | Methods / Quantification of mRNA AS |
| WASP | Applied STARsolo waspOutputMode using each sample's post-QC VCF to reduce allelic mapping bias before retaining unique proper pairs that passed WASP filtering. | Methods / Quantification of mRNA AS |

XML SHA-256: `1c5a9bc6f69280e434474ef1cb19729d0fb6bcbb8977c0daf6a68765553bdfe4`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P074: Genomic and transcriptomic analyses of aortic stenosis enhance therapeutic target discovery and disease prediction

Nature Genetics · 2025-12-19 · [DOI](https://doi.org/10.1038/s41588-025-02417-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807872/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PredictDB | Trained protein-coding aortic-valve expression models with PredictDB v7 using nested cross-validation, a one-megabase TSS window, and correlation and P-value selection. | Methods / Transcriptome-wide association analysis |
| coloc | Shared-signal colocalization analysis. | Methods / Transcriptome-wide association analysis |
| DEPICT | Gene-set and tissue enrichment of GWAS loci. | Methods / Gene-set enrichment |
| Enrichr | Gene-set enrichment. | Methods / Gene-set enrichment |
| GWAMA | GWAS meta-analysis. | Methods / Meta-analysis |
| LDpred | LD-aware Bayesian polygenic score construction. | Methods / Development of an AS PRS |
| LDSC | Used for association inflation assessment. | Methods / Meta-analysis |
| MetaXcan | Predicted expression association. | Methods / Transcriptome-wide association analysis |
| PolyPhen-2 | Annotated a missense variant as damaging when either PolyPhen-2 called it probably damaging or SIFT called it deleterious. The prioritization used protein-coding variants in LD with the lead variant (r² > 0.8). | Methods / Causal gene prioritization |
| PrediXcan | Genetically predicted expression association. | Methods / Transcriptome-wide association analysis |
| PRS-CS | Inferred ankylosing-spondylitis PRS weights from UKB/MGBB-excluded GWAS with matched-population 1000 Genomes LD panels; the multi-ancestry GWAS used a European panel. PRS-CS evaluated phi=1e-6,1e-4,1e-2,1 with a=1,b=0.5 before separate MGBB tuning. | Methods / Development of an AS PRS |
| QTLtools | Molecular QTL mapping and QC. | Methods / Transcriptome-wide association analysis |
| REGENIE | Participating aortic-stenosis studies ran ancestry-stratified autosomal GWAS with either SAIGE or REGENIE; sex-stratified analyses also included the X chromosome after cohort-specific QC/imputation. | Methods / Study populations and phenotyping |
| SAIGE | Participating aortic-stenosis consortium studies used SAIGE or REGENIE for ancestry-stratified autosomal GWAS and sex-stratified autosomal/X-chromosome analyses. | Methods / Study populations and phenotyping |
| SIFT | Annotated a missense variant as damaging when either SIFT called it deleterious or PolyPhen-2 called it probably damaging. The prioritization used protein-coding variants in LD with the lead variant (r² > 0.8). | Methods / Causal gene prioritization |
| UCSC liftOver | Converted cohort GWAS summary-statistic coordinates from hg19 to hg38 using reported LiftOverv1.04.00 before consortium meta-analysis. | Methods / Meta-analysis |

XML SHA-256: `d4b68aa51027857906d62e3b78dd5a1668cfc73303794a8f813059da6613cabb`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P075: Single-allele nanoscale mapping of regulatory variants

Nature Genetics · 2026-10-02 · [DOI](https://doi.org/10.1038/s41588-026-02776-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649568/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ANNOVAR | Ran ANNOVAR with default settings on hg38 to label nonsynonymous variants. Prioritized 3′-UTR variants by intersecting ANNOVAR’s UTR labels with known microRNA-binding sites. | Methods / GWAS variant prioritization |
| BCFtools | Custom scripts used mpileup for allelic-skew analysis. A second analysis used mpileup with allele-split alignments to call junctions for locus-specific phasing. | Methods / Allele-specific RNA-seq analysis |
| Bowtie 2 | Aligned per-capture FASTQs to hg38 and used separate alternate-genome mappings with Bowtie 2 and BLAT to address mapping bias. | Methods / Single-allele MCC analysis |
| FLASH | After adapter removal with Trim Galore 0.3.1, reconstructed full paired reads using FLASH 1.2.11 in single-allele MCC analysis. Subsequent stages used BLAT 35 on capture-site mini-chromosomes, custom splitting and Bowtie2 alignment, allele assignment and ligation-junction analysis. | Methods / Single-allele MCC analysis |
| Trim Galore | Removed sequencing adapters with Trim Galore 0.3.1 before FLASH 1.2.11 paired-read reconstruction in single-allele MCC analysis; BLAT and custom SNP/ligation-junction analysis followed. | Methods / Single-allele MCC analysis |

XML SHA-256: `51f441979443877ef800499f784778a4450928a334b6f10eec6c1b41230ac93e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P076: BridgePRS leverages shared genetic effects across ancestries to increase polygenic risk score portability

Nature Genetics · 2023-12-20 · [DOI](https://doi.org/10.1038/s41588-023-01583-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786716/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BridgePRS | BridgePRS trained locus-level effect estimates in a larger discovery GWAS and updated them using a smaller target-ancestry GWAS. The authors evaluated predictions in simulations and in UK Biobank and BioMe across African, South Asian and East Asian ancestry groups. | Results / Overview of BridgePRS method |
| IMPUTE | Genotype imputation. | Methods / Application to BioMe |
| LDSC | Used for SNP heritability estimation. | Methods / Trait selection |
| METAL | GWAS meta-analysis. | Methods / Application of PRS-CSx |
| PLINK | Used for LD-based variant selection; genetic association analysis. | Methods / The BridgePRS model / Definition of loci |
| PLINK 2 | Used PLINK v.2.0 --glm for ancestry-specific UKB quantitative-trait GWAS with sex, age, genotyping batch, assessment center and 40 PCs; blood biochemistry also includes fasting time and dilution factor. Converted imputed variants to hard calls with biallelic, MAF, missingness and MACH-R2 filters. Separate training/test/validation GWASs and additional European-test GWASs supplied the PRS portability comparisons. | Methods / Trait selection |
| PRS-CS | Benchmarked PRS-CS-mult by fitting separate single-population PRS-CS models and learning a linear combination of their scores using training and evaluation partitions. | Results / Benchmarking methods via simulation |
| PRS-CSx | The authors fitted ancestry-specific weights at four shrinkage settings, standardized the resulting scores, selected the linear combination with the highest target test-set R² and applied it to independent validation samples. They compared 1000 Genomes and UK Biobank LD references. | Methods / Application of PRS-CSx |
| PRSice | Clumping and thresholding polygenic score construction. | Results / Benchmarking methods via simulation |

XML SHA-256: `b656785a4313898b532cf0f8f66f83244a2eab91d35667e240999b2b68138619`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P077: Multitrait analyses identify genetic variants associated with aortic valve function and aortic stenosis risk

Nature Genetics · 2025-12-19 · [DOI](https://doi.org/10.1038/s41588-025-02397-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807864/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| GSEA | Ranked gene-set enrichment. | Methods / Tissue and cell-type enrichment with MAGMA |
| MAGMA | Used MAGMA1.09b defaults with GRCh37 annotations and a precomputed European1000Genomes reference; genes and gene sets were tested with per-trait BH-FDR below0.05. | Methods / MAGMA gene-set analysis |
| METAL | GWAS meta-analysis. | Methods / Study overview |
| MTAG | Jointly analyzed aortic valve area, mean gradient, peak velocity and aortic-stenosis GWAS summary statistics with MTAG 1.0.8 at reported default settings; computed maxFDR. The enhanced statistics were used later to construct polygenic scores. | Methods / Study overview |
| REGENIE | Ran phenotype GWAS with REGENIE 2.2.4, adjusting for sex, age, age squared at cMRI, array, scanner identifier and ten genetic ancestry PCs. | Methods / GWAS |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Methods / Mendelian randomization for aortic valve function and aortic stenosis |

XML SHA-256: `bf145faa08ab089977ae3be06d6c1927a49fef4a65527e52b28eadfddd351803`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P078: Accurate detection of identity-by-descent segments in human ancient DNA

Nature Genetics · 2023-12-20 · [DOI](https://doi.org/10.1038/s41588-023-01582-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786714/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| GERMLINE 2 | The authors separately tested GERMLINE 2 on phased data in their segment-detection comparison. The Supplementary Notes report its results alongside the original GERMLINE. | Discussion |
| GERMLINE | The authors compared GERMLINE on phased data in their coverage and segment-length benchmark. The Supplementary Notes distinguish its runs and performance from GERMLINE 2. | Discussion |
| ped-sim | ped-sim produced 100 replicates per relationship class for Figure 3b. The authors compared simulated counts and summed genetic lengths with the empirical ancIBD summaries in Figure 3a. | Results / Detecting close and distant relatives with ancIBD |
| IBDseq | The authors ran IBDseq on downsampled empirical ancient genomes. They compared the precision and recall of its cumulative marker-likelihood segment calls across coverage settings. | Results / Evaluating ancIBD / Comparing to other methods |
| IBIS | IBIS screened for few opposing homozygotes in downsampled ancient diploid data. The authors evaluated its segment recall and precision as coverage decreased. | Results / Evaluating ancIBD / Comparing to other methods |
| hap-ibd | Benchmarked hapIBD on downsampled, imputed ancient genotypes against ancIBD. Supplementary Note 10 reports relaxed seed, extension and gap settings and fragmented calls. | Discussion |
| ancIBD | The method paper compared ancIBD against other callers on downsampled data, screened imputed ancient Eurasian genomes and summarized the counts and lengths of segments for each pair. | Results / Evaluating ancIBD / Comparing to other methods |
| GLIMPSE | Low-coverage sequence genotype imputation. | Methods / The HMM |

XML SHA-256: `3761b24b51f04ecdc046d46240880739507e092ac4d54fd813ea0b50fbe9e0bc`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P079: Characterizing the evolutionary dynamics of cancer proliferation in single-cell clones with SPRINTER

Nature Genetics · 2024-11-29 · [DOI](https://doi.org/10.1038/s41588-024-01989-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11735394/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| DESeq2 | Used DESeq2 for expression differences between clone-specific ART-related and expected unrelated samples, referring to a TRACERx method and Supplementary Note 31 for details. | Methods / Identifying clone-specific ART |
| gseapy | Reported GSEApy gene set variation analysis supporting altered replication-timing classifications with matched bulk expression and comparison against915 samples from347 other patients; a separate GSEApy enrichment analysis used selected amplifications in high-proliferation clones. | Methods / Identifying clone-specific ART |
| SPRINTER | Single-cell replication and copy-number analysis. | Methods / The SPRINTER algorithm |

XML SHA-256: `7caba2fdd0455dc9c05e509ae46a0a19b3f1db1d22b2cab66bd75ebe3c8312a5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P080: Reactivation of the embryonic ζ-globin gene ameliorates severe forms of α-thalassemia

Nature Genetics · 2026-10-01 · [DOI](https://doi.org/10.1038/s41588-026-02770-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649559/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Bowtie 2 | Aligned reads to mm10 or hg38 with up to two reported alignments per read and four threads. SAMtools handled conversion and sorting. | Methods / Next-generation sequencing (NGS) and data analysis |
| deepTools | Normalized sorted/indexed ATAC-seq and ChIPmentation BAMs as RPKM and converted them to bigWig with deepTools3.5.6 for UCSC browser views. | Methods / Next-generation sequencing (NGS) and data analysis |
| FastQC | Verified sequencing quality in the chromatin profiling workflow before mapping ATAC-seq and ChIPmentation reads. | Methods / Next-generation sequencing (NGS) and data analysis |
| SAMtools | The authors explicitly named view, sort and index for the successive steps from SAM to a sorted indexed BAM. deepTools then generated normalized coverage. | Methods / Next-generation sequencing (NGS) and data analysis |

XML SHA-256: `8e3555478014fd895189c529a597b248c887305b63ff1c6d00f3335f04bfa234`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P081: The BAF chromatin remodeler synergizes with RNA polymerase II and transcription factors to evict nucleosomes

Nature Genetics · 2023-12-04 · [DOI](https://doi.org/10.1038/s41588-023-01603-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786724/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | Genomecov -bg produced coverage runs. The authors used total counts for CUTAC and CUT&RUN.ChIP and spike-in counts for CUT&Tag. | Methods / Sequencing, data processing, data analysis and data visualization |
| Bowtie 2 | Mapped mouse CUT&Tag pairs locally to mm10 with soft-clipped TLEN handling and dovetailing up to 1,000 bp. CUT&RUN/ChIP used end-to-end alignment up to 700 bp. | Methods / Sequencing, data processing, data analysis and data visualization |
| deepTools | Used deepTools3.5.1 for profiles,heatmaps and correlation matrices; supplied scores were averaged in nonoverlapping50bp reference-point bins and plotted as means. | Methods / Sequencing, data processing, data analysis and data visualization |

XML SHA-256: `49acd066c651ad9ccf081aa7344fbbd5d93769ed5dfac7d8854cda90ef8f7f63`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P082: Single-cell multiomics analysis reveals dynamic clonal evolution and targetable phenotypes in acute myeloid leukemia with complex karyotype

Nature Genetics · 2024-11-25 · [DOI](https://doi.org/10.1038/s41588-024-01999-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631769/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Bionano Access | The study lists Bionano Access 1.7.1 in its software inventory. Its methods attribute optical-map alignment and fractional copy-number analysis to Bionano Solve. The authors do not specify which Access screens, filters or exports they used. | Code availability |
| Bionano Solve | The study used the Bionano Solve rare-variant analysis on leukemia optical maps. Molecules and consensus maps were aligned to GRCh38. Normalization against healthy controls, segmentation and normalized label coverage supported fractional somatic copy-number analysis. | Methods / Optical genome mapping |
| BD FACSDiva | Named in the code-availability software list; no local FACSDiva analysis step is specified there. | Code availability |
| BWA | The Burrows–Wheeler alignment algorithm mapped paired-end Strand-seq reads to GRCh38 before duplicate marking and structural variant analysis. The code-availability section identifies BWA 0.7.15. | Methods / Strand-seq-based structural variant discovery |
| SAMtools | The authors listed SAMtools 1.3.1 twice among the software used. Neither occurrence identifies a SAMtools operation. | Code availability |
| Arriba | Demultiplexed per-sample FASTQ reads were aligned to GRCh38 with chimeric detection and two-pass STAR 2.5.3a. Arriba 1.2.0 processed Aligned.out.bam with the separate Chimeric.out.sam to produce the predictions that passed its filters. | Methods / Fusion transcript detection from bulk RNA-seq |
| AUCell | The scNOVA–CITE analysis used AUCell with default parameters to calculate MSigDB Hallmark signature scores between subclones. The code-availability list reports the literal AUCell version 1.2.2.0. | Methods / scNOVA–CITE workflow / Molecular phenotype analysis in gene sets |
| Cell Ranger | Aligned CITE-seq reads to GRCh38, distinguished cells from background and generated a unified gene-expression/cell-surface-protein feature-barcode matrix with Cell Ranger v6.0. | Methods / CITE-seq data pre-processing and integration |
| clusterProfiler | Used enricher hypergeometric overrepresentation to test Hallmark overlap with genes differentially expressed between subclones, controlling FDR at 0.05. | Methods / scNOVA–CITE workflow / Molecular phenotype analysis in gene sets |
| DESeq2 | Listed DESeq2 among software used in Code availability for the complex-karyotype AML single-cell multiomics study. The checked main-text Methods and eight retained author R Markdown scripts do not establish a particular DESeq2 analysis call. | Code availability |
| scran | Single-cell normalization and variance modelling. | Methods / scNOVA–CITE workflow / Finding differentially expressed features between subclones |
| sctransform | Used Seurat SCTransform regularized negative-binomial normalization of RNA before highly variable-gene PCA; antibody-derived tags used CLR separately. | Methods / CITE-seq data pre-processing and integration / Pre-processing and dimensional reduction of CITE-seq data |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / CITE-seq data pre-processing and integration / Quality control of CITE-seq data |
| SingleR | Reference-based cell annotation. | Methods / scNOVA–CITE workflow / ‘Reference-based’ annotation of leukemic cells |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Fusion transcript detection from bulk RNA-seq |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / CITE-seq data pre-processing and integration / Weighted nearest neighbor analysis of CITE-seq data |

XML SHA-256: `c46b71277955179cdc573c3bf2131f9e385491f06ebfc680ddfce7143dc1077e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P083: ArchMap is a web-based platform for reference-based analysis of single-cell datasets

Nature Genetics · 2026-09-30 · [DOI](https://doi.org/10.1038/s41588-026-02756-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649598/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ArchMap | The authors aligned query features to trained atlas models, cached reference latent posterior parameters and transferred labels to query cells. They assessed uncertainty in 15-neighbor reference space and demonstrated mapping a pulmonary-fibrosis dataset to the Human Lung Cell Atlas. | Methods / Atlas preprocessing |
| Leiden | Compared local entropy of query Leiden cluster labels before and after reference mapping to score cluster preservation. | Methods / Performance metrics |
| Scanpy | Single-cell expression processing and analysis. | Methods / Framework architecture / Software tools for analysis |
| scArches | Single-cell reference transfer. | Methods / Label transfer and uncertainty quantification |
| scVI | Prepared atlas query data for scVI/scANVI by zero-padding missing genes and sorting to reference order, registering data fields and loading query data into the reference model. | Methods / Mapping procedure |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Number of epochs for mapping |

XML SHA-256: `f02f643499d1a41663176713673b15200b1b4478947d7f7f0d3ad1785ff804f0`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P084: Perturbational phenotyping of human blood cells reveals genetically determined latent traits associated with subsets of common diseases

Nature Genetics · 2023-12-04 · [DOI](https://doi.org/10.1038/s41588-023-01600-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786715/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Eagle | Used Eagle2 with Minimac4 in a local Michigan Imputation Server 1.5.7 pipeline with the 1000G Phase3 v5 reference panel. | Methods / Genotyping, quality control and imputation in screening cohort |
| IMPUTE | Genotype imputation. | Methods / Genotyping, quality control and imputation in UKBB cohort |
| KING | Used the KING-robust kinship estimator through PLINK2 and removed five individuals with kinship greater than 0.177 from the screening cohort. | Methods / Genotyping, quality control and imputation in screening cohort |
| Minimac | Imputed the screening cohort through a local Michigan Imputation Server 1.5.7 using Eagle2, Minimac4 and 1000G Phase3 v5; MGB Biobank batches were separately imputed through the server with that reference. | Methods / Genotyping, quality control and imputation in screening cohort |
| PLINK | Processed screening-cohort genotype data using both PLINK1.9 and PLINK2. The shared workflow excludes sample/variant missingness above 10%, sex mismatches and variants with HWE P<1e-50, followed by a separate Michigan-server imputation workflow. | Methods / Genotyping, quality control and imputation in screening cohort |
| PLINK 2 | Used PLINK2 in the shared genotype-processing workflow, then estimated ten genetic PCs and KING-robust kinship in PLINK2. Removed five individuals with kinship greater than 0.177. PLINK1.9 is separately named in the same paragraph. | Methods / Genotyping, quality control and imputation in screening cohort |
| SHAPEIT | Described UKBB genotypes produced by a two-step SHAPEIT pre-phasing and IMPUTE2 imputation process using HRC and UK10K haplotype resources, followed by the stated cohort and variant quality control. | Methods / Genotyping, quality control and imputation in UKBB cohort |

XML SHA-256: `b3f14dd0f3ad7e6c7ddd94237f00324876e5f04afce55ee61158cb6905927334`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P085: Spatial and single-nucleus transcriptomic analysis of genetic and sporadic forms of Alzheimer’s disease

Nature Genetics · 2024-11-22 · [DOI](https://doi.org/10.1038/s41588-024-01961-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631771/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BayesSpace | Offset slides in a grid, computed 50 PCs, corrected by sample with Harmony and selected nine human and fifteen mouse spatial clusters by anatomy. The archived human script tests five through ten clusters. Mouse code explicitly fits fifteen, ten and twenty. | Methods / ST clustering analysis |
| Loupe Browser | Used the Loupe image alignment tool to identify Visium spots intersecting tissue in fluorescence images. | Methods / Preprocessing gene expression data |
| CellBender | Quantified and corrected ambient RNA with CellBender 0.2.0 remove-background in Parse-derived snRNA-seq count matrices; also corrected ambient RNA per sample while uniformly reprocessing three published datasets quantified with kallisto bustools. | Methods / Preprocessing gene expression data |
| CellChat | Used CellChat1.1.3 and CellChatDB.human on normalized single-cell expression with cell-type/CellTrek-region annotations, removing groups with fewer than30 cells. Separate condition objects underwent overexpression selection, PPI projection, communication inference/filtering, pathway aggregation and centrality, followed by merged functional/structural similarity, information-flow comparisons, mapped ligand/receptor differential expression and bubble plots. Extended Data Figure7d also requires joint functional pathway embedding and clustering. | Methods / Cell–cell signaling analysis |
| Enrichr | Gene-set enrichment. | Methods / Differential gene expression analysis |
| Harmony | The authors used Scanpy Harmony on snRNA-seq PCs, RunHarmony on sample-specific spatial-expression PCs, Harmony correction of module eigengenes by sequencing batch, and correction of protein-intensity PCs before clustering. | Methods / Reprocessing publicly available single-nucleus gene expression datasets |
| kallisto | Used the count workflow from kallisto bustools to pseudoalign published Alzheimer snRNA-seq libraries against GRCh38 and obtain gene/UMI matrices. | Methods / Reprocessing publicly available single-nucleus gene expression datasets |
| Leiden | Clustered scVI embeddings at 1.5, removed outlier populations, reclustered at 1.2 and subdivided major cell groups. Also clustered Harmony-integrated external data. | Methods / Initial snRNA-seq data analysis |
| Louvain | Used Louvain on Harmony-corrected spatial proteomics principal components before one-versus-rest marker testing. | Methods / Spatial proteomics data analysis |
| Milo | Single-cell neighborhood differential abundance. | Methods / Differential cell state abundance testing in the snRNA-seq datasets |
| Monocle | Used monocle3 1.3.1 fit_models GLMs to relate spatial gene expression to amyloid Getis-Ord Gi* hotspot scores, adjusting for biological sample and UMI count; followed significant Wald-test results with positive Pearson-correlation filtering. | Methods / Identifying amyloid-associated gene expression signatures in human and mouse |
| Scanpy | Single-cell expression processing and analysis. | Methods / Initial snRNA-seq data analysis |
| scArches | Single-cell reference transfer. | Methods / Reference-based integration of snRNA-seq datasets |
| scDRS | Used scDRS1.0.0 for cell-level and group-level polygenic enrichment in spatial and single-nucleus datasets, with1000 mean/variance-matched controls and supplied74 human/22 mouse disease gene sets. Analyzed datasets and disease/genotype/age strata separately; subsequently correlated AD scores with module eigengenes using Pearson correlation. | Methods / Polygenic disease enrichment analysis in ST and snRNA-seq |
| Scrublet | Applied Scrublet 0.2.3 with defaults per experiment after splitpipe and CellBender 0.2.0; percentile-based doublet/count/mitochondrial QC followed. | Methods / Preprocessing gene expression data |
| scVI | Trained scVI for 50 epochs with two 128-node hidden layers,30 latent dimensions and dropout 0.1, adjusting the reported batch and continuous/categorical sample, diagnosis, region, age, mitochondrial, UMI, PMI and RIN covariates before Scanpy clustering. | Methods / Initial snRNA-seq data analysis |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / ST clustering analysis |
| Space Ranger | Selected on-tissue spots from fluorescence images in Loupe, then used count for read alignment, expression quantification and preliminary clustering against GRCh38 and mm10. | Methods / Preprocessing gene expression data |
| splitpipe | Processed single-cell reads with splitpipe before CellBender and per-experiment doublet detection. | Methods / Preprocessing gene expression data |
| UCell | Used AddModuleScore_UCell in UCell 2.2.0 for homeostatic microglial and disease-associated glial gene sets. The authors also correlated those signatures with mouse spatial co-expression module eigengenes. | Methods / Quantifying gene expression signatures of disease-relevant gene sets |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Initial snRNA-seq data analysis |

XML SHA-256: `059ce76dfa2d2ef1d510a2364803cd1b61962a88aa5a5a0b66fe67de32ccd8e5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P086: Investigation of a global mouse methylome atlas reveals subtype-specific copy number alterations in pediatric cancer models

Nature Genetics · 2025-12-11 · [DOI](https://doi.org/10.1038/s41588-025-02419-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807868/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| DESeq2 | Used DESeq2 varianceStabilizingTransformation for each bulk transcriptome dataset, followed by described z scoring/merging and batch correction, then exploratory UMAP and gene comparisons. The paper attributes ComBat_seq to the DESeq2 package. | Methods / Transcriptome comparison |
| Integrative Genomics Viewer (IGV) | Visualized human regions syntenic to mouse chromosomes with custom SEG files in IGV and generated human summary plots from combined segmentation files;Affinity Designer prepared the final artwork. | Methods / CNA synteny comparison |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / Data analysis |
| minfi | Methylation-array preprocessing. | Methods / Human–mouse comparison |
| SeSAMe | SeSAMe 1.12.9 provided raw IDAT quality metrics and openSesame beta normalization. The authors adapted copy-number segmentation to mouse arrays with sex- and preservation-matched normals. | Methods / Data analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Data analysis |

XML SHA-256: `128b74558684f7bd74506858cfb8d15baa0ff9db51ac0debef173a96732c5d49`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P087: A human single-cell atlas identifies OLR1+ scar-associated macrophages as a potential therapeutic target for chronic liver disease

Nature Genetics · 2026-09-28 · [DOI](https://doi.org/10.1038/s41588-026-02774-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649586/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| GSVA | Figure 7c reports GSVA scores across 67 monocyte or macrophage conditions to compare their transcriptional profiles with two liver scar-associated macrophage signatures. | Results / OLR1+ SAMacs show pro-inflammatory interactions with mesenchyme |
| LoupeR | Generated a Loupe-format file using LoupeR 1.1.4 alongside a separate ShinyCell application. | Methods / scRNA-seq analysis / Clustering, annotation and atlas construction |
| Cell Ranger | Generated human feature-barcode matrices with Cell Ranger v7.0.0/GRCh38-2020-A, including liver-biopsy processing. Mouse CCl4 data used v3.0.2/mm10-3.0.0, whereas mouse BDL data used v7.0.0/mm10-2020-A. | Methods / scRNA-seq analysis / Human data processing, QC and integration |
| edgeR | Count-based differential expression analysis. | Methods / Human liver bulk RNA-seq analysis |
| Harmony | Harmony integrated sketched human data before projection into the full dataset. A separate human biopsy analysis names R Harmony 1.2.3. Mouse data were reintegrated after ambient RNA removal and subsetting. | Methods / scRNA-seq analysis / Human data processing, QC and integration |
| scran | Single-cell normalization and variance modelling. | Methods / scRNA-seq analysis / Clustering, annotation and atlas construction |
| sctransform | Applied standalone sctransform 0.4.2 vst() to bulk liver counts for PCA-based outlier detection. edgeR TMM/CPM and rank-based testing were separate. | Methods / Human liver bulk RNA-seq analysis |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / scRNA-seq analysis / Human data processing, QC and integration |
| SoupX | Removed ambient RNA using supplied Seurat clusters and manual human-liver annotations, with ALB as a hepatocyte-lineage marker; a separate mouse immune-cell analysis used Csf1r as an MP-lineage marker. | Methods / scRNA-seq analysis / Human biopsy scRNA-seq analysis |

XML SHA-256: `d647fee1d2623c8d4c58ec1d36b7116037e311add277e5f5a258a1ed2a502593`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P088: Genome-wide association study reveals mechanisms underlying dilated cardiomyopathy and myocardial resilience

Nature Genetics · 2024-11-21 · [DOI](https://doi.org/10.1038/s41588-024-01975-5) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ANNOVAR | Annotated variants and their LD partners with ANNOVAR through FUMA. The prioritization examined whether lead variants tagged protein-altering coding variants at r² > 0.65. | Methods / Locus definitions, variant annotation and gene prioritization / Functional mapping and annotation processing and annotation |
| CAUSE | Tested selected exposure-to-DCM and DCM-to-outcome pairs after discovery and MR-Egger filtering. CAUSE 1.2.0 estimated nuisance parameters from one million random markers and compared causal and sharing models at exposure P < 0.001 after LD pruning at r² < 0.0005 over 10 Mb. | Methods / MR for DCM |
| CellBender | Reused published DCM-versus-control differential-expression results derived from CellBender-adjusted counts, requiring adjusted two-sided P below 0.05 and absence of the published background-contamination flag for that source dataset. | Methods / Single-cell expression and DE |
| coloc | Shared-signal colocalization analysis. | Methods / Locus definitions, variant annotation and gene prioritization / MR and colocalization for eQTLs and pQTLs |
| DESeq2 | Reported DESeq2 1.20.0 for cardiac cell-type analyses. The checked supplement describes DESeq2 normalization of donor/cell-type pseudobulk counts after edgeR filtering, followed by limma-voom tests for cell-type programs and DCM-versus-control differences. Disease testing used disease and sex covariates with BH correction. | Code availability |
| FUMA | Used FUMA 1.6.1 for GWAS-DCM and MTAG-DCM locus analysis with lead P < 5e-8, r-squared < 0.05, a 1000 Genomes Phase 3 European reference and 1 Mb locus merging; used its MAGMA 1.08/GTEx 8 and ANNOVAR annotation. GENE2FUNC tested 63 prioritized genes against Ensembl 102 protein-coding background with at least two overlaps and two-stage BKY adjusted one-sided P < 0.05. | Methods / Locus definitions, variant annotation and gene prioritization / Functional mapping and annotation processing and annotation |
| g:Profiler | Functional gene-set enrichment. | Methods / Gene set enrichment analyses |
| LDSC | Used for SNP heritability estimation. | Methods / Heritability and genetic correlations |
| MAGMA | Computed gene-level associations with MAGMA1.10 using European1000Genomes Phase3 LD, then supplied those results to PoPS0.2 feature-based prioritization for18383 genes. | Methods / Locus definitions, variant annotation and gene prioritization / Polygenic priority score |
| METAL | GWAS meta-analysis. | Methods / GWAS meta-analyses |
| MTAG | Screened DCM, NICM, HCM and eight left-ventricular MRI GWASs for genetic correlation. Selected Ecc and indexed LV end-systolic volume from two clusters with positive rg>0.7, then combined them with DCM in a three-trait MTAG 1.0.8 run using default parameters. Reported maxFDR 0.03 and an approximately 73% effective-sample-size increase for DCM. | Methods / Multitrait analyses |
| PLINK 2 | Used for LD-based variant selection. | Methods / Locus definitions, variant annotation and gene prioritization / MR and colocalization for eQTLs and pQTLs |
| PoPS | Effector-gene prioritization using polygenic features. | Methods / Locus definitions, variant annotation and gene prioritization / Polygenic priority score |
| REGENIE | Ran NICM and stricter NI-DCM case-control GWAS with REGENIE in FinnGen, UKB and MGB after biobank-specific ICD definitions and heart-failure exclusions from controls. | Methods / GWAS for dilated cardiomyopathy |
| Seurat | Used for expression normalization. | Methods / Single-cell expression and DE |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Methods / Locus definitions, variant annotation and gene prioritization / MR and colocalization for eQTLs and pQTLs |
| UCSC liftOver | Converted GWAS summary-statistic coordinates to GRCh38 where needed before METAL fixed-effect meta-analysis of DCM/NICM datasets. | Methods / GWAS meta-analyses |

XML SHA-256: `9a809b741a416b28a354287c263b3662ef5137e6e616b1855b999b9355534623`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P089: Noncoding mutations cause super-enhancer retargeting resulting in protein synthesis dysregulation during B cell lymphoma progression

Nature Genetics · 2023-12-04 · [DOI](https://doi.org/10.1038/s41588-023-01561-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703697/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | SORP FACSAria instrument-associated live/singlet fluorescence analysis in overexpression experiments. | Methods / Generation of Exosc10-overexpressing SUDHL10 cells |
| AlphaFold | Extended Data Fig. 8g attributes ZCCHC7 and PAPD5 models to AlphaFold. It identifies the MTR4 and RNA coordinates as PDB 7S7B in the same illustration. | Main / DHL-specific mutations occur within SE-embedded promoters / PAX5/ZCCHC7 alterations affect pre-rRNA processing |
| Arriba | The authors mapped RNA-seq with STAR 2.7.3a, called RNA-supported fusions using Arriba 2.3.0, and checked them in IGV. Extended Data Fig. 7b reports PVT1–ZCCHC7 in SUDHL6 and CD274–ZCCHC7 in RCK8. Panel c describes three primary DLBCL RNA-supported rearrangements. | Methods / Additional software used |
| BEDTools | The authors assigned genome annotation to BEDTools among the tools used in their RNA-seq analysis. | Methods / Additional software used |
| BWA | BWA mapped cleaned whole-genome reads to hg38. SAMtools then sorted the alignments by coordinate. | Methods / Preprocessing of WGS data |
| clusterProfiler | Used clusterProfiler for gene set enrichment analysis in the study’s additional-software workflow. | Methods / Additional software used |
| fastp | Used fastp v0.23 for WGS preprocessing, removing adapters and reads with over 40% Q<15 bases, then retaining clean reads of at least 45 bp before BWA/SAMtools/Picard. | Methods / Preprocessing of WGS data |
| featureCounts | The software methods name featureCounts 2.0.0 for measuring gene expression after STAR alignment. | Methods / Additional software used |
| Integrative Genomics Viewer (IGV) | Manually screened default-filtered Manta structural-variant calls involving BCL2 and MYC using Integrative Genomics Viewer v2.7.2. | Methods / Structural variant (SV) identification |
| Manta | Structural variant detection. | Methods / Structural variant (SV) identification |
| Picard | Marked duplicates in coordinate-sorted, human-aligned reads to prepare BAMs for mutation identification. | Methods / Preprocessing of WGS data |
| ProteinPaint | Genomic result and molecular-data visualization. | Methods / Additional software used |
| SAMtools | BWA aligned the reads to hg38 and SAMtools sorted them by coordinate before Picard duplicate marking. | Methods / Preprocessing of WGS data |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Additional software used |
| WGCNA | Weighted coexpression networks and modules. | Methods / Identification of potential ER gene pairs in the B cell lymphoma genome |

XML SHA-256: `797f72ef972809efe0e2165df2e1b17c3e883e9ddbc7451c15e9573fa77fadd9`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P090: Genome-wide association analysis provides insights into the molecular etiology of dilated cardiomyopathy

Nature Genetics · 2024-11-21 · [DOI](https://doi.org/10.1038/s41588-024-01952-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631752/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PheWAS R package | The authors tested polygenic-score associations across UK Biobank phenotypes with PheWAS in R 4.0.3. They mapped diagnosis codes to phecodes and used covariate-adjusted logistic regression. | Methods / Phenome-wide association study |
| ANNOVAR | Combined the dilated cardiomyopathy GWAS and MTAG credible sets, then used ANNOVAR and Open Targets Genetics to annotate nearest genes, genic functions and CADD Phred scores. | Methods / Functionally informed fine-mapping of genomic loci |
| CellChat | Used CellChatv1.0 with default settings in R4.0.3 to infer cell-type communication in DCM/control single-nucleus data from the curated ligand-receptor database and law-of-mass-action model; endocardial cells were distinguished from other endothelial cells. | Methods / Pathway enrichment analysis of effector genes, DEGs and intercellular communication in DCM single-nucleus transcriptomics |
| coloc | Shared-signal colocalization analysis. | Methods / Colocalization with gene expression |
| edgeR | Count-based differential expression analysis. | Methods / Tissue, cell type and cell state heritability enrichment |
| GCTA | Used for genetic association analysis; conditional or joint association analysis. | Methods / ABC model / Conditional GWAS analysis |
| g:Profiler | Functional gene-set enrichment. | Methods / Pathway enrichment analysis of effector genes, DEGs and intercellular communication in DCM single-nucleus transcriptomics |
| LDAK | SNP heritability and polygenic modelling. | Methods / SNP-based heritability estimation |
| LDSC | Used for cross-trait genetic correlation. | Methods / Discovery GWAS and multitrait analysis of GWAS |
| METAL | GWAS meta-analysis. | Methods / Discovery GWAS and multitrait analysis of GWAS |
| MTAG | Combined the primary DCM GWAS with cardiac-MRI GWASs selected by absolute genetic correlation \|rg\|>0.7 after separate LDSC screening of ten traits. The paragraph explicitly reports MTAG 1.0.8 and maxFDR 2.7%. | Methods / Discovery GWAS and multitrait analysis of GWAS |
| MultiXcan | Joint tissue predicted expression association. | Methods / Transcriptome-wide association study |
| PLINK | Genotype QC, association, relatedness, LD or score calculations. | Methods / Polygenic risk score generation and testing |
| PolyFun | The authors used precomputed per-SNP priors derived from 15 UK Biobank traits for their GWAS and MTAG analyses. SuSiE 0.11.92 used European-ancestry LD from 10,000 UK Biobank participants, up to five causal effects and 95% credible sets. | Methods / Functionally informed fine-mapping of genomic loci |
| PoPS | Effector-gene prioritization using polygenic features. | Methods / Functionally informed fine-mapping of genomic loci / Prioritization of effector genes at DCM loci |
| PRS-CS | Inferred dilated-cardiomyopathy PRS weights with PRS-CS-auto and a European 1000 Genomes phase3 LD panel after UKB-excluded GWAS/MTAG analysis; PLINK1.9 applied the resulting SNP weights. | Methods / Polygenic risk score generation and testing |
| REGENIE | Used REGENIE 3.2.4 whole-genome predictors and conditional PTV burden tests for binary cardiomyopathy/heart-failure and quantitative CMR outcomes. PTV MAF < 0.001; UKB required MAC >=20 for binary and >=3 for quantitative traits, GeL >=3; binary tests used Firth correction. | Methods / ABC model / Rare variant gene-based association testing |
| SKAT | Rare-variant sequence-kernel association. | Methods / ABC model / Rare variant gene-based association testing |
| SKAT-O | Adaptive burden/kernel rare-variant testing. | Methods / ABC model / Rare variant gene-based association testing |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / Functionally informed fine-mapping of genomic loci |

XML SHA-256: `9134de1e47ed25c8ca3033729d6b60846a95603b762996d6aac9d2ef4926c3ca`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P091: Saturation mutagenesis identifies activating and resistance-inducing FGFR kinase domain mutations

Nature Genetics · 2025-12-08 · [DOI](https://doi.org/10.1038/s41588-025-02431-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807871/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | Extended Data Fig. 4 explicitly attributes a structure prediction to AlphaFold2. | Extended Data Fig. 4 caption |
| AlphaMissense | Compared AlphaMissense scores with FGFR functional enrichment. The scores correlated negatively with depleted variants and only weakly positively with enriched variants. | Results / Prediction scores are insufficient to classify FGFR mutations |
| REVEL | Compared REVEL scores with median enrichment in the FGFR functional screen. Enriched variants showed only a weak positive correlation with the score. | Results / Prediction scores are insufficient to classify FGFR mutations |
| BWA | The authors used Galaxy’s BWA-MEM mapping step to align trimmed sequencing reads to the corresponding wild-type FGFR reference segment. | Methods / NGS analysis |
| Cutadapt | When human FGFR targets shared an index, the authors used Cutadapt to split the merged reads according to custom target adapters. Matched sequences were kept intact and each adapter group was written to a separate file before mapping. | Methods / NGS analysis |
| FastQC | Reviewed each sample from one sequencing run in Galaxy before trimming forward reads and merging the pairs. | Methods / NGS analysis |
| FLASH | In the Galaxy NGS workflow, applied Trimmomatic HEADCROP 10 to the forward read only, then merged that trimmed forward read and the reverse read using FLASH with minimum overlap 10, maximum overlap 200 and maximum mismatch density 0.25. Cutadapt demultiplexing, BWA-MEM mapping, Samtools formatting and custom R/Excel variant-frequency/enrichment calculations followed. | Methods / NGS analysis |
| SAMtools | SAMtools calmd represented reference-matching bases as equals signs. The resulting BAM alignments were exported to SAM with view for later R analysis. | Methods / NGS analysis |
| Trimmomatic | In Galaxy, removed ten bases from the start of forward reads with HEADCROP10, then merged the trimmed forward and original reverse reads using FLASH: overlap10-200bases and maximum mismatch density0.25. | Methods / NGS analysis |

XML SHA-256: `7cf39be32673b003d9402dafbb2b43027233f9b4fb31c07518b564b0e1f682cb`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P092: Single-cell analysis of chromatin accessibility in the human intestine identifies regulatory programs and clarifies genetic associations in Crohn’s disease

Nature Genetics · 2026-09-25 · [DOI](https://doi.org/10.1038/s41588-026-02755-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649587/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| msigdbr | The authors retrieved H, C2 and C5 with msigdbr 7.5.1. Their code selected gs_name and entrez_gene as TERM2GENE for clusterProfiler GSEA of topic-specific gene scores. | Methods / Topic modeling and pathway enrichment |
| dreamlet | Aggregated intestinal chromatin-accessibility counts and fitted peak-by-cell-cluster models comparing inflammation conditions with age and sex covariates. | Methods / Pairwise DAR identification between different inflammation conditions |
| ArchR | ArchR created 500 bp tile and gene-score matrices, scored doublets after filtering at 5,000 fragments and TSS enrichment 6, and supported iterative LSI, clustering, RNA label transfer, pseudobulk peak calling, marker peaks, motif enrichment, footprints, peak-promoter coactivity and insertion counts for downstream caQTL mapping. | Methods / ScATAC data preprocessing and data analysis |
| Cell Ranger | Aligned scATAC-seq reads with Cell Ranger ATAC; the paragraph points to a Supplementary Note for preprocessing details. | Methods / ScATAC data preprocessing and data analysis |
| chromVAR | Reported per-cell chromVAR-style TF activity scores through ArchR addDeviationsMatrix after CisBP motif annotation with addMotifAnnotations and accessibility/GC-controlled background preparation with addBgdPeaks. Aggregated cells by type, location and inflammation and correlated integrated gene scores with TF activity; prioritized positive regulators and separately tested motif enrichment by a hypergeometric test. | Methods / TF motif enrichment |
| clusterProfiler | Called GSEA on topic-specific gene scores built from distance-weighted chromatin accessibility and normalized by the weights’ L2 norm, using MSigDB Hallmark, curated C2 and ontology C5 collections retrieved with msigdbr 7.5.1. | Methods / Topic modeling and pathway enrichment |
| DESeq2 | Used DESeq2 varianceStabilizingTransformation on read counts to visualize accessibility at significant caQTLs with box plots. | Methods / CaQTL calling |
| Eagle | Combined GLIMPSE2 and Eagle to infer individual genotypes from single-cell ATAC-seq reads. | Methods / Genotyping and quality control |
| GLIMPSE | Low-coverage sequence genotype imputation. | Methods / Genotyping and quality control |
| GSEA | Ranked gene-set enrichment. | Methods / Topic modeling and pathway enrichment |
| MACS | Called MACS2 peaks through ArchR pseudobulk/reproducible-peak functions, merged peaks iteratively within each cell type and then across cell types, and annotated categories from summit positions. | Methods / Accessible chromatin peak calling |
| mashr | The reviewed Supplementary Note specifies mashr0.2.79, effects Pi-0.5 and SE=abs(beta/sqrt(Chi-square)). Complete finite cell-type tests define fitting; strong rows have FDR<10% in any cell type and two million remaining pairs form random controls. Queries use the minimum-q SNP per peak. Missing query effects/SE are explicitly 0/1e-6. Downstream RASQUAL effect correlations and motif/Spearman/BH steps are separate. | Methods / MashR |
| PLINK | Used for LD-based variant selection; genetic association analysis. | Methods / Functional annotation and prioritization of fine-mapped SNPs |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / Statistical fine-mapping |
| UCSC liftOver | Mapped the union of chromatin-accessibility peaks from hg38 to hg19, then extended peak regions1000bp on both sides for SNP annotations used in stratified LDSC. | Methods / Heritability enrichment |

XML SHA-256: `d0274e977260abcc52aecd4abe6f0e8b8901a5948beae068b28661a402dd5126`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P093: Consensus prediction of cell type labels in single-cell data with popV

Nature Genetics · 2024-11-20 · [DOI](https://doi.org/10.1038/s41588-024-01993-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631762/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| CellTypist | Reference-based cell-type classification. | Methods |
| Harmony-PyTorch | The authors used harmony.harmonize to embed query and reference cells jointly, followed by a kNN label classifier. They describe this GPU-enabled option as an addition to popV and explicitly limit its use across the manuscript. | Methods |
| popV | The authors mapped queries to reference labels with eight predictors, including three harmonized nearest-neighbor methods. They compared majority voting with Cell Ontology aggregation of OnClass predictions and used the agreement score to flag uncertain annotations. | Methods |
| Scanpy | Single-cell expression processing and analysis. | Methods |
| scArches | Single-cell reference transfer. | Methods / Model parameters / scVI |
| scVI | Used scvi-tools 1.0.3 in popV: scVI embeddings for downstream kNN and scANVI reference/query label prediction, with pretrained reference mappings through scArches. Reported scVI settings include dropout 0.05, three layers,20 latent variables, NB likelihood, encoded covariates, layer normalization on both networks and 20 KL-warmup epochs. | Methods |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Model parameters / Seurat label transfer |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Model parameters |

XML SHA-256: `0a78b34e5fe4c639ecae089b6c3b4b31a82b993a03d669827ce1c1651ef6a4b9`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P094: Atlas of cell types and regulatory elements underlying human facial diversity

Nature Genetics · 2026-09-24 · [DOI](https://doi.org/10.1038/s41588-026-02748-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649600/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Cell Ranger | Used Cell Ranger ARC with reported default settings to align joint snRNA/ATAC data to human hg38 and obtain modality count matrices and fragment files. | Methods / Preprocessing and normalization of joint snRNA/ATAC–seq data |
| CellTypist | Reference-based cell-type classification. | Methods / Visium and Stereo-seq sample preparation and data analysis |
| cisTarget | Supplied precomputed human cisTarget ranking and score databases plus the SCENIC+ motif collection to the SCENIC+ eGRN pipeline with a2Mb search space on each side of gene TSSs. | Methods / SCENIC+ |
| GenomicRanges | Used GenomicRanges subsetByOverlaps() and findOverlaps() to intersect accessible or linked peaks with SNPs and other regulatory datasets after hg38 coordinate harmonization. | Methods / Downstream multi-omic analysis and visualizations |
| Harmony | The authors corrected PCs with Harmony before constructing the neighbourhood graph, clustering with Leiden and visualizing the single-cell data. | Methods / Processing of scRNA-seq |
| IRanges | Used IRangesv2.40.0 with GenomicRanges overlap functions for regulatory-interval comparisons after lifting datasets to hg38. | Methods / Downstream multi-omic analysis and visualizations |
| Leiden | Clustered Harmony-corrected RNA neighborhoods and separately clustered graph embeddings for spatial-code analysis. | Methods / Spatial codes analysis |
| pycisTopic | Single-cell ATAC pseudobulk peaks and latent-Dirichlet-allocation topic modelling. | Methods / SCENIC+ |
| rtracklayer | Converted regulatory and association coordinates to hg38 with liftOver. The authors’ White facial GWAS notebook retains one-result SNPs and left-joins by rsID. | Methods / Downstream multi-omic analysis and visualizations |
| Scanpy | Single-cell expression processing and analysis. | Methods / Processing of scRNA-seq |
| SCENIC+ | Multiomic regulatory-network tools and motif reference resources. | Methods / SCENIC+ |
| Scrublet | Called doublets independently per sample with Scrublet score threshold 0.15 before joining 295141 cells and subsequent normalization, regression and Harmony. | Methods / Processing of scRNA-seq |
| sctransform | Applied SCTransform and PCA in the merged Seurat RNA workflow, which also describes NormalizeData/ScaleData and a literal nFeature_RNA less-than-1000 AND less-than-5000 filter. | Methods / Preprocessing and normalization of joint snRNA/ATAC–seq data |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Preprocessing and normalization of joint snRNA/ATAC–seq data |
| Signac | Used Signac 1.14.0 with Seurat 5.0 for preprocessing and normalization of joint snRNA/ATAC-seq count matrices produced by Cell Ranger ARC. | Methods / Preprocessing and normalization of joint snRNA/ATAC–seq data |
| Space Ranger | The article attributes Visium read processing to Space Ranger. It used normalized raw counts for GWAS enrichment and restricted denoised counts to neighborhood graphs and spot clustering. | Methods / Visium and Stereo-seq sample preparation and data analysis |
| Squidpy | Spatial neighborhood and expression analysis. | Methods / Spatial codes analysis |
| Tangram | Three author notebooks map marker-selected single-cell reference clusters to Visium spots for 500 epochs and project the cleaned cell-type labels. The reference came from the same sample when available. | Methods / Visium and Stereo-seq sample preparation and data analysis |
| tradeSeq | The modified COMMOT routine used tradeSeq to fit counts against receiver signals, test individual genes and obtain scaled smoothers. The authors used those curves to identify positive gene activation across samples. | Methods / Visium and Stereo-seq sample preparation and data analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Developmental trajectory inference from scRNA-seq data |
| COMMOT | Inferred intercellular signaling from spatial expression. The paper localized PDGF activity, ranked predicted neuronal recipients and pathways, and displayed NRG and PTN direction fields. Its downstream analysis used tradeSeq to rank pathway-associated genes. | Methods / Visium and Stereo-seq sample preparation and data analysis |
| Palantir | Used Palantir to obtain a multiscale diffusion space after PCA of the count-matrix subset containing1,500 highly variable genes, then generated an embedding from that space. The described principal trees and cell pseudotime were fitted downstream with scFates. | Methods / Developmental trajectory inference from scRNA-seq data |
| scFates | Fitted scFates tl.tree SimplePPT trees in two stages: a200-node tree on harmonized nose/jaw UMAP space with method=ppt,sigma=0.5,lambda=100 and Euclidean distance, and a3,000-node tree for each sample on diffusion space with sigma=0.0005,lambda=200 and Euclidean distance. Pseudotime was obtained as tree distance from selected roots and projected to cells through the soft cell-to-node assignment matrix R. | Methods / Developmental trajectory inference from scRNA-seq data |
| SAW | Processed Stereo-seq reads with the SAW pipeline for mapping, expression counting and cell segmentation. Stereopy conversion to h5ad, CellTypist label transfer and COMMOT communication inference were performed as subsequent, distinct stages. | Methods / Visium and Stereo-seq sample preparation and data analysis |
| Stereopy | After SAW mapping, counting and segmentation, the authors used Stereopy to convert facial Stereo-seq data to H5AD. Their notebook reads eight tissue GEF sections at bin sizes 30 and 50, takes a raw checkpoint and writes AnnData. They subsequently used CellTypist for annotation and COMMOT for communication inference. | Methods / Visium and Stereo-seq sample preparation and data analysis |

XML SHA-256: `ebd1e6a9559b288607109df25a9ef952fa78b93f938a81cb3f954c7678a8af35`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P095: Personal transcriptome variation is poorly explained by current genomic deep learning models

Nature Genetics · 2023-11-30 · [DOI](https://doi.org/10.1038/s41588-023-01574-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703684/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Applied consensus to SNVs to construct both personal haplotypes around transcription start sites for expression prediction. For the negative-strand Xpresso window, the authors extracted an asymmetric interval and reverse-complemented the resulting sequence. | Methods / Constructing personalized input sequences |
| SAMtools | SAMtools extracted a strand-dependent genomic interval near each transcription start site before BCFtools applied variants. Negative-strand sequences were reverse complemented. | Methods / Constructing personalized input sequences |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / QTL effect direction classification |

XML SHA-256: `bc4b0bc8bde6e9a1ab0b70d6e4befeb1e91943bfe86a03c342b69a0ced96e2f4`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P096: A temporal cortex cell atlas highlights gene expression dynamics during human brain maturation

Nature Genetics · 2024-11-20 · [DOI](https://doi.org/10.1038/s41588-024-01990-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631765/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BayesSpace | Used seven PCs and eight clusters to infer six subspots per Visium spot, then fit gene-specific XGBoost models. The paper reports 100000 iterations and 10000 burn-in. Both archived scripts use 10000 and 1000 across four samples. | Methods / BayesSpace analysis of Visium datasets |
| Loupe Browser | Used the Loupe 4.0 wizard on H&E images before cortical Visium counting. | Methods / Visium read alignment and gene expression quantification |
| cell2location | Spatial cell-type deconvolution. | Methods / cell2location analysis of Visium datasets |
| Cell Ranger | Used Cell Ranger count v6.1.1 to align snRNA FASTQs to GRCh38, quantify gene expression with introns included and automatically filter very low-UMI background barcodes. | Methods / snRNA-seq read alignment and gene expression quantification |
| DESeq2 | Used DESeq2 1.40.1 for age-dependent single-nucleus expression analysis. The supplement sums raw counts by cluster/sample, collapses technical replicates, filters genes expressed in>10% of nuclei and uses design single_cell_chemistry+age_group with a Wald test and BH adjustment. Positive fold changes indicate paediatric expression. | Methods / DESeq2 age-dependent differential gene expression analysis of snRNA-seq datasets |
| DoubletFinder | Single-cell doublet detection. | Methods / snRNA-seq quality control |
| g:Profiler | Functional gene-set enrichment. | Methods / Pathway enrichment analysis of snRNA-seq datasets |
| GSEA | Ranked gene-set enrichment. | Methods / Pathway enrichment analysis of snRNA-seq datasets |
| NS-Forest | Selected NS-Forest marker genes for anchor-based integration comparisons against random anchor choices. | Methods / NS-Forest machine learning marker analysis of snRNA-seq datasets |
| Scrublet | Combined dataset-tuned Scrublet 0.0.2, DoubletDecon 1.1.5 and DoubletFinder 3 calls: removed all DoubletFinder calls or the intersection of DoubletDecon and Scrublet calls. | Methods / snRNA-seq quality control |
| sctransform | Repeated SCTransform and integration using NS-Forest-selected marker anchors versus random anchors for comparison. | Methods / NS-Forest machine learning marker analysis of snRNA-seq datasets |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / snRNA-seq quality control |
| Space Ranger | Used Loupe's alignment wizard with H&E images, then aligned FASTQs against GRCh38, detected tissue and fiducials, and counted barcodes and UMIs with count. Matrices fed cell2location and BayesSpace. | Methods / Visium read alignment and gene expression quantification |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / snRNA-seq data normalization, integration and clustering |

XML SHA-256: `bdf8a7d606e062789c6bd24ca84dcc7c8bc02b0271255e367f45d220d57369f9`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P097: A genome-wide association study of mass spectrometry proteomics using a nanoparticle enrichment platform

Nature Genetics · 2025-11-27 · [DOI](https://doi.org/10.1038/s41588-025-02413-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695657/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Biostrings | After DIA-NN quantification, the authors used Biostrings to align peptides to their corresponding protein sequences and related peptide coverage to detection rates across samples. | Methods / Peptide mapping |
| BCFtools | Filtered imputed build-37 genotypes to biallelic variants and standardized variant names with 1.16. PLINK2 performed subsequent genotype and sample filters. | Methods / Genotyping |
| coloc | Shared-signal colocalization analysis. | Methods / Replication |
| DIA-NN | Data-independent acquisition proteomic quantification. | Methods / Proteomics |
| Minimac | Received chromosome-wise GRCh37 VCF genotypes for1, 980 Tarkin participants previously imputed using Minimac3 without indels, and performed subsequent biallelic selection, BCFtools naming and PLINK2 sample/variant QC. | Methods / Genotyping |
| PLINK | Used PLINK v.1.90b7.1 --linear to associate residualized, inverse-normal protein levels with genotypes in 1260 samples, excluding missing data points. The source separately describes lead selection, LD clumping and iterative conditional association. | Methods / Genome-wide association |
| PLINK 2 | Filtered Tarkin genotypes using PLINK2 v.2.00a5LM with --geno 0.1, --mac 10, --maf 0.05 and --hwe 1E-15. The 1260-sample proteomics subset was further filtered with --maf 0.05, --hwe 1E-6 and --geno 0.02; the first ten PCs were computed with --pca. | Methods / Genotyping |
| SHAPEIT | Reported QMDiab Omni2.5 array processing with SHAPEIT and 1000 Genomes phase3 haplotypes, described in the paper as imputation. Genotypes were available for 325 samples with proteomics data. | Methods / Genotyping |

XML SHA-256: `c2fc5b55fb192193520c907287ad57fec48a06a6d0e5aca760cb5f25c25f7e79`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P098: Divergent medulloblastoma chromatin states disclose KDM2B as a selective dependency

Nature Genetics · 2026-09-24 · [DOI](https://doi.org/10.1038/s41588-026-02745-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649585/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | BamToBed supplied initial alignment intervals. In a separate analysis, grouped chromatin-state BED files were converted to bedGraph with genomeCoverageBed and divided by the number of samples. | Methods / Chromatin segmentation |
| Cytoscape | The authors imported node and edge tables into Cytoscape 3.9 for Gene Ontology biological processes from their ten highest-ranked clusters. Edges connected terms with Jaccard similarity greater than 0.5. Edge width encoded similarity, and larger nodes indicated stronger enrichment by adjusted P value. | Methods / Functional annotation and pathway enrichment |
| DAVID | DAVID 6.8 grouped enriched Gene Ontology biological-process terms for 666 Group 4 medulloblastoma genes with bivalent enhancers. The authors ranked the clusters, displayed the top ten and followed expression of the resulting neurogenesis genes after KDM2B inhibition. | Methods / Functional annotation and pathway enrichment |
| deepTools | Used deepTools3.5.0 bamCoverage for browser tracks and reference-point promoter profiles overTSS±5kb with skipZeros disabled. State bedGraphs were divided by sample number to represent chromatin-state percentages. | Methods / Genomic coordinates and gene annotation |
| DESeq2 | Used DESeq2 1.40.2 median-of-ratios normalization, pairwise two-sided Wald tests, BH correction and fold-change shrinkage, with adjusted P<0.05 and absolute log2FC>1 selection. Used VST across all samples for individual-gene comparisons. | Methods / Gene expression analysis |
| Enrichr | Gene-set enrichment. | Methods / Functional annotation and pathway enrichment |
| GSEA | Ranked gene-set enrichment. | Methods / Identification of Group 4 EnhBiv and Group 3 ReprPC signature genes |
| gseapy | Reported GSEApy1.1.3 enrichment of regulators in Group4 EnhBiv-enriched promoters using human-relevant ChEA regulator-target associations, with a two-tailed hypergeometric test and FDR correction. | Methods / Identification of Group 4 EnhBiv and Group 3 ReprPC signature genes |

XML SHA-256: `49f9874fb22a1e420c6cfbf330d7623514fe91d1d983d9dcc8940967836b7214`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P099: A global view of aging and Alzheimer’s pathogenesis-associated cell population dynamics and molecular signatures in human and mouse brains

Nature Genetics · 2023-11-30 · [DOI](https://doi.org/10.1038/s41588-023-01572-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703679/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| bcl2fastq | Converted base calls to FASTQ and demultiplexed them with bcl2fastq 2.19.0.316 while allowing one mismatched barcode base. | Methods / Data processing for EasySci-ATAC |
| BEDTools | Peak summits were expanded by 250 bp to either side and merged with BEDTools after score filtering. | Methods / Differential accessible peak analysis |
| cell2location | Spatial cell-type deconvolution. | Methods / Integration analysis with external datasets and to locate the spatial distributions of main cell types and subtypes |
| Cell Ranger | Processed subsampled commercial 10x Chromium data with Cell Ranger as the comparator in an EasySci-RNA detection-depth benchmark. | Methods / Computational procedures for processing EasySci-RNA libraries |
| chromVAR | Used chromVAR1.16.0 with cisBP motif sets from chromVARmotifs0.2.0. For main cell types, subsampled5000 cells and used Signac RunChromVAR, rescaled per-cell deviations to0–10, aggregated by type and correlated scaled motif activity with TF expression. For subclusters, retained peaks present in>20 cells and cells with>500 peak reads, resized peaks to500bp, scanned with motifmatchr1.16.0 and called computeDeviations before the reported rescaling/aggregation/correlation. | Methods / Transcription factor motif analysis |
| HTSeq | Used custom Python scripts with the HTSeq package to build peak-by-cell accessibility matrices. A peak was accessible in a cell when at least one read overlapped it. The paper describes both a merged peak-set benchmark and cell-type peak sets extended from summits. | Methods / Data processing for EasySci-ATAC |
| LDSC | SNP heritability, genetic correlation or functional partitioning. | Methods / LDSC analysis |
| Louvain | Clustered mouse brain RNA profiles and subclusters, then used Seurat Louvain on a joint-embedding UMAP for ATAC annotation and purity filtering. | Methods / Cell clustering and annotation analysis |
| MACS | Called per-cell-type pseudobulk ATAC peaks with MACS2 2.1.1 using no model, extension 200, shift -100 and q-value 0.05. Applied a score-per-million cutoff of 1.3, extended summits by 250 bases, merged peaks and constructed an HTSeq accessibility matrix. | Methods / Differential accessible peak analysis |
| Monocle | Used Monocle 2 differentialGeneTest for gene/exon and accessibility comparisons, age/AD analyses with sex covariates, subtype fraction likelihood-ratio tests, and human AD/control expression comparisons; populations and significance/effect/expression filters differ by analysis. | Methods / Cell clustering and annotation analysis |
| Scrublet | Used Scrublet for doublet removal after RT-primer-aware cell merging and quality filtering in a large single-cell dataset. | Methods / Cell clustering and annotation analysis |
| Seurat | Used for cell clustering; cell annotation. | Methods / Cell clustering and annotation analysis |
| Signac | Used Signac 1.7.0 RunTFIDF and RunSVD for peak-count LSI and used dimensions 2–30 for UMAP. The motif workflow used chromVAR 1.16.0 with cisBP-derived motifs and Signac processing. | Methods / Differential accessible peak analysis |
| SnapATAC2 | The authors used SnapATAC2 1.99.99.3 to preprocess mouse EasySci-ATAC and report discarding cells with fewer than 1,500 fragments and TSSe below 2. They describe a separate iterative clustering procedure for doublets and scJoint for RNA-informed cell labeling. | Methods / Cell filtering, clustering and annotation for EasySci-ATAC |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Computational procedures for processing EasySci-RNA libraries |
| Trim Galore | After custom EasySci barcode and adapter extraction, applied an additional default TrimGalore step described as removing poly-A sequence and low-quality bases before STAR mapping, duplicate handling and cell assignment. | Methods / Computational procedures for processing EasySci-RNA libraries |
| UCSC liftOver | Mapped human GWAS SNP coordinates to the mouse genome before annotating overlap with cell-type and microglia-subcluster differential-accessibility peaks for LDSC. | Methods / LDSC analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Cell subclustering analysis |

XML SHA-256: `eb2af1feea6cbbccd75e0e99e1a39b2be97ea787209a11a517023a41e02429d5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P100: Spatially resolved multi-omics of human metabolic dysfunction-associated steatotic liver disease

Nature Genetics · 2025-11-24 · [DOI](https://doi.org/10.1038/s41588-025-02407-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695644/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| tidygraph | The figure notebook wraps the directed, vertex-attributed igraph in tidygraph::as_tbl_graph before ggraph draws the regulatory network. | Archived LAMs functional analysis notebook |
| ggraph | ggraph 2.1.0 drew the final regulatory graph. The notebook requests an igraph Fruchterman–Reingold layout and maps regulatory importance onto edge width. | Methods / Computational analysis / Analysis of GRNs |
| igraph | After upstream network inference, igraph 2.0.3 constructed the final directed regulator-to-target graph. The authors' notebook provides edge importance and vertex attributes before visualization. | Methods / Computational analysis / Analysis of GRNs |
| AUCell | The human liver study used pyscenic aucell with default parameters within pySCENIC 0.12.1. It scored motif-pruned regulon activity per cell following sampling by broad cell type. It subsequently compared regulons and computed cell-type specificity. | Methods / Computational analysis / Analysis of GRNs |
| cell2location | Spatial cell-type deconvolution. | Methods / Computational analysis / Spatial mapping of cell types in Visium ST using cell2location |
| CellChat | Used CellChat2.1.2 ligand-receptor communication inference to supply unique interactions/flows for downstream FlowSig0.1.2 analysis. | Methods / Computational analysis / Identifying differentially flowing signal variables |
| CellPhoneDB | Used CellPhoneDB5.0.0 for scRNA-seq cluster interactions, requiring all interaction members in at least10% of relevant cells and permuting cell-cluster labels1000times to assess cell-type specificity of ligand–receptor expression means. Visualized pairs atP≤0.01 with CCplotR; spatial communication used COMMOT separately. | Methods / Computational analysis / Cell–cell interaction analysis |
| cisTarget | Used pySCENIC0.12.1 with GRNBoost2 and ctx dropout masking, a1390-human-TF list, v9 human motif-to-TF annotations and the hg38 RefSeq-r80 mc9nr500bp-up/100bp-down ranking database, followed by AUCell. | Methods / Computational analysis / Analysis of GRNs |
| Harmony | Within a Scanpy workflow the authors used 30 Harmony-corrected PCs to build neighbourhoods for Leiden clustering and UMAP. | Methods / Computational analysis / scRNA-seq data processing |
| Leiden | Clustered RNA cells on a ten-neighbor graph built from 30 Harmony-corrected principal components. | Methods / Computational analysis / scRNA-seq data processing |
| Milo | Single-cell neighborhood differential abundance. | Methods / Computational analysis / Differential abundance analysis |
| Scanpy | Single-cell expression processing and analysis. | Methods / Computational analysis / scRNA-seq data processing |
| SCENIC | Single-cell regulatory network inference. | Methods / Computational analysis / Analysis of GRNs |
| Scrublet | Used default Scrublet during Scanpy 1.10.3 preprocessing and also manually removed clusters expressing mixed-lineage markers. | Methods / Computational analysis / scRNA-seq data processing |
| Space Ranger | Processed spatial libraries with the stated default settings and the 10x GRCh38 reference. The paper assigned the single-cell libraries to Celescope. | Methods / Computational analysis / Mapping of the gene expression libraries |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Computational analysis / scRNA-seq data processing |
| COMMOT | Applied COMMOT 0.0.3 to spatial liver transcriptomes. Figure 6g and Extended Data Figure 5e show RSPO3–LGR6 sender and receiver signals, respectively, in two MASH F3 biopsies. The single-cell analysis in the same methods paragraph used CellPhoneDB. | Methods / Computational analysis / Cell–cell interaction analysis |
| CCplotR | Visualized CellPhoneDB ligand–receptor pairs with P≤0.01 using CCplotR0.99.3. | Methods / Computational analysis / Cell–cell interaction analysis |

XML SHA-256: `26ab3e5a8e6387851333b9f42f11e590cd4d7f0e73ba15689752650febdd414e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P101: Pangenome analysis reveals genomic variations associated with domestication traits in broomcorn millet

Nature Genetics · 2023-11-30 · [DOI](https://doi.org/10.1038/s41588-023-01571-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703678/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ADMIXTURE | Ran ADMIXTURE 1.3.0 for K=2..15 on 57,930 LD-pruned broomcorn-millet SNPs and compared inferred groups with DAPC, fastSTRUCTURE and STRUCTURE before summarizing four population clusters. | Methods / Phylogeny and population structure |
| ANNOVAR | Used ANNOVAR on the millet SNP VCF and a separate extraction script to obtain 12,816 fourfold-degenerate transversion sites across 516 accessions. | Methods / Phylogeny and population structure |
| Beagle | Imputed missing SNP calls before the millet SNP GWAS on 43 phenotypes; SNP QC used MAF at least 0.05 and missingness at most 0.1. | Methods / SNP-based and PAV-based GWAS |
| BEDTools | The study compared sweep regions obtained from XP-CLR, a nucleotide-diversity ratio and FST using BEDTools. | Methods / Identification of selective sweeps |
| BlastKOALA | KEGG orthology and pathway functional annotation. | Methods / RNA-seq and differential gene expression analysis |
| BWA | SpeedSeq used BWA-MEM to align filtered short reads to the Longmi4 reference. The CPU Juicer workflow separately used BWA for Hi-C data. | Methods / Short-read sequencing, Hi-C sequencing and data processing |
| clusterProfiler | Applied hypergeometric enrichment to GO and KEGG annotations of wild-versus-domesticated millet population DEGs, with P at most 0.05. | Methods / RNA-seq and differential gene expression analysis |
| DESeq2 | Used DESeq2 1.32.0 for wild-versus-domesticated gene-expression differences after featureCounts quantification, with adjusted P<=0.05 and a reported absolute fold-change cutoff>=1.5. | Methods / RNA-seq and differential gene expression analysis |
| featureCounts | Used featureCounts 2.0.1 after Subjunc 2.0.1 mapping to the Longmi4 millet genome; the source describes read counts and FPKM expression. | Methods / RNA-seq and differential gene expression analysis |
| GATK | Called SNPs and indels with UnifiedGenotyper in aligned millet accessions. Applied different SNP and indel filters, including site annotations, allele frequency, depth and clustered SNPs. | Methods / Short-read sequencing, Hi-C sequencing and data processing |
| hifiasm | Assembled HiFi reads from 32 broomcorn millet accessions into raw contigs using hifiasm 0.14.2-r315 with -l2 -u, before separate RagTag 2.0.1 reference anchoring and orientation. | Methods / Long-read sequencing, assembly and quality assessment |
| HISAT2 | Mapped plant RNA-seq evidence to millet genomes with HISAT2 2.1.0 using --min-intronlen 20 --max-intronlen 15000, followed by StringTie2 2.1.7 transcript assembly. | Methods / Gene and transposable element annotation |
| Integrative Genomics Viewer (IGV) | Manually inspected Minimap2-aligned HiFi reads at structural-variant breakpoints with IGV v2.9.2 while evaluating32 accession assemblies at304 loci. | Methods / Long-read sequencing, assembly and quality assessment |
| InterProScan | The authors used InterProScan 5.52-86.0 for functional annotation of protein-coding genes and for GO and Pfam annotations of population differentially expressed genes. KEGG assignments and enrichment testing used separate tools. | Methods / Gene and transposable element annotation |
| IQ-TREE | Inferred a maximum-likelihood population tree for 516 millet accessions using GTR+R10 on 8,164 fourfold-degenerate transversion SNPs. | Methods / Phylogeny and population structure |
| Juicer | Hi-C read processing and contact maps. | Methods / Short-read sequencing, Hi-C sequencing and data processing |
| KofamKOALA | Profile-HMM KEGG orthology annotation. | Methods / RNA-seq and differential gene expression analysis |
| MAFFT | Generated gene-level multiple sequence alignments with 7.475 for in-house Perl estimates of pangenome diversity π, using differential-site count, conserved alignment length and the number of sequence pairs. | Methods / Gene-based pangenome analyses |
| Merqury | Assembly k-mer completeness assessment. | Methods / Long-read sequencing, assembly and quality assessment |
| minimap2 | Used minimap2 2.24-r1122 HiFi alignments to inspect millet structural-variant breakpoints, including manual IGV assessment of 304 loci spanning 3-17 kb. | Methods / Long-read sequencing, assembly and quality assessment |
| PLINK | Used for genetic principal components. | Methods / Phylogeny and population structure |
| RepeatMasker | Annotated plant-genome repeats with RepeatMasker 4.0.9 using -e rmblast -div 40 -norna after RepeatModeler2.0.1 repeat identification and classification. | Methods / Gene and transposable element annotation |
| StringTie | Assembled transcript models from HISAT2 RNA-seq alignments with StringTie2 2.1.7 defaults as transcriptome evidence for MAKER-based genome annotation. | Methods / Gene and transposable element annotation |
| Subjunc | Mapped millet RNA-seq reads to Longmi4 with Subjunc 2.0.1 before featureCounts 2.0.1 quantification. | Methods / RNA-seq and differential gene expression analysis |
| Trimmomatic | Used Trimmomatic0.39 to remove adapters and low-quality sequence from150-base paired-end WGS of516millet accessions before BWA-MEM alignment in SpeedSeq0.0.2. | Methods / Short-read sequencing, Hi-C sequencing and data processing |

XML SHA-256: `ce1d3127ae8ceee02365eba3cae0c946505b733d66ae78d41eaa565177a6a98e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P102: Structural variation reshapes population gene expression and trait variation in 2,105 Brassica napus accessions

Nature Genetics · 2024-11-05 · [DOI](https://doi.org/10.1038/s41588-024-01957-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549052/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Beagle | Imputed and phased variants selected at MAF above 0.05 within each of two Brassica napus subpopulations before GEMMA GWAS. | Methods / GWASs |
| BEDTools | IntersectBed found common regions of ATAC-seq and H3K27ac peaks. The authors excluded regions around genes and assessed overlap with structural variants. | Methods / SV annotation (regulatory effect annotation of eSVs) |
| BWA | BWA-MEM mapped short reads to contigs for Pilon polishing, Hi-C reads to polished contigs for anchoring, and accession reads to the ZS11 reference for variant calling. | Methods / Genome assembling |
| clusterProfiler | Tested GO enrichment of Brassica napus genes regulated by 495 trans-eQTL hotspots using Arabidopsis ortholog-derived GO annotations and FDR 0.01. | Methods / Gene set enrichment analysis on trans-eQTL hotspots |
| coloc | Shared-signal colocalization analysis. | Methods / Colocalization analysis of GWASs and eQTLs |
| GATK | Selected biallelic SNPs and short indels from Sentieon DNAseq calls. VariantFiltration excluded SNPs with QUAL below 30, MQ below 50 or QD below 2. | Methods / SNP/indel calling for B. napus accessions |
| GEMMA | Mixed-model association or variance components. | Methods / GWASs |
| HISAT2 | Mapped cleaned RNA-seq reads to ZS11 with reported HISAT2 2.1.2 defaults before SAMtools filtering of MAPQ<10, nonunique and unmapped reads. | Methods / RNA-seq data analysis |
| Juicer | Hi-C read processing and contact maps. | Methods / Anchoring and validation of B. napus cv. ZY821 assembly |
| MACS | Called Brassica ATAC and histone ChIP peaks with MACS2 2.1.3.3 against accession-specific genomes at effective size 9.6e8. Reported ATAC shift -100, extension 200, literal --board and bedGraph output; ChIP used bedGraph output and the same declared effective size. | Methods / Analyses of ChIP–seq and ATAC–seq |
| Picard | Removed PCR duplicates from reads mapped to two plant genomes before ATAC-seq and ChIP-seq peak calling. | Methods / Analyses of ChIP–seq and ATAC–seq |
| SAMtools | The authors discarded alignments below MAPQ 10. They also excluded nonunique and unmapped reads from RNA-seq. | Methods / SNP/indel calling for B. napus accessions |
| Sniffles | Called long-read structural variants with Sniffles 1.0.7 after NGMLR mapping to ZS11, applied the stated quality/support/size/duplicate filters, and used the Sniffles population-calling workflow after separate SURVIVOR merging. | Methods / SV identification and pan-SV library construction |
| StringTie | Calculated gene or transcript TPM with StringTie 1.3.6 defaults after HISAT2 alignment and separate SAMtools filtering of low-MAPQ, nonunique and unmapped reads. | Methods / RNA-seq data analysis |
| Trimmomatic | Used Trimmomatic0.36 for adapter/low-quality RNA-seq filtering before HISAT2 alignment to ZS11; SAMtools mapping filters preceded StringTie TPM calculation. | Methods / RNA-seq data analysis |

XML SHA-256: `425ec8beaa23c8950a7cdbc6ecc8f51be44208b47b20acfb8e7affecc0bd0a4e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P103: Proteome-wide model for human disease genetics

Nature Genetics · 2025-11-24 · [DOI](https://doi.org/10.1038/s41588-025-02400-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695638/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaMissense | Benchmarked AlphaMissense against popEVE in severity comparisons and case recall. At 50% recall of diagnosed developmental-disorder cases, the corresponding AlphaMissense cutoff flagged 44% of the UK Biobank comparison population. | Results / popEVE captures variant severity and pathogenicity / Recovering cases without overpredicting severity |
| DAVID | The authors used DAVID to identify molecular-function and biological-process terms enriched in known developmental-disorder genes relative to other genes. They retained terms with adjusted P < 0.05 present in at least 10% of known genes and compared 123 novel candidates against them. | Methods / Structural and functional analysis of deleterious mutations / Functional similarity of novel and known DD genes |
| popEVE | The authors calibrated EVE and ESM-1v missense scores against human population variation to compare variant severity across proteins. They used popEVE scores in per-variant and gene-level analyses of de novo variants in severe developmental disorders and reported 123 novel candidate genes. | Methods / Model building / Overview of modeling strategy |
| PyMOL | Calculated listed distances with the PyMOL distance function during manual inspection of resolved experimental structures for highly deleterious popEVE mutations. | Methods / Structural and functional analysis of deleterious mutations / Manual structure analysis |
| REVEL | Compared REVEL with popEVE for distinguishing variants associated with severe early clinical outcomes from variants associated with milder outcomes. | Results / popEVE captures variant severity and pathogenicity / Distinguishing pathogenic variants based on phenotype severity |
| Ensembl VEP | Variant consequence annotation. | Methods / Human variation data |

XML SHA-256: `5995c0b15ea643adfbc7123beb9a9017aca518e4052c92088a5b5ae26e7781be`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P104: Single-nucleus atlas of cell-type specific genetic regulation in the human brain

Nature Genetics · 2026-09-23 · [DOI](https://doi.org/10.1038/s41588-026-02733-5) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649572/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| dreamlet | Aggregated reads by individual and cell type and fitted precision-weighted expression models to generate Pearson residuals for eQTL mapping. | Methods / Sample selection and preprocessing / Normalization of gene expression |
| CAVIAR | CAVIAR used local LD from the study genotypes and a single-causal-variant model to calculate inclusion probabilities. The authors ranked variants and accumulated probabilities to 0.95 for each credible set. | Methods / Sample selection and preprocessing / Fine-mapping of cis-eQTLs |
| CellBender | Initially assessed ambient RNA and random barcode-swapping contamination with CellBender 0.4.0 and reported no significant ambient contamination; a separate SoupX analysis supported that assessment. | Methods / Sample selection and preprocessing |
| coloc | Shared-signal colocalization analysis. | Methods / Sample selection and preprocessing / Colocalization of genetic signals from regulatory and disease risk variants |
| edgeR | Count-based differential expression analysis. | Methods / Sample selection and preprocessing / Analysis of genetic regulatory variants at the pseudobulk level |
| Harmony | Harmony-corrected PCA embeddings provided neighbourhood graphs for hierarchical cell annotation. The investigators repeated the procedure after selecting variable genes within cell classes. | Methods / Sample selection and preprocessing / Cell annotation |
| KING | Genetic kinship and relatedness estimation. | Methods / Sample selection and preprocessing |
| LDSC | Used for SNP heritability estimation; annotation-stratified genetic enrichment. | Methods / Sample selection and preprocessing / Partitioning heritability based on statistical fine-mapping |
| Leiden | Recursively clustered nuclei on Harmony-corrected graphs, recomputing features to annotate 27 subclasses and 67 subtypes. | Methods / Sample selection and preprocessing / Cell annotation |
| mashr | mashr0.2.79 learns a prior from genes expressed in every cell type and empirical correlation from 600,000 random variant-trait pairs. Minimum-P targets use coefficient/SE, with missing coefficient0/SE1e6. The composite method sets p=1-LFSR and assumes independent marginal proxies: ALL=prod(p[include])*prod(1-p[exclude]); ANY=(1-prod(1-p[include]))*prod(1-p[exclude]). The article explicitly uses score>0.5 and reports a stricter 0.8 cutoff. | Methods / Sample selection and preprocessing / Identifying shared and cell type-specific genetic regulatory effects |
| PEER | Latent confounder estimation. | Methods / Sample selection and preprocessing / Normalization of gene expression |
| QTLtools | Molecular QTL mapping and QC. | Methods / Sample selection and preprocessing / Enrichment of OCRs around detected regulatory variants |
| Scanpy | Single-cell expression processing and analysis. | Methods / Sample selection and preprocessing |
| SoupX | Used SoupX1.6.2 as a secondary check that significant ambient RNA effects were absent, after a CellBender assessment. | Methods / Sample selection and preprocessing |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Sample selection and preprocessing |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Sample selection and preprocessing / Cell annotation |
| Vireo | Matched genotypes with Vireo 0.5.8 after STARsolo hg38 alignment to assign nuclei from pooled brain libraries; Pegasus and Scanpy handled downstream processing. | Methods / Sample selection and preprocessing |

XML SHA-256: `d92b674fe5e2053354f2693a2409628e5e729bd59cd613a8f76558e48860c248`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P105: East Asian-specific and cross-ancestry genome-wide meta-analyses provide mechanistic insights into peptic ulcer disease

Nature Genetics · 2023-11-30 · [DOI](https://doi.org/10.1038/s41588-023-01569-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703676/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ANNOVAR | Annotated GWAS variants using the refGene, avsnp150 and clinvar_20200316 ANNOVAR protocols. | Methods / Fine-mapping and variant annotation |
| GCTA-COJO | LD-adjusted conditional or joint GWAS analysis. | Methods / Conditional analysis by COJO |
| coloc | Shared-signal colocalization analysis. | Methods / HP-stratified analysis |
| Eagle | Pre-phased with Eagle2 2.4.1 before Minimac4 1.0.2 imputation; chromosome-X haplotypes and sex-specific imputation are described separately. | Methods / Genotyping and imputation |
| FUMA | Used FUMA 1.3.8/MAGMA 1.08 with a 1000 Genomes East Asian LD reference, 19033 Ensembl 92 protein-coding genes and 15485 MSigDB 7.0 gene sets. Compared annotation-window choices and tested GTEx 8 gene-property enrichment across 54 tissues and 30 general tissue types at FDR < 5%. | Methods / Gene-based analysis and pathway analyses |
| GCTA | Used for conditional or joint association analysis. | Methods / Conditional analysis by COJO |
| GWAMA | GWAS meta-analysis. | Methods / Replication of significant associations and EAS-specific meta-analysis |
| KING | Genetic kinship and relatedness estimation. | Methods / Blood group and secretor status interaction analysis |
| LDSC | Used for annotation-stratified genetic enrichment; association inflation assessment. | Methods / LDSC |
| LDstore | LDstore 2.0 computed regional LD from imputed dosages in 171,085 unrelated BBJ1-180K participants. KING supplied the kinship cutoff of 0.0884. SuSiE then fine-mapped each locus, allowing up to ten putative causal variants. | Methods / Fine-mapping and variant annotation |
| MAGMA | Used MAGMA1.08 through FUMA1.3.8 with a1000Genomes EastAsian LD panel,19033 protein-coding genes and15485 MSigDB7 gene sets; compared analyses across annotation-window choices. | Methods / Gene-based analysis and pathway analyses |
| METAL | GWAS meta-analysis. | Methods / Genome-wide association analysis |
| Minimac | Prephased with Eagle2 2.4.1 and imputed using Minimac4 1.0.2 against1000 Genomes Phase3 v5 ALL; BBJ1-12K/BBJ2-42K also used the GRCh38 high-coverage 1000 Genomes panel. Chromosome X was phased and imputed separately in men and women; association excluded R2 < 0.3. | Methods / Genotyping and imputation |
| MR-MEGA | Used MR-MEGA0.2 for cross-ancestry meta-regression with four multidimensional-scaling ancestry axes, then recalculated P values from chi-square statistics because the original probability calculation did not support very small P values. | Methods / Cross-ancestry meta-analysis |
| MR-PRESSO | MR pleiotropy/outlier sensitivity. | Methods / Two-sample MR analysis |
| PLINK | Used for genotype quality control; LD-based variant selection. | Methods / Genome-wide association analysis |
| Popcorn | Cross-population genetic correlation. | Methods / Genetic correlation estimation |
| PRS-CS | Inferred SNP weights with PRS-CS-auto and an East Asian 1000 Genomes HapMap3 reference,using TMM-50K GWAS for scores applied to BioBank Japan. | Methods / PRS construction and evaluation |
| SAIGE | Ran SAIGE0.44 single-variant and sex-stratified association tests,adjusting for age,sex and ten PCs;fit LOCO null models from LD-pruned array variants with MAF>1% and excluded test variants with MAC<20. | Methods / Genome-wide association analysis |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / Fine-mapping and variant annotation |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Methods / Two-sample MR analysis |
| UCSC liftOver | Converted GRCh38 GWAS summary-statistic coordinates to GRCh37 with the UCSC tool before cross-ancestry meta-analysis. | Methods / Cross-ancestry meta-analysis |

XML SHA-256: `e62de8f4b3c797ec66020a59b641c28d173b3129e3bc6c26f9d731f7daff017f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P106: Scalable and accurate rare variant meta-analysis with Meta-SAIGE

Nature Genetics · 2025-11-20 · [DOI](https://doi.org/10.1038/s41588-025-02403-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695641/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Seqminer2 | Read genotypes for the MetaSTAAR preprocessing stage of the Meta-SAIGE comparison. The study benchmarked TTN and MSH6. The cited reader is Seqminer2. | Results / Computational cost evaluation |
| LOFTEE | Annotated variants pooled from UKB and All of Us with VEP105 and reported LOFTEE GRCh38 v.1.04, grouping them as loss-of-function, missense or synonymous before constructing the LD matrix. | Methods / UKB and All of Us WES data meta-analysis |
| Meta-SAIGE | Combined cohort summaries with Meta-SAIGE,compared results against individual-level SAIGE-GENE+,and analyzed ancestry-specific UKB/All of Us rare-variant data. | Methods / Comparison of Meta-SAIGE and SAIGE-GENE+ |
| MetaSTAAR | The authors ran MetaSTAAR and Meta-SAIGE in three UK Biobank subcohorts at four total sample sizes and measured runtime and memory across null fitting, per-variant scores, covariance construction and meta-analysis. They used seqminer for genotype preprocessing and included TTN and MSH6. | Methods / Computational cost evaluation |
| SAIGE | Generated per-cohort SAIGE variant score statistics,variances and P values,plus phenotype-independent sparse genotype cross-product LD matrices,for Meta-SAIGE analyses of binary and continuous traits. | Methods / Summary statistics from each cohort |
| SAIGE-GENE | Used SAIGE-GENE+ on all individual-level UKB exome data as the comparator to Meta-SAIGE across three binary and three continuous traits,with age,sex,batch,ten PCs and a sparse GRM cutoff0.05. | Methods / Comparison of Meta-SAIGE and SAIGE-GENE+ |
| SKAT | Rare-variant sequence-kernel association. | Methods / Gene-based test with the superset |
| SKAT-O | Adaptive burden/kernel rare-variant testing. | Methods / Gene-based test with the superset |

XML SHA-256: `65de4199ba9bdee9391fb80d66296f02e599761874ef0d71d3d4c7ebac6c4077`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P107: APOE-stratified genome-wide association analyses provide insights into the genetic etiology of Alzheimers’s disease

Nature Genetics · 2026-09-14 · [DOI](https://doi.org/10.1038/s41588-026-02713-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649558/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| FUMA | Ran FUMA 1.6.1/MAGMA 1.08 for each meta-analysis stratum after VEP 112 rsID assignment and Picard LiftOverVcf 3.1.1 conversion to GRCh37. Compared 0 kb gene windows against 35 kb upstream/10 kb downstream windows, and declared pathways at q < 0.05 in either analysis. | Methods / Pathway analysis |
| HEIDI | Screened SMR results from the APOE-stratified MetaBrain analyses at HEIDI P>0.01 and retained only outputs with nsnp_HEIDI>3. | Methods / SMR |
| MAGMA | Used MAGMA1.08 through FUMA1.6.1 separately per meta-analysis stratum with0kb and35kb-upstream/10kb-downstream windows, after VEP rsID assignment and Picard build37 liftover. | Methods / Pathway analysis |
| METAL | GWAS meta-analysis. | Methods / GWAS analysis |
| Picard | After VEP 112 assigned rsIDs, used LiftoverVcf 3.1.1 to lift variants to GRCh37. Removed variants without an rsID or a successful conversion before FUMA. | Methods / Pathway analysis |
| PLINK 2 | Used for genetic principal components. | Methods / GWAS analysis |
| REGENIE | Used REGENIE with genotype dosages and Firth regression for cohort-specific additive Alzheimer case-control GWAS, alongside other cohorts using SNPTEST or PLINK2. Applied effect/SE/P, absolute-effect, INFO and imbalance-aware MAC-info QC before METAL meta-analysis. | Methods / GWAS analysis |
| SMR | Applied SMR to APOE-stratified GWAS and five MetaBrain brain regions, using multi-SNP P<6.12e-6 for8166 unique genes and requiring HEIDI P>0.01 with reported nsnp_HEIDI>3. | Methods / SMR |
| SNPTEST | The APOE-stratified study lists SNPTEST among three implementations for cohort-specific additive association testing. Covariates included sex, age, genetic principal components and, where needed, center or batch. | Methods / GWAS analysis |
| Ensembl VEP | Variant consequence annotation. | Methods / Pathway analysis |

XML SHA-256: `9d4761baeb66f428c6b6b9a4f017a8e431a327dbc7b4dc1178a9d84b88baeb7e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P108: Isoform-level transcriptome-wide association uncovers genetic risk mechanisms for neuropsychiatric disorders in the human brain

Nature Genetics · 2023-11-30 · [DOI](https://doi.org/10.1038/s41588-023-01560-2) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703692/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ACAT | Cauchy aggregation of association evidence. | Methods / Trait association and stepwise hypothesis testing |
| BCFtools | Used BCFtools 1.11 and PLINK after imputation. Selected variants with R² greater than 0.8 and merged arrays on their shared well-imputed sites. The authors describe further PLINK filters separately. | Methods / Adult brain reference panel processing and model training |
| ComBat | Batch-effect adjustment. | Methods / Adult brain reference panel processing and model training |
| CrossMap | Genome-assembly coordinate conversion with format-specific interval, alignment and variant handling. | Methods / Adult brain reference panel processing and model training |
| DESeq2 | Used DESeq2 1.38.3 variance stabilization in expression reference-panel processing for GTEx, developmental brain and adult brain analyses, alongside described TMM/log-CPM normalization, batch handling and residualization before predictive/QTL models. | Methods / GTEx processing and model training |
| Eagle | Phased array batches with Eagle 2.4 through TOPMed Imputation Server before Minimac4 imputation using the TOPMed reference panel. | Methods / Adult brain reference panel processing and model training |
| edgeR | Count-based differential expression analysis. | Methods / GTEx processing and model training |
| isotwas | The authors trained multivariate isoform-expression models and tested predicted expression against 15 neuropsychiatric GWASs. They used in-sample LD in the weighted burden test, followed by gene screening, isoform confirmation and permutation testing. FOCUS supplied subsequent probabilistic fine mapping. | Methods / GTEx processing and model training |
| LeafCutter | Calculated developmental-brain intron usage using LeafCutter for an executed splicing-event comparison, transformed usage percentages to M-values and supplied those events to the isoTWAS multivariate trait-mapping framework. | Results / Improved trait mapping across 15 neuropsychiatric GWAS |
| Minimac | Imputed developmental-brain genotypes to TOPMed Freeze5 using Minimac4 and Eagle 2.4, retaining biallelic rsID SNPs with R2 > 0.8. Adult-brain array batches were sent to the TOPMed server, phased with Eagle 2.4 and imputed with Minimac4/TOPMed before cross-array intersection and further QC. | Methods / Developmental brain reference panel processing and model training |
| PEER | Latent confounder estimation. | Methods / GTEx processing and model training |
| PLINK | Used for genotype quality control. | Methods / Adult brain reference panel processing and model training |
| QTLtools | Molecular QTL mapping and QC. | Methods / Adult brain reference panel processing and model training |
| Salmon | Quantified GTEx v8 RNA-seq for 48 tissues with Salmon 1.5.2 mapping-based quantification against GENCODE v38 transcripts plus the full GRCh38 genome as decoys, with mapping validation, sequence/GC bias correction and 50 inferential bootstraps. Developmental and adult brain panels instead used Salmon 1.8.0 with 50 bootstraps and the standard EM algorithm; adult brain explicitly inferred library type automatically. | Methods / GTEx processing and model training |
| SAMtools | RNA-seq alignments were name sorted and converted to paired FASTQ for Salmon quantification. | Methods / Adult brain reference panel processing and model training |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / Training predictive models of isoform expression / Estimating SNP effects on isoform expression |
| sva | Latent confounder adjustment. | Methods / Adult brain reference panel processing and model training |
| WGCNA | Weighted coexpression networks and modules. | Methods / Adult brain reference panel processing and model training |

XML SHA-256: `2b6379547edec29576319cbf8354701af40c7480514415c36d8657075449c182`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P109: Grapevine pangenome facilitates trait genetics and genomic breeding

Nature Genetics · 2024-11-04 · [DOI](https://doi.org/10.1038/s41588-024-01967-5) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631756/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ADMIXTURE | Analyzed population structure in 466 grape accessions with ADMIXTURE 1.3 using block relaxation and cross-validation over K=2..8; Results compare cultivar groups with PHATE. | Methods / Population genetic analyses |
| clusterProfiler | Performed GO and GSEA enrichment at FDR below 0.05 to assess GWAS/divergent-selection candidates using fruit transcriptomes, with whole-genome proteins supplying the GO background. | Methods / Transcriptome and GO enrichment analyses |
| featureCounts | Reported featureCounts 2.0.2 expression quantification as transcripts per kilobase of exon model per million mapped reads after STAR 2.4.2 mapping to PNT2T grape assemblies. | Methods / Transcriptome and GO enrichment analyses |
| GSEA | Ranked gene-set enrichment. | Methods / Transcriptome and GO enrichment analyses |
| hifiasm | Used hifiasm 0.19.5-r587 to construct contig-level grape assemblies from HiFi, ONT and Hi-C data; separate RagTag, Juicer/3D-DNA, visualization and ONT gap-filling steps produced the reported final haplotypes. | Methods / De novo genome assembly |
| HISAT2 | Mapped RNA-seq evidence to repeat-masked grape assemblies with the reported Hisat2 2.10.2 before StringTie and combined BRAKER/PASA/MAKER gene annotation. | Methods / The annotation of genome assemblies |
| Integrative Genomics Viewer (IGV) | Used Integrative Genomics Viewer visualization with Minimap2-aligned ONT reads to identify split reads and estimate assembly gaps before gap closure. | Methods / De novo genome assembly |
| IQ-TREE | Reported IQ-TREE 1.6.619 with VT+F+R5 and 1,000 ultrafast replicates for phylogenetic analysis of a 466-accession whole-genome study. | Methods / Population genetic analyses |
| Juicer | Hi-C read processing and contact maps. | Methods / De novo genome assembly |
| LDAK | SNP heritability and polygenic modelling. | Methods / Heritability estimation |
| LDpred | LD-aware Bayesian polygenic score construction. | Methods / Polygenic scores |
| minimap2 | Aligned ONT reads to grape assemblies with minimap2 2.26 to assess split-read gaps and assembly continuity in IGV. | Methods / De novo genome assembly |
| PLINK | Used for LD-based variant selection. | Methods / Pangenome variation maps |
| plotsr | The authors used plotsr 1.0.0 to visualize the haplotype alignments from SyRI 1.6.3 in a comparative analysis of grape assemblies. | Methods / Comparative genomics |
| RepeatMasker | Used RepeatMasker 4.1.2 for homology-based TE annotation across29haplotypes with nonredundant repeat catalogs built using RepeatModeler2.0.4 and EDTA2.0.1. | Methods / The annotation of genome assemblies |
| selscan | Haplotype-based selection scans. | Methods / Population genetic analyses |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Transcriptome and GO enrichment analyses |
| StringTie | Reported using StringTie 1.3.0 to extract mapping states after HISAT2 RNA-seq alignment during annotation of repeat-masked grape haplotypes. | Methods / The annotation of genome assemblies |
| SyRI | The authors compared assemblies from 27 grape haplotypes and an outgroup using SyRI 1.6.3 and visualized the resulting alignments in plotsr 1.0.0. | Methods / Comparative genomics |
| UMAP | Used a two-component UMAP representation to explore 29 grapevine agronomic traits and group differences, then mapped normalized trait values onto that representation. | Results / GWAS of complex agronomic traits and the importance of SVs |

XML SHA-256: `7aaea692a224ee167d84331b0b2ed24c870a03734bd568252deba2a156e78a4e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P110: Adenine DNA methylation associated with transcriptionally permissive chromatin is widespread across eukaryotes

Nature Genetics · 2025-11-18 · [DOI](https://doi.org/10.1038/s41588-025-02409-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695648/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | BEDTools recovered one upstream and two downstream bases around each target position for a four-nucleotide context reported in strand orientation. | Methods / Nanopore sequencing, base calling and methylation analysis |
| Bowtie 2 | Reported Bowtie 2 v1.2 and described a maximum fragment of 2,000 bp while giving -I 2000, the minimum-insert option. | Methods / ChIP–seq library preparation and analysis |
| deepTools | Used DeepTools2 version3.5.0 to visualize average methylation around genes,TSS and transposable elements from bigWig tracks stratified by dinucleotide context, after Guppy/Rerio modified-base calling and modbam2bed. | Methods / Nanopore sequencing, base calling and methylation analysis |
| DESeq2 | Used DESeq2 on Kallisto est_counts RNA-seq quantifications, selecting differential expression at adjusted P<0.01. | Methods / RNA-seq preparation and analysis |
| fastp | Used fastp to trim ChIP-seq reads before Bowtie2 mapping and downstream Sambamba, deepTools, IGV and MACS3 analysis. | Methods / ChIP–seq library preparation and analysis |
| Guppy | Used Guppy 6.5.7 with the Rerio all-context model and reference alignment to call DNA modifications, then exported methylation tracks with separate tools. Conventional super-accurate Guppy calls with read splitting also supplied two genome assemblies. An R10.4.1 experiment used Dorado. | Methods / Nanopore sequencing, base calling and methylation analysis |
| HISAT2 | Mapped publicly sourced multispecies RNA-seq with HISAT2 2.2.1, restricting intron length to 40,000 bp. | Methods / RNA-seq preparation and analysis |
| IQ-TREE | Constructed MT-A70 protein phylogenies after MAFFT alignment and trimAl filtering, using automatic model selection with 1,000 ultrafast and SH-aLRT replicates. Related inferred trees also provided inputs to separate PAL2NAL/CodeML selection analyses. | Methods / Sequence search and phylogenetic analysis |
| kallisto | Used kallisto0.46 transcriptome-based estimated counts (est_counts) for cross-species differential-expression analysis with DESeq2. | Methods / RNA-seq preparation and analysis |
| MACS | Called ChIP peaks with MACS3 3.0.0a7 at q-value 0.01 with species-adjusted effective genome sizes, including 4e7, and used broad mode; classified broad regions further using a width threshold above 1200 bases. | Methods / ChIP–seq library preparation and analysis |
| MAFFT | Aligned MT-A70 family proteins in 7.475 L-INS-i mode before trimAl and IQ-TREE analysis. A separate selection-analysis paragraph reused MAFFT protein alignments with matching nucleotide sequences in PAL2NAL to create codon alignments for EasyCodeML. | Methods / Sequence search and phylogenetic analysis |
| PAL2NAL | Back-translated the MAFFT protein alignment with corresponding nucleotide sequences into a codon alignment before EasyCodeML/CodeML positive-selection tests. | Methods / Selection analysis |
| RepeatMasker | Generated repeat annotations for species lacking them by mapping RepeatModeler2.0.2a consensus repeat libraries against genomes using RepeatMasker4.1.2-p1. | Methods / Genome assembly and re-annotation |
| Sambamba | Removed duplicate ChIP-seq alignments with Sambamba 0.6.6 before MACS3 broad/narrow peak analyses. | Methods / ChIP–seq library preparation and analysis |
| SAMtools | The authors merged and sorted BAM files before modbam2bed extracted modification calls. | Methods / Nanopore sequencing, base calling and methylation analysis |
| StringTie | Used StringTie for gene-model TPM across species after HISAT2 alignment; separately predicted transcript models with StringTie2.1.2 and combined StringTie/Trinity models through Mikado and PASA for annotation updates. | Methods / RNA-seq preparation and analysis |
| UCSC bedGraphToBigWig | Generated bigWig tracks with UCSC bedGraphToBigWig, reported as v4, after Nanopore modified-base processing and partitioning sites into AT, AA, AC and AG contexts. | Methods / Nanopore sequencing, base calling and methylation analysis |

XML SHA-256: `60ec7e72b2a2ec2bef4fe2a9695ce9668fb05548951d3f624c9865080509232b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P111: Cancer treatment alters mutant selection in normal esophagus

Nature Genetics · 2026-09-11 · [DOI](https://doi.org/10.1038/s41588-026-02738-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649571/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BWA | The authors report Burrows–Wheeler Aligner-MEM mapping to GRCh37d5 before filtering targeted oesophageal sequencing alignments and calculating depth. | Methods / DNA sequencing / Targeted sequencing |
| ASCAT | Allele-specific tumor copy-number analysis. | Methods / DNA sequencing / Copy number calling |
| BEDTools | BEDTools calculated per-base depth after the authors applied separate alignment-quality and duplicate filters. Coverage also informed sample exclusion. | Methods / DNA sequencing / Targeted sequencing |
| dndscv | Applied the previously described dN/dS analysis using dNdScv; the statistics paragraph used global q<0.01 and a separate filter for genes with no synonymous mutations and few nonsynonymous mutations. | Methods / DNA sequencing / Calculations of percentage mutant epithelia |
| NanoSeq | The authors used NanoSeq duplex reads to call somatic single-nucleotide variants and indels in normal esophageal tissue. Matched muscle whole-genome sequence supplied the germline control. They retained variants that passed all calling filters. | Methods / DNA sequencing / NanoSeq |
| SAMtools | SAMtools marked duplicates and calculated coverage after excluding unmapped, nonprimary, QC-failed and duplicate reads. | Methods / DNA sequencing / Targeted sequencing |

XML SHA-256: `6f15acd2c2b4e39ed605d4f8a146f80c34601ad1ceeadd3931babb55174e310e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P112: Multi-ancestry genome-wide association study of cannabis use disorder yields insight into disease biology and public health implications

Nature Genetics · 2023-11-20 · [DOI](https://doi.org/10.1038/s41588-023-01563-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703690/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| FUSION | Transcriptome-wide association and conditional follow-up. | Methods / Transcriptome-wide association study |
| LDSC | Used for SNP heritability estimation. | Methods / LDSC and SNP-based heritability |
| METAL | GWAS meta-analysis. | Methods / MVP genotyping, imputation, quality control, and GWAS and meta-analysis |
| Minimac | MVP biallelic SNPs were imputed using Minimac4 with the African Genome Resources panel; indels/complex variants were imputed independently with 1000 Genomes Phase3 then merged. Separately, iPSYCH used Eagle 2.3.5/Minimac and HRC v1.0 in a phased imputation pipeline. | Methods / MVP genotyping, imputation, quality control, and GWAS and meta-analysis |
| MTAG | Jointly analyzed EUR cannabis-use-disorder, alcohol-use-disorder and FTND nicotine-dependence GWAS statistics. Removed duplicate, MAF<=0.01 and strand-ambiguous variants beforehand; reported 5,894,946 cannabis variants after QC and 3,540,940 after joint MTAG analysis, with significance P<5e-8. | Methods / Multi-trait analysis of GWAS |
| PLINK | Used PLINK 1.9 to analyze a new Yale-Penn case-control tranche of unrelated individuals not included in earlier GWAS or meta-analyses. | Methods / MVP genotyping, imputation, quality control, and GWAS and meta-analysis |
| PLINK 2 | Used PLINK 2.0 logistic regression for MVP cannabis-use-disorder GWAS, with sex, age and ten covariates called positive controls in the source. Applied ancestry-specific allele-frequency and best-guess genotype missingness rules. | Methods / MVP genotyping, imputation, quality control, and GWAS and meta-analysis |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Methods / Mendelian randomization |

XML SHA-256: `2ce4288e884bff3b58799766776b155aa6864290922f0419feec437793ddab61`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P113: Disentangling the architectural and non-architectural functions of CTCF and cohesin in gene regulation

Nature Genetics · 2025-11-18 · [DOI](https://doi.org/10.1038/s41588-025-02404-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695661/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | The authors excluded alignments overlapping rRNA and tRNA loci, including UCSC annotations in their second processing description. | Methods / Processing of RNA-seq data |
| BWA-MEME | Aligned EU-seq reads to mm10 with BWA-MEME 1.0.4 and soft clipping of supplementary alignments. Subsequently filtered mapping quality below 10 with SAMtools, removed rRNA/tRNA overlaps with BEDTools and counted gene-body reads with HTSeq. | Methods / Processing of EU-seq data |
| Cutadapt | Trimmed adapters from downloaded RNA-seq reads in the CTCF/cohesin study before STAR mapping and subsequent exclusion of tRNA and rRNA mappings. | Methods / Processing of RNA-seq data |
| deepTools | Used deepTools with UCSC bigWigMerge to generate gene-track bigWigs using scaling factors obtained from sense-transcript DESeq2 analysis. | Methods / Processing of EU-seq data |
| DESeq2 | Used DESeq2 default median-abundance size factors and fold-change results for EU-seq, then subtracted the median fold change of expressed genes. Also normalized 12 replicates before matched treated/control ratios, log2 conversion, median adjustment and averaging over time points; size factors scaled genome-browser tracks. | Methods / Processing of EU-seq data |
| Revvity Harmony | Harmony 4.8 quantified microscopy images from a Phenix screening microscope. The pipeline included background correction, nuclear segmentation and image measurements. | Methods / Microscopy and image-based cytometry |
| HTSeq | Used HTSeq 0.11.1 to count exon-mapped RNA-seq reads by gene. A separate EU-seq workflow used HTSeq to count reads in defined gene-body regions with time-dependent extents of 30, 90 and 240 kb from the TSS. | Methods / Processing of RNA-seq data |
| SAMtools | SAMtools removed alignments below MAPQ 10. BEDTools separately removed reads overlapping rRNA and tRNA regions. | Methods / Processing of EU-seq data |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Processing of RNA-seq data |
| UCSC bigWigMerge | Used UCSC bigWigMerge together with deepTools for gene-track bigWigs using scaling factors derived from sense-transcript DESeq2. | Methods / Processing of EU-seq data |

XML SHA-256: `2d4b5622d8bbbac3a8f7eab9653c9f66a3c6e393b0d7b912870ad4650873a4e0`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P114: Contribution of copy number variants to schizophrenia in East Asian populations

Nature Genetics · 2026-09-11 · [DOI](https://doi.org/10.1038/s41588-026-02732-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649597/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Compared rare CNV calls with Psychiatric Genomics Consortium calls, using an overlap threshold above 75 percent. Repeated the comparison at the 10-probe and 15-probe thresholds. | Methods / Validation against PGC study pipeline |
| GATK | Used GATK-gCNV to infer germline copy-number variants in 16,623 exomes with a model accounting for capture and sequencing biases. | Methods / CNV calling using WES data |
| METAL | GWAS meta-analysis. | Methods / Meta-analysis of gene-level associations |
| PLINK | Genotype QC, association, relatedness, LD or score calculations. | Methods / Rare CNV calling and QC in EAS samples |
| PLINK 2 | Used for polygenic score calculation. | Methods / PRS calculation |
| PRS-CS | Inferred schizophrenia PRS weights from East Asian GWAS with an East Asian 1000 Genomes phase3 LD panel and phi=0.01 after excluding MHC and strand-ambiguous variants; PLINK2 computed chromosome scores. | Methods / PRS calculation |
| REGENIE | Tested gene-level rare-CNV carrier indicators with REGENIE: step 1 used LD-pruned common variants, step 2 Firth logistic association for schizophrenia with a polygenic offset. Gene indicators were 0/1 by coding-region overlap; genes needed at least eight affected participants. | Methods / Gene-level rare CNV association analysis |
| UCSC liftOver | Harmonized previously reported schizophrenia CNV-locus coordinates to hg19 for comparing known loci. | Methods / Previously reported schizophrenia-associated loci |

XML SHA-256: `6704363b099275be7b6f109d24813c766ff0dde981047406aef138f7a1f4fc2a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P115: Phenotype integration improves power and preserves specificity in biobank-based genetic studies of major depressive disorder

Nature Genetics · 2023-11-20 · [DOI](https://doi.org/10.1038/s41588-023-01559-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703686/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| SoftImpute | Fit the alternating least-squares method on 217 depression-related phenotypes, selected the nuclear-norm penalty by cross-validation and used the latent factors and imputed LifetimeMDD in downstream analyses. | Methods / Phenotype imputation with SoftImpute |
| AutoComplete | Used the nonlinear autoencoder to impute LifetimeMDD, tuned hyperparameters on realistic held-out data and compared GWAS using observed, imputed-only and combined phenotypes. | Methods / Phenotype imputation with AutoComplete |
| FlashPCA | Genetic principal components. | Methods / GWASs on observed or imputed phenotypes |
| LDSC | Used for SNP heritability estimation; cross-trait genetic correlation. | Methods / SNP-based heritability and genetic correlation |
| METASOFT | METASOFT performed random-effects meta-analysis and tested per-SNP effect heterogeneity between observed LifetimeMDD and the SoftImpute- or AutoComplete-imputed depression phenotypes in UK Biobank. | Methods / GWASs on observed or imputed phenotypes |
| MTAG | Compared six selections of MDD-related GWAS inputs to create integrated LifetimeMDD statistics. Repeated GWAS and MTAG within each 90% training fold before separate PRSice scoring of held-out participants. Used MTAG-derived effective N downstream in LDSC, and reported input-sensitive findings and heritability inflation. | Methods / SNP-based heritability and genetic correlation |
| PLINK 2 | Used for genetic association analysis. | Methods / GWASs on observed or imputed phenotypes |
| PRSice | Clumping and thresholding polygenic score construction. | Methods / In-sample PRS prediction of phenotypes in UK Biobank with ten-fold cross-validation |

XML SHA-256: `c6056f0d3f5891d77895c2aa10063553b1735f4ddc7c8d1103eb0c4e81744fe8`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P116: African-ancestry-specific variant IKKβ p.Glu502Lys confers high lupus risk

Nature Genetics · 2025-11-17 · [DOI](https://doi.org/10.1038/s41588-025-02398-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695626/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ADMIXTURE | Ran supervised ADMIXTURE 1.23 with CEU, CHB, ITU, PEL and YRI 1000 Genomes training populations. Selected participants with YRI-like proportion>90%, or YRI-like>30%, CEU-like>2% and their sum>90%, for the study subset. | Methods / Cohort description |
| BOLT-LMM | Linear mixed-model GWAS. | Methods / Association analysis |
| Graphtyper | Graph-based genotyping. | Methods / Whole-genome sequencing / Sample preparation |
| KING | Genetic kinship and relatedness estimation. | Methods / Association analysis |
| PLINK | Used for genotype quality control; LD-based variant selection. | Methods / Association analysis |
| Ensembl VEP | Variant consequence annotation. | Methods / Whole-genome sequencing / Sample preparation |

XML SHA-256: `e8c125ce9ba6f45079f1a57aeb5b245d9ad390b7ca78116c800a7f28cc286b76`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P117: Human and mouse adrenal glands are characterized by species-specific steroidogenic states and tissue turnover

Nature Genetics · 2026-09-08 · [DOI](https://doi.org/10.1038/s41588-026-02737-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553300/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| StarDist | Segmented male and female adrenal Visium HD H&E images at 0.5 microns per pixel with bin2cell 0.3.0 and the 2D_versatile_he model. The archived notebook sets probability to 0.01 and uses the model's NMS default. | Methods / High-resolution spatial transcriptomics (10x Visium HD) of mouse adrenal glands |
| bin2cell | Expanded nuclei on both adrenal slides with bin2cell 0.3.0. The accompanying R notebook joined the expanded labels by barcode and sample, summed the original Spatial.002um counts by cell and averaged the original x and y coordinates. | Methods / High-resolution spatial transcriptomics (10x Visium HD) of mouse adrenal glands |
| AUCell | AUCell 1.24.0 ranked spatial expression, calculated AUC for adrenal cell-cycle signatures and assigned cycling observations by thresholding. The authors set aucMaxRank to 2,600 for Stereo-seq and 850 for Visium HD, then used AUCell_exploreThresholds with thrP 0.01 and assignCells enabled. | Methods / Cycling cell identification in high-resolution spatial transcriptomics data |
| biomaRt | Used biomaRt when excluding mitochondrial,ribosomal and X/Y chromosome genes from the sexual-dimorphism pathway analysis. | Methods / Sexual dimorphism analysis |
| clusterProfiler | Extended sexual-dimorphism GSEA to KEGG and WikiPathways with clusterProfiler 4.6.2 and DOSE 3.24.2, excluding mitochondrial, ribosomal and X/Y chromosome genes. | Methods / Sexual dimorphism analysis |
| DOSE | Used DOSE together with clusterProfiler to extend sexual-dimorphism GSEA to KEGG and WikiPathways after excluding mitochondrial, ribosomal and X/Y chromosome genes. | Methods / Sexual dimorphism analysis |
| GSEA | Ranked gene-set enrichment. | Methods / Sexual dimorphism analysis |
| corto | The authors used corto::ssgsea 1.2.2 in 79 TCGA adrenocortical tumors and 1.2.4 in 274 GTEx adrenal samples. They scored progenitor, cell-cycle and two cholesterol gene sets and derived cholesterol balance by regressing the obtaining score on the consumption score. | Methods / Cholesterol balance analysis in bulk scRNA-seq and Visium data |
| Harmony | Samples were merged, scaled and integrated within each sex group using Harmony 1.2.1. Fifteen corrected PCs were used for embedding and clustering. | Methods / Tissue-pattern identification in high-resolution spatial transcriptomics data |
| Monocle | Constructed trajectories on selected transition regions with monocle3 1.3.3 learn_graph, varying ncenter across 130/140/150 and minimal_branch_len across 15/20, with close_loop=FALSE; ordered from a terminal node in the assumed transition direction. | Methods / Transition and velocity analysis |
| Numbat | Single-cell copy-number inference. | Methods / Somatic CNV analysis |
| RCTD | The authors used spacexr 2.2.1 in full mode to estimate cell-type proportions for low-resolution Visium spots and derive expected cell-type-specific expression. In high-resolution tissue they used doublet mode on segmented cells above 100 UMIs, then refined their annotations with progressively finer reference labels. The three human samples were analyzed independently. | Methods / Analysis of low-resolution Visium spatial transcriptomics data |
| sctransform | Applied SCTransform to RCTD-derived cell-type expression estimates, including summed adrenocortical/mesenchymal estimates and a spot-total filter of at least 1500. | Methods / Analysis of low-resolution Visium spatial transcriptomics data |
| scVelo | RNA velocity analysis. | Methods / Transition and velocity analysis |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / High-resolution spatial transcriptomics (Stereo-seq) of human adrenal glands |
| Space Ranger | Processed human Visium data with GRCh38-2020-A and 2.0.0. Mouse HD data used 3.0.1, mm10-2020-A and mouse v2 probes before bin2cell assigned 2-µm bins to cells. | Methods / Low-resolution spatial transcriptomics (10x Visium) of human adrenal glands |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Cholesterol balance analysis in bulk scRNA-seq and Visium data |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Somatic CNV analysis |
| velocyto | Spliced/unspliced counting and RNA velocity. | Methods / Transition and velocity analysis |
| SAW | Processed adrenal Stereo-seq sequencing data with SAW7.0.0 using the GRCh38 reference. The resulting tissue.gef expression data at bin_size40 and adjusted.cellbin.gef segmented-cell expression data were used for subsequent conversion to Seurat objects. | Methods / High-resolution spatial transcriptomics (Stereo-seq) of human adrenal glands |
| Stereopy | Following SAW v7.0.0, the authors used Stereopy 1.1.0 to read tissue GEF at bin size 40 and segmented cell GEF. They converted these objects to AnnData, then used an R script from Stereopy to create Seurat objects. A study notebook applies QC and a raw checkpoint before Seurat-flavor conversion on all three binned chips. | Methods / High-resolution spatial transcriptomics (Stereo-seq) of human adrenal glands |

XML SHA-256: `e4853ce47676f59ccb1964304954bffadbc36e267dfb8fcb54030f8de728b91a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P118: Deep learning-based phenotype imputation on population-scale biobank data increases genetic discoveries

Nature Genetics · 2023-11-20 · [DOI](https://doi.org/10.1038/s41588-023-01558-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703681/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| SoftImpute | Compared SoftImpute with the nonlinear autoencoder for missing phenotypes. Used fivefold cross-validation to tune the nuclear-norm penalty. | Methods / Hyperparameter tuning |
| AutoComplete | Developed AutoComplete for continuous and binary phenotypes. Trained on resampled participants for ten imputations, ran associations separately, then pooled the estimates with Rubin’s rules. | Results / Methods overview |
| FlashPCA | Genetic principal components. | Methods / Details of GWAS analysis |
| LDSC | SNP heritability, genetic correlation or functional partitioning. | Methods / Additional analysis of imputed phenotypes |
| PLINK 2 | Used PLINK v.2 for GWAS of observed UKBB phenotypes with 5776313 imputed SNPs after MAF>5% and INFO>0.9 selection. Chose logistic or linear regression according to the observed phenotype type; GWAS of imputed phenotypes used linear regression. | Methods / GWAS on AutoComplete-imputed phenotypes |

XML SHA-256: `4ee3ecc695ec0c2f48cfc01eb20fbd2840f16a40ef8edaf51e4c0f30b6112b66`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P119: Base editing screens define the genetic landscape of cancer drug resistance mechanisms

Nature Genetics · 2024-10-18 · [DOI](https://doi.org/10.1038/s41588-024-01948-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549056/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | FACSDiva acquisition followed by FlowJo 10 or FCS Express 7 analysis. | Methods / Flow cytometry |
| BCFtools | Used BCFtools 1.20 and vafCorrect to quantify variant fractions in targeted amplicon sequencing of human cells. Reported depth and allele-fraction criteria for the outcome table. | Methods / Amplicon sequencing |
| PyMOL | Visualized crystal structures using PyMOL v2.4.1 in the PARP-trapping study. | Methods / PARP trapping assays |

XML SHA-256: `42eeeb05178996bac2de1340c1e8d100b224532c45bd62dd96daaa2fc852dca6`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P120: Genome-wide association study and polygenic risk prediction of hypothyroidism

Nature Genetics · 2025-11-14 · [DOI](https://doi.org/10.1038/s41588-025-02410-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695664/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| clusterProfiler | Tested Gene Ontology enrichment among genes supported by at least two lines of gene-mapping evidence. | Methods / Gene mapping |
| coloc | Shared-signal colocalization analysis. | Methods / Gene mapping |
| FUSION | Transcriptome-wide association and conditional follow-up. | Methods / Gene mapping |
| LDAK | SNP heritability and polygenic modelling. | Methods / Heritability |
| LDSC | Used for association inflation assessment. | Methods / Cohorts, association testing and meta-analysis |
| MAGMA | Used MAGMA with1000Genomes European LD to generate gene-level associations/correlations and gene-feature enrichments as inputs to PoPS joint prioritization. | Methods / Gene mapping |
| MendelVar | Used MendelVar on lead-variant regions plus/minus1Mb with European1000Genomes,matching thyroid/immune keywords in OMIM,HPO and Disease Ontology. | Methods / Gene mapping |
| METAL | GWAS meta-analysis. | Methods / Cohorts, association testing and meta-analysis |
| MungeSumstats | Used the R package MungeSumstats for between-build harmonization of cohort GWAS summary statistics in thyroid-trait meta-analyses. | Methods / Cohorts, association testing and meta-analysis |
| PLINK | Used for LD-based variant selection. | Methods / Risk locus definition |
| PoPS | Effector-gene prioritization using polygenic features. | Methods / Gene mapping |
| PRS-CS | Inferred hypothyroidism PRS weights from the GWAS meta-analysis using PRS-CS with a UK Biobank LD reference panel before UKB/GESUS phenotype evaluation. | Methods / PRS derivation and validation |
| Ensembl VEP | Variant consequence annotation. | Methods / Gene mapping |

XML SHA-256: `d81649b4a54ce2a23ed5d31137ef22c872736b5e5001859e62f81446cfe68afe`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P121: Primate-specific ZNF808 is essential for pancreatic development in humans

Nature Genetics · 2023-11-16 · [DOI](https://doi.org/10.1038/s41588-023-01565-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703691/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | The authors used BEDTools with pybedtools to select overlaps meeting a 50% threshold on either feature. They also used BEDTools fisher for subfamily-specific enrichment. | Methods / Chromatin immunoprecipitation / ChIP–seq analysis |
| Bowtie 2 | Mapped libraries to hg19 with very-sensitive-local. Peaks were subsequently excluded when average read MAPQ was below 20. | Methods / Chromatin immunoprecipitation / ChIP–seq analysis |
| DESeq2 | Used DESeq2 1.30.1 on explicitly rounded RSEM counts with a paired experimental-replicate/genotype design and three replicates. Used adjacent-stage information for dispersion estimation, disabled independent filtering for reported contrasts and selected changes at FDR<0.05 and fold change>1.25. | Methods / Gene expression analysis by RNA-seq |
| Enrichr | Gene-set enrichment. | Methods / Gene expression analysis by RNA-seq |
| GATK | Identified variants with HaplotypeCaller on hg19 exomes. Sites failing the QD2 filter or with fewer than five alternate-supporting reads were excluded. | Methods / Genetic analysis |
| HTSeq | Used HTSeq 0.13.5 to count reads intersecting ChIP-seq intervals after requiring properly paired reads with MAPQ greater than 20. | Methods / Chromatin immunoprecipitation / ChIP–seq analysis |
| MACS | Called MACS2 2.2.7.1 peaks with matched input datasets as background for MER11 chromatin-state comparisons, before peak MAPQ selection, read counting, overlap-based WT/KO selection and signal clustering. | Methods / Chromatin immunoprecipitation / ChIP–seq analysis |
| RSEM | Quantified stranded paired-end RNA-seq using the RSEM-STAR pipeline against GENCODE 36 lifted to hg19, with seed 1618, posterior mean estimates, credibility intervals and estimated read-start distributions. | Methods / Gene expression analysis by RNA-seq |
| SAMtools | The authors stored mapped reads as compressed BAM and indexed them before calling peaks. | Methods / Chromatin immunoprecipitation / ChIP–seq analysis |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Gene expression analysis by RNA-seq |

XML SHA-256: `2b5c9891a379642aacfce6ee39013edc58e16aaa0a788151acd7864c742fd680`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P122: Uniform dynamics of cohesin-mediated loop extrusion in living human cells

Nature Genetics · 2025-11-14 · [DOI](https://doi.org/10.1038/s41588-025-02406-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695666/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Bowtie 2 | HiC-Pro 3.1.0 used Bowtie 2 to map trimmed human Micro-C reads. Valid contacts were passed to regional filtering and Cooler. | Methods / Experimental methods / Capture Micro-C |
| Cutadapt | The Capture Micro-C methods describe trimming raw reads to 50 bases with the wording "TrimGalore (Cutadapt, v0.6.10)" before HiC-Pro mapping. | Methods / Experimental methods / Capture Micro-C |
| FastQC | Checked raw Capture Micro-C data from BGI before fixed-length trimming. The authors reported no irregularities among the replicates. | Methods / Experimental methods / Capture Micro-C |
| HiC-Pro | Hi-C read processing. | Methods / Experimental methods / Capture Micro-C |
| Trim Galore | Before Capture Micro-C mapping with HiC-Pro, reports trimming all raw reads to 50 bases with the wording "TrimGalore (Cutadapt, v0.6.10)". | Methods / Experimental methods / Capture Micro-C |

XML SHA-256: `ab323676dd7fcfcf2f0357f2459890db40da8c00f21de3975ba4f47307e84b29`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P123: Multiancestry genome-wide association and multiomics analyses elucidate spatiocellular features of multiple sclerosis genetics

Nature Genetics · 2026-09-07 · [DOI](https://doi.org/10.1038/s41588-026-02741-5) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553293/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Azimuth | Reference mapping and cell annotation. | Methods / Manual annotation of PBMC scRNA-seq data |
| CellBender | Applied CellBender 0.1.0 remove-background to raw PBMC droplet count matrices to remove cell-free ambient RNA and call cells before per-cell filtering and doublet removal. | Methods / Alignment, quantification and QC of PBMC scRNA-seq data |
| Cell Ranger | Processed droplet scRNA-seq libraries with Cell Ranger v7, aligned to GRCh38 using its STAR alignment and created raw count matrices. | Methods / Alignment, quantification and QC of PBMC scRNA-seq data |
| FUMA | Used FUMA 1.6.1 with reported default parameters to identify independent loci, calling a locus novel if no previously reported variant lay within 250 kb of its lead variant. | Methods / GWAS meta-analysis |
| gsMap | The authors ran gsMap jointly on eight active and four inactive multiple sclerosis lesion slides with European-ancestry GWAS results. After learning latent representations, computing spot-specific gene scores and fitting spatial LD score regression, they pooled spot P values within each condition for six niche annotations. | Methods / Spatially resolved mapping of regions associated with MS |
| gwas-sumstats-harmoniser | Followed the GWAS Catalog harmonizer’s reference-strand consensus-rate procedure over nonpalindromic variants after build conversion. The paragraph does not specify direct command execution. | Methods / GWAS meta-analysis |
| Harmony | The authors applied Scanpy’s reported harmony_integrate function after expression PCA and used 30 adjusted components for dimensional reduction and PBMC annotation. | Methods / Manual annotation of PBMC scRNA-seq data |
| KING | Genetic kinship and relatedness estimation. | Methods / QC and imputation in the Japanese datasets |
| LDSC | SNP heritability, genetic correlation or functional partitioning. | Methods / Spatially resolved mapping of regions associated with MS |
| MAGMA | Calculated MAGMA gene P-values/z-scores from cross-population MS GWAS and selected the top1000 genes outside the chromosome6:25-34Mb MHC region for scDRS1.0.2. | Methods / Detection of cell types associated with MS |
| METAL | GWAS meta-analysis. | Methods / GWAS meta-analysis |
| Minimac | Estimated haplotypes using SHAPEIT4 and imputed untyped variants using Minimac4 with an in-house Japanese whole-genome reference panel of 11, 754 individuals. | Methods / QC and imputation in the Japanese datasets |
| PLINK 2 | Genotype QC, association and score calculation. | Methods / QC and imputation in the Japanese datasets |
| RE2C | Used the Lin-Sullivan method in RE2Cv1.0.6 for GWAS meta-analysis of studies with overlapping samples. | Methods / GWAS meta-analysis |
| REGENIE | Ran REGENIE 3.3 MS case-control association in the selected UKB white-British cohort with age, sex and ten PCs after stated sample/variant and imputation QC. | Methods / UK Biobank |
| SAIGE | Used SAIGE0.45 GLMMs for Japanese multiple-sclerosis GWAS and SAIGE1.0.7 for Genomics England European-ancestry analysis,adjusting for age,sex and ten PCs. | Methods / GWAS of the Japanese datasets |
| Scanpy | Used for cell clustering. | Methods / Manual annotation of PBMC scRNA-seq data |
| scDRS | Used scDRS1.0.2 on PBMC and MS-lesion datasets with top1000 cross-population MAGMA genes outside chr6:25-34Mb MHC. Computed1000 control scores; included genes-per-cell, age and sex covariates; performed cell-type association tests and BH correction across cell types within each dataset, declaring FDR<0.05. | Methods / Detection of cell types associated with MS |
| scds | After alignment, ambient-RNA processing and sample-level QC, the authors removed putative doublets using Scrublet 0.2.3 and scds 1.18.0 independently for each sample. | Methods / Alignment, quantification and QC of PBMC scRNA-seq data |
| Scrublet | Ran Scrublet 0.2.3 and scds 1.18 per sample after CellRanger 7 and CellBender 0.1.0 processing. | Methods / Alignment, quantification and QC of PBMC scRNA-seq data |
| SHAPEIT | Estimated haplotypes for Japanese datasets using SHAPEIT4 before Minimac4 genotype imputation; the imputation reference comprised 11,754 Japanese whole-genome-sequenced individuals. | Methods / QC and imputation in the Japanese datasets |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Alignment, quantification and QC of PBMC scRNA-seq data |
| UCSC liftOver | Converted hg38 GWAS summary statistics to hg19 with UCSC liftOver before reference-strand harmonization and multi-cohort meta-analysis. | Methods / GWAS meta-analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Manual annotation of PBMC scRNA-seq data |

XML SHA-256: `ec8569f654d7cd6b12e65cecd9140cada5e47a5b02dc2d32d9cf29e89ec407c5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P124: Transcriptional and epigenetic regulators of human CD8+ T cell function identified through orthogonal CRISPR screens

Nature Genetics · 2023-11-09 · [DOI](https://doi.org/10.1038/s41588-023-01554-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703699/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Subread suite | Used featureCounts 1.4.6-p4 for RNA gene counts against GENCODE v22 comprehensive. The separate ATAC section reports 1.4.6 for counting reads in peaks. | Methods / RNA sequencing |
| BEDTools | The authors used bedtools2 intersect to remove alignments overlapping ENCODE hg38 blacklist intervals before Picard duplicate removal. | Methods / ATAC-seq |
| Bowtie 2 | Built a custom index for each human screen library and aligned its reads before counting guides and testing enrichment. | Methods / Processing gRNA sequencing and gRNA analysis for FACS-based screens |
| Cell Ranger | Processed/demultiplexed scRNA-seq and generated transcript and guide-RNA UMI counts per cell barcode using CellRanger v6.0.1. | Methods / Processing and analyzing scRNA-seq |
| ChIPseeker | Used ChIPseeker to annotate genomic regions and retrieve the nearest gene around each ATAC-seq peak in the hg38 analysis; peak calling, union-peak counting and DESeq2 testing were separate steps. | Methods / ATAC-seq |
| deepTools | Generated CPM-normalized ATAC-seq bigWigs with deepTools3.0.1 bamCoverage after Bowtie1,blacklist and duplicate filtering. | Methods / ATAC-seq |
| DESeq2 | Used DESeq2 for guide-abundance differences in FACS screens, RNA-seq Wald tests and ATAC-seq differences; only the ATAC-seq paragraph explicitly reports version 1.36. Guide results fed empirical controls and mRRA gene aggregation, and CRISPR-knockout guide comparisons were followed by MAGeCK gene analysis. | Methods / Processing gRNA sequencing and gRNA analysis for FACS-based screens |
| DoubletFinder | Single-cell doublet detection. | Methods / Processing and analyzing scRNA-seq |
| Enrichr | Gene-set enrichment. | Methods / Processing and analyzing scRNA-seq |
| FastQC | Evaluated read quality in the paired-end ATAC-seq libraries. Trimmomatic removed adapters before alignment. | Methods / ATAC-seq |
| featureCounts | Used featureCounts 1.4.6-p4 for RNA gene counts against GENCODE v22 comprehensive. The separate ATAC section reports 1.4.6 for counting reads in peaks. | Methods / RNA sequencing |
| HOMER | Used HOMER 4.11 to identify TF-binding motifs associated with chromatin-accessibility changes in BATF3-overexpressing versus control CD8 T cells. | Methods / ATAC-seq |
| MACS | Called ATAC narrow peaks with MACS2 and retained reported adjusted-P values at most 0.001, merged calls across samples, and used peak counts for DESeq2 differential analysis and annotation. | Methods / ATAC-seq |
| Picard | Excluded duplicate reads with MarkDuplicates after removal of alignments overlapping the ENCODE blacklist. | Methods / ATAC-seq |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Processing and analyzing scRNA-seq |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / RNA sequencing |
| Trimmomatic | Removed RNA-seq adapters with Trimmomatic0.32 before STAR GRCh38 alignment, featureCounts and DESeq2. A separate ATAC-seq paragraph also reports Trimmomatic adapter trimming before Bowtie1 and peak analysis. | Methods / RNA sequencing |

XML SHA-256: `28ca67729ea914e96b6e7973efa90054a63834a5f18772413ad3708a2e1b172c`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P125: Genome-wide association analyses identify distinct genetic architectures for early-onset and late-onset depression

Nature Genetics · 2025-11-13 · [DOI](https://doi.org/10.1038/s41588-025-02396-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695632/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Genomic SEM | Genetic covariance and structural equation modelling. | Methods / Genomic SEM |
| LDpred | LD-aware Bayesian polygenic score construction. | Methods / Polygenic risk scores |
| LDSC | Used for SNP heritability estimation. | Methods / GWAS and meta-analysis |
| MAGMA | Used MAGMA1.08 with35kb-upstream/10kb-downstream expanded gene boundaries and a European subset of the high-coverage1000Genomes reference. | Methods / Gene-based tests |
| METAL | GWAS meta-analysis. | Methods / GWAS and meta-analysis |
| MR-PRESSO | MR pleiotropy/outlier sensitivity. | Methods / Mendelian randomization |
| PLINK | Used for LD-based variant selection. | Methods / GWAS and meta-analysis |
| REGENIE | Ran cohort-specific REGENIE GWAS for broad, early-onset, late-onset and case-case MDD comparisons using age, sex and ten PCs; then combined cohort statistics with METAL inverse-variance meta-analysis. | Methods / GWAS and meta-analysis |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Methods / Mendelian randomization |

XML SHA-256: `f35977fb92d9c713b8f0f887bbc688a2475a5ea42207a0edbf260b0ba815cc95`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P126: Rare variant analyses in 51,256 type 2 diabetes cases and 370,487 controls reveal the pathogenicity spectrum of monogenic diabetes genes

Nature Genetics · 2024-10-08 · [DOI](https://doi.org/10.1038/s41588-024-01947-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549050/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| GCTA-COJO | LD-adjusted conditional or joint GWAS analysis. | Methods / Post-association analysis / Identification of the independent set of T2D-associated markers |
| GCTA | Used for genetic association analysis; conditional or joint association analysis. | Methods / Post-association analysis / Identification of the independent set of T2D-associated markers |
| HOMER | Used HOMER-origin TF motif models alongside ENCODE, HOCOMOCO and FactorBook models obtained through MotifDB 1.42.0 for motifbreakR 2.13.7 weighted-sum disruption analysis of noncoding diabetes variants. | Methods / Functional analysis of noncoding variants / In silico interpretation of new noncoding variants |
| METAL | GWAS meta-analysis. | Methods / Association analysis |
| PRS-CS | Inferred type2-diabetes PRS weights with PRS-CS-auto from a European GWAS meta-analysis excluding UKB,using a European UK Biobank LD panel,for later rare-gene carrier stratification. | Methods / Analysis of variants in monogenic diabetes genes / PRSs to stratify carriers of monogenic diabetes variants |
| REGENIE | Ran two-step binary T2D association using REGENIE v2 in UKB/GERA/MGBB and v3 in AoU, with step block sizes 1000/400 and age/sex/BMI/PC/batch covariates. Used approximate Firth plus Firth SE; pThresh 0.999 for UKB/GERA/MGBB and 0.05 for AoU. | Methods / Association analysis |

XML SHA-256: `52c69604a05c9f2c48debb522594ea3f39de3a7ccf0e701fed27530c99bc7bf5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P127: Computationally efficient meta-analysis of gene-based tests using summary statistics in large-scale genetic studies

Nature Genetics · 2025-11-12 · [DOI](https://doi.org/10.1038/s41588-025-02390-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695653/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ACAT | Cauchy aggregation of association evidence. | Methods / Computing gene-based tests from summary statistics |
| GCTA-COJO | LD-adjusted conditional or joint GWAS analysis. | Methods / Conditional analysis |
| MetaSTAAR | The REMETA authors benchmarked MetaSTAAR 0.9.6.3 on chromosome 20 exome variants in UK Biobank subsets of 25,000 to 200,000 people. They simulated a standard normal quantitative trait without covariates and measured single-core time, peak memory and stored matrix size. | Methods / Computing gene-based tests from summary statistics |
| PolyPhen-2 | Counted PolyPhen2 HDIV and HVAR as separate votes alongside SIFT, LRT and MutationTaster. The paper defines all five, at least one and zero deleterious calls for its gene-based missense masks. | Methods / Variant annotations and gene sets |
| REGENIE | Fit REGENIE step 1 on array genotypes and step 2 on WES variants for multiple traits, retaining all polymorphic variants without a MAC exclusion and emitting HTP statistics for downstream REMETA gene tests. | Results / Methods overview / Single-variant association testing |
| SIFT | Used SIFT as one of five votes on variants from canonical transcripts. All five deleterious calls defined the deleterious mask and at least one defined the possibly deleterious mask. The authors describe a zero-vote group within their missense categories. | Methods / Variant annotations and gene sets |
| SuSiE | Bayesian fine-mapping and credible sets. | Results / Conditional analysis |
| Ensembl VEP | Variant consequence annotation. | Methods / Variant annotations and gene sets |

XML SHA-256: `77606c71ec8c2a524b62e37c7a59014631d5196648c30bd11737ba55d7ac15e5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P128: A multiancestry polygenic risk score for Alzheimer’s disease is associated with cognitive decline and neuropathological hallmarks in diverse populations

Nature Genetics · 2026-08-27 · [DOI](https://doi.org/10.1038/s41588-026-02722-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553296/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ComBat | Batch-effect adjustment. | Methods / AD-related traits / Neuroimaging data |
| GWAMA | GWAS meta-analysis. | Methods / PRS development |
| LDpred | LD-aware Bayesian polygenic score construction. | Methods / PRS evaluation in the ADSP dataset |
| PRS-CS | Inferred separate population-specific Alzheimer disease PRS weights using ancestry-matched 1000 Genomes HapMap3 LD panels; PRSice2 applied scores without clumping before ADGC combination-weight learning and ADSP evaluation. | Methods / PRS development / PRS-CS |
| PRS-CSx | The authors meta-analyzed the two European discovery sets with GWAMA, ran PRS-CSx with ancestry-matched 1000 Genomes references, and used three sets of posterior weights for unclumped PRSice2 scoring. They standardized scores using the full ADSP sample and transferred that scaling to independent ADGC data. | Methods / PRS development / PRS-CSx |
| PRSice | Clumping and thresholding polygenic score construction. | Methods / PRS development / PRSice2 |
| GENESIS | Relatedness and population-substructure assessment. Association of Alzheimer disease polygenic risk scores with disease, adjusting for covariates and a kinship matrix. | Methods / WGS and quality control in the ADSP dataset |

XML SHA-256: `b318d7cad15920ee6ff59627209e75e46087bc52a41a6a87ceae355cca4be752`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P129: Most large structural variants in cancer genomes can be detected without long reads

Nature Genetics · 2023-11-09 · [DOI](https://doi.org/10.1038/s41588-023-01540-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703688/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ASCAT | Allele-specific tumor copy-number analysis. | Methods / Short-read whole-genome sequencing |
| BWA | BWA realignment assessed tumour and normal read support for contigs. Separate BWA-MEM self-alignments in GRCh37 and T2T-CHM13 examined homologous sites relevant to rearrangements. | Methods / Nominating NAHR junctions |
| minimap2 | Mapped ONT tumor/normal reads to GRCh37 using minimap2 2.17 before multiple structural-variant callers and consensus selection. | Methods / Long-read whole-genome sequencing |
| Sniffles | Called structural variants with Sniffles2 2.0.7 on tumor and normal ONT alignments separately, contributing to a two-of-four-caller consensus. | Methods / Long-read whole-genome sequencing |

XML SHA-256: `1f2e71d123a957c43821e96ac278e379a344577931404eb2d4f7c57fb4f2a7b8`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P130: GWAS of multiple neuropathology endophenotypes identifies new risk loci and provides insights into the genetic risk of dementia

Nature Genetics · 2024-10-08 · [DOI](https://doi.org/10.1038/s41588-024-01939-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549054/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Listed BCFtools 1.10.2 with SAMtools, PLINK and R for postprocessing imputed genotypes. Reported frequency and imputation-quality exclusions before further QC. | Methods / Genotype data and quality control |
| coloc | Shared-signal colocalization analysis. | Methods / Statistical analyses / Colocalization analyses |
| FAVOR | Used FAVOR alongside FUMA for variant/gene mapping and functional-enrichment analyses. | Methods / Statistical analyses / FUMA and FAVOR annotation, gene-prioritization and functional enrichment pipeline |
| FUMA | Used FUMA and FAVOR for NPE variant-to-gene prioritization at P ≤ 1e-5 and within 10 kb of a protein-coding transcription start or end site. Ran MAGMA 1.10 gene and MSigDB GO/curated-set tests with gene threshold 2.5e-6 and per-NPE Bonferroni pathway correction. | Methods / Statistical analyses / FUMA and FAVOR annotation, gene-prioritization and functional enrichment pipeline |
| KING | Genetic kinship and relatedness estimation. | Methods / Participants / ROSMAP |
| MAGMA | Used MAGMA1.10 for NPE gene/gene-set analyses in FUMA/FAVOR pipelines; the source describes99.9percent variant-PC variance and an F test,with gene significance2.5e-6 and per-NPE Bonferroni pathway correction. | Methods / Statistical analyses / FUMA and FAVOR annotation, gene-prioritization and functional enrichment pipeline |
| METAL | GWAS meta-analysis. | Methods / Statistical analyses / Single-variant GWAS |
| Minimac | Cohort genotype imputation used TOPMed Imputation Server 1.7.3 and a TOPMed reference through Minimac4; the paper also identifies ROSMAP pre-imputed genotypes received from collaborators. Subsequent filtering removed MAF < 0.1% and imputation quality < 0.8 variants. | Methods / Genotype data and quality control |
| PLINK | Genotype QC, association, relatedness, LD or score calculations. | Methods / Genotype data and quality control |
| SAIGE | Analyzed binary neuropathology phenotypes with SAIGE logistic mixed models and additive variant score tests;SAIGE1.1.3 is listed among null-model packages used in the two-stage analysis. | Methods / Statistical analyses / Single-variant GWAS |
| SAMtools | SAMtools was listed alongside BCFtools, PLINK and R tools for postprocessing imputation results. | Methods / Genotype data and quality control |
| GENESIS | PC-AiR generated ten genetic principal components used as fixed-effect covariates. | Methods / Statistical analyses / Single-variant GWAS |
| SNPRelate | Named in a collective package list for the GRM/null-model stage of cohort association analyses. | Methods / Statistical analyses / Single-variant GWAS |

XML SHA-256: `42855fc8ef19d7ccdf79bee7cc0514baccf199463be2d5b85dfffed42f0fb4ee`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P131: Dissecting pleiotropy between major depressive disorder and physical disease comorbidities

Nature Genetics · 2026-08-26 · [DOI](https://doi.org/10.1038/s41588-026-02735-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553304/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ACAT | Cauchy aggregation of association evidence. | Methods / Biological annotations / Gene expression of second-order factors |
| BEDTools | The authors intersected independent loci across factors and classified a locus as unique when it had no overlap with any other factor. | Methods / Multivariate GWAS / Independent loci and QSNP heterogeneity |
| CAUSE | Fit CAUSE 1.2.0 with MDD and the gastrointestinal common factor in both directions. Used approximately one million random variants for nuisance estimation, exposure P < 0.001 and r² < 0.01 in a Phase 3 European 1000 Genomes panel, comparing Beta(1,2), Beta(1,10) and Beta(1,100) priors on shared-factor fraction q. | Methods / Gastrointestinal factor follow-up analysis / CAUSE |
| coloc | Shared-signal colocalization analysis. | Methods / Biological annotations / Gene expression of second-order factors |
| FUMA | Used FUMA 1.5.2 on multivariate genomic SEM results to clump loci with a 1000 Genomes Phase 3 European reference and the reported r-squared > 0.6 and LD-block distance > 250 kb rules. Later combined FUMA/MAGMA gene associations mapped with 10 kb windows at P < 0.05/19154 with gsMAP expression correlations above 0.50. | Methods / Multivariate GWAS / Independent loci and QSNP heterogeneity |
| FUSION | Transcriptome-wide association and conditional follow-up. | Methods / Biological annotations / Gene expression of second-order factors |
| Genomic SEM | Genetic covariance and structural equation modelling. | Methods / Data selection and processing |
| GSA-MiXeR | Used GSA-MiXeR2.1.1 for exploratory gene-set heritability/enrichment,retaining AIC-positive sets with enrichment above1 and optionally filtering by MAGMA Bonferroni significance. | Methods / Biological annotations / Gene set enrichment |
| gsMap | The authors integrated frontal-cortex CosMx data with GWAS for four disease–depression factors and depression alone. They used Cauchy P values to test 14 cell-type annotations at 0.05/14, then used separate gene-correlation and MAGMA criteria to prioritize genes. | Methods / Biological annotations / gsMAP |
| LCV | The authors fitted LCV to about one million common HapMap3 variants outside the MHC, with major depression as the first trait and the gastrointestinal factor second. They used the LDSC intercept for sample overlap and tested the genetic causality proportion in both directions. | Methods / Gastrointestinal factor follow-up analysis / LCV |
| LDSC | SNP heritability, genetic correlation or functional partitioning. | Methods / LD score regression |
| MAGMA | Used MAGMA gene-set P-values with Bonferroni correction to conservatively prefilter exploratory GSA-MiXeR2.1.1 enrichment results,alongside an unfiltered exploratory report. | Methods / Biological annotations / Gene set enrichment |
| PLINK | Used for LD-based variant selection. | Methods / Multivariate GWAS / Independent loci and QSNP heterogeneity |

XML SHA-256: `d8f120704e4700fbb26e76704600acdde4e7ea6822c8c8dabe7a04d1e5b47353`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P132: Genetics and epidemiology of mutational barcode-defined clonal hematopoiesis

Nature Genetics · 2023-11-06 · [DOI](https://doi.org/10.1038/s41588-023-01555-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10703693/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BOLT-LMM | Linear mixed-model GWAS. | Methods / CH GWAS / CH GWAS, association testing and meta-analysis |
| BWA | The UK Biobank analysis used BWA-MEM with a GRCh38 reference containing alternate, decoy and HLA sequence. Icelandic NovaSeq data used 0.7.10 with hg38 before indel realignment. | Methods / WGS for CH case definition / UKB |
| coloc | Shared-signal colocalization analysis. | Methods / CH GWAS / RNA eQTL and sQTL analysis |
| GATK | For UKB, trained BaseRecalibrator with dbSNP138 and known indel resources, applied the table by chromosome, then ran HaplotypeCaller and GenotypeGVCFs separately for each sample. The Icelandic NovaSeq branch used legacy IndelRealigner and callers and omitted BQSR. | Methods / WGS for CH case definition / UKB |
| Graphtyper | Graph-based genotyping. | Methods / CH GWAS / Genotyping, WGS and imputation |
| kallisto | Estimated transcript abundances with kallisto after the study's personalized-genome RNA-seq workflow,then used BOLT-LMM for additive cis-eQTL tests with artifact/demographic/blood-cell/100LOCO-PC adjustment. | Methods / CH GWAS / RNA eQTL and sQTL analysis |
| LeafCutter | Used LeafCutter0.2.6 to quantify RNA alternative splicing before additive genetic association tests on quantile-normalized junction PSI phenotypes. | Methods / CH GWAS / RNA eQTL and sQTL analysis |
| Picard | Marked duplicates with 2.20.3 before GATK base recalibration in one workflow. A separate workflow removed duplicates with 1.117 after alignment and indel realignment. | Methods / WGS for CH case definition / UKB |
| SKAT-O | Adaptive burden/kernel rare-variant testing. | Methods / Somatic genetics / Gene-based somatic mutation burden testing |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / CH GWAS / RNA eQTL and sQTL analysis |
| Strelka2 | Somatic SNV and short-indel calling. | Methods / WGS for CH case definition / Definition of CPLD-CH |
| Ensembl VEP | Variant consequence annotation. | Methods / WGS for CH case definition / Definition of CPLD-CH |

XML SHA-256: `3c71952c0b5cda7ed9b9aa4b719e22be08396c5943cafef6973884971326911f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P133: Genome-scale CRISPR screens identify PTGES3 as a direct modulator of androgen receptor function in advanced prostate cancer

Nature Genetics · 2025-11-05 · [DOI](https://doi.org/10.1038/s41588-025-02388-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695660/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ProteinProphet | Mapped validated peptides to proteins in the reported 1% FDR workflow before label-free intensity analysis. | Methods / Mass spectrometry |
| PeptideProphet | Statistically validated peptide identification results before protein inference in the reported 1% FDR workflow. | Methods / Mass spectrometry |
| MSFragger | Searched the human UniProt sequence database within FragPipe using the reported default label-free quantification settings. | Methods / Mass spectrometry |
| FragPipe | Used the FragPipe label-free quantification workflow with human UniProt, adding contaminants and decoys, to produce intensities for the downstream comparison. | Methods / Mass spectrometry |
| AlphaFold | The authors credit AlphaFold3 alongside experimental PDB structures. Figure 4 and Extended Data Fig. 7 identify models of the androgen receptor and PTGES3 interaction. The methods describe displaying pLDDT confidence. | Methods / Structural modeling of AR–PTGES3 complexes |
| BEDTools | The authors used BEDTools to exclude ENCODE blacklist intervals from alignments after mapping-quality filtering. | Methods / ChIP–seq data analyses |
| Bowtie 2 | Aligned trimmed ATAC-seq reads to GRCh38decoy using very-sensitive mode and selected uniquely mapped alignments. | Methods / ATAC-seq data processing |
| BWA | BWA-MEM aligned trimmed ChIP-seq reads to hg38 for the study’s chromatin analyses. | Methods / ChIP–seq data analyses |
| ChIPseeker | Annotated ATAC-seq peaks with ChIPseeker using hg38 GENCODE version 30 annotations after the reported alignment, filtering, peak-calling and DESeq2 workflow. | Methods / ATAC-seq data processing |
| Cutadapt | Trimmed single-end RNA-seq FASTQs and removed Illumina Nextera adapters from paired-end ATAC-seq FASTQs with Cutadapt 2.6, using -q 10 and -m 20 in both assays. FastQC assessed the trimmed reads before assay-specific alignment. | Methods / RNA sequencing |
| deepTools | Used deepTools3.5.4 bamCoverage with RPGC for ChIP-seq and computeMatrix/plotHeatmap around genomic features. Separate ATAC preprocessing used alignmentSieve ATACshift in deepTools3.3.2, applying+4/-5 read-start shifts. | Methods / ChIP–seq data analyses |
| DESeq2 | Used DESeq2 Wald statistics to rank genes for fgsea, and separately fit RNA-seq PTGES3 knockdown/control and ATAC-seq accessible-region differences, applying adjusted P<0.05 and absolute log2FC>1 selection. | Methods / STRING and gene set enrichment analysis |
| FastQC | Evaluated trimming and overall read quality after Cutadapt in both RNA-seq and ATAC-seq libraries. | Methods / RNA sequencing |
| fgsea | Ran preranked fgsea on DESeq2 Wald statistics against downloaded MSigDB Hallmark gene sets. | Methods / STRING and gene set enrichment analysis |
| HOMER | Applied the HOMER 4.11 Known Motif Discovery approach to motifs in prostate-cancer ChIP-seq analyses after separately defined alignment, filtering and MACS3 peak calling. | Methods / ChIP–seq data analyses |
| Integrative Genomics Viewer (IGV) | Obtained ChIP-seq visualization snapshots with IGV v2.19.1 from RPGC-normalized BigWig tracks generated by deepTools bamCoverage. | Methods / ChIP–seq data analyses |
| MACS | Called ChIP peaks with MACS3 3.0.0 at Q-value 0.01. In a separate ATAC pipeline, called MACS2 2.2.5 BAMPE narrow peaks at q-value 0.05 with no model, bedGraph, keep-all duplicates and summits after Tn5 correction. | Methods / ChIP–seq data analyses |
| MEME | Discovered motifs de novo in differentially accessible ATAC-seq peaks assigned to promoter/intergenic regions, then used Tomtom to annotate similarities to known JASPAR motifs. | Methods / ATAC-seq data processing / Over-representation analysis / TF binding analysis |
| MetaboAnalyst | Compared FragPipe protein intensities between sgPTGES3 and control after filtering features with more than 50% missing values, KNN imputation, log transformation and normalization. The methods report two-sided Welch tests and raw p < 0.05, and jointly attribute statistics and visualization to RStudio and MetaboAnalyst 5.0. | Methods / Mass spectrometry |
| Picard | Removed duplicates with MarkDuplicates 2.25.1 in one chromatin workflow. Another explicitly set REMOVE_DUPLICATES=true after SAMtools sorting. | Methods / ChIP–seq data analyses |
| PyMOL | Performed structural alignments and figure rendering of experimental/AlphaFold3 AR-PTGES3 complex models with PyMOL. | Methods / Structural modeling of AR–PTGES3 complexes |
| Rsubread | Used the Rsubread counting interface for uniquely mapped single-end RNA-seq exon-to-gene counts with junction reporting, and separately for paired-end ATAC counts over shared nonoverlapping peak regions. | Methods / RNA sequencing |
| SAMtools | One assay removed alignments below MAPQ 30. A separate assay converted SAM to BAM and sorted it with version 1.9 before Picard duplicate marking. | Methods / ChIP–seq data analyses |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / RNA sequencing |
| Tomtom | Annotated MEME-discovered motifs from differentially accessible promoter/intergenic ATAC peaks by comparing them to known JASPAR motifs with Tomtom. | Methods / ATAC-seq data processing / Over-representation analysis / TF binding analysis |
| Trimmomatic | Trimmed ChIP-seq FASTQ reads with Trimmomatic0.39 before BWA-MEM hg38 alignment, MAPQ30/blacklist/duplicate filtering and MACS3 peaks; deepTools later supplied RPGC tracks and heatmaps. | Methods / ChIP–seq data analyses |

XML SHA-256: `f70438623e8599bd86e6c1b747ee584bd36e8afbc84d715badca1641edf29f25`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P134: Developmental and MAPK-responsive transcription factors regulate distinct malignant cell states and associated genetic dependencies in pancreatic cancer

Nature Genetics · 2026-08-26 · [DOI](https://doi.org/10.1038/s41588-026-02714-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553295/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ARACNe | Inferred the PDA regulatory networks used for metaVIPER protein-activity analysis from PDA samples with ARACNe. | Methods / Single-cell analysis |
| aREA | Used analytic rank-based enrichment analysis to assess conservation of Elyada-derived cell-state signatures across independent malignant-cell cohorts, cell lines and a PDX model. Also compared the 50 most activated and 50 most inactivated patient-signature proteins with cell-line protein-activity ranks using a two-sided aREA test. | Methods / Single-cell analysis |
| biomaRt | Used biomaRt together with kallisto0.44.0 and tximport for GRCh38 mRNA/ncRNA gene-expression quantification from PLATE-seq drug-perturbation libraries. | Methods / Drug perturbation assays |
| Cell Ranger | Processed lineage-tracing cell-line scRNA-seq with Cell Ranger v3.0.2, aligning FASTQs to human GRCh38-2020-A. | Methods / Single-cell lineage tracing |
| GSEA | Ranked gene-set enrichment. | Methods / Pooled TF overexpression assay (scRNA-seq) / CRISPR KO library design (in vivo) |
| kallisto | Used kallisto0.44.0 with sequence-specific bias correction for single-end PLATE-seq ORF perturbations,then aggregated transcript counts by Entrez IDs. A related drug PLATE-seq experiment used kallisto with tximport/biomaRt. | Methods / TF overexpression assay (PLATE-seq) |
| Louvain | Applied Seurat Louvain to malignant pancreatic cell profiles, including metaVIPER regulator activities to identify six regulatory states. | Methods / Single-cell analysis |
| metaVIPER | Transformed gene-expression profiles into protein activities with metaVIPER using four bulk PDA regulatory networks and one single-cell PDA network,then analyzed malignant-cell states. | Methods / Single-cell analysis |
| Monocle | Inferred Monocle pseudotrajectories from metaVIPER protein-activity profiles of 1,856 malignant pancreatic cells, alongside separate Seurat/Louvain state clustering. | Methods / Single-cell analysis |
| Seurat | Used for cell clustering. | Methods / Single-cell analysis |
| ShortRead | Assessed each PLATE-seq sample's sequencing-data quality with the ShortRead package. | Methods / Drug perturbation assays |
| Signac | Reported differential accessible peaks from logistic regression implemented in Signac in the Figure 5g analysis of lineage-associated states. | Results / Barcode lineage tracing reveals mutation-independent plasticity |
| tximport | Used tximport with kallisto0.44.0 and biomaRt to quantify GRCh38 mRNA/ncRNA gene expression from drug-perturbed pancreatic-cell PLATE-seq libraries. | Methods / Drug perturbation assays |
| UMI-tools | Collapsed similar lineage barcodes in the pooled libraries across time points and cell lines, allowing at most three mismatches. The reference barcode list supported assignment of cells to lineages. | Methods / Single-cell lineage tracing |
| VIPER | Used Student’s t-test implemented in the VIPER package on normalized unperturbed GLS-versus-MOS cell-line expression profiles to construct a differential-expression signature; metaVIPER then converted that signature to protein activities. | Methods / TF overexpression assay (PLATE-seq) |

XML SHA-256: `6d2d8ed42a631cd6643f540253101197fc76f8b489be13e2a9e6c32a2ee99c8c`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P135: An atlas of genetic determinants of forearm fracture

Nature Genetics · 2023-11-02 · [DOI](https://doi.org/10.1038/s41588-023-01527-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10632131/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ANNOVAR | Within the FUMA analysis, used ANNOVAR to categorize coding or splicing consequences for forearm-fracture association signals and correlated SNPs at r² > 0.8. | Methods / Functional annotation |
| CADD | Variant deleteriousness annotation. | Methods / Functional annotation |
| GCTA-COJO | LD-adjusted conditional or joint GWAS analysis. | Methods / Multi-SNP-based conditional and joint association analysis |
| FUMA | Used FUMA to integrate forearm-fracture lead variants and correlated variants at r-squared > 0.8 with ANNOVAR coding/splicing annotation and GTEx 8 cis-eQTLs. SNP2GENE-mapped genes were used for enrichment; follow-up also considered CADD 1.4 and RegulomeDB 1.1 annotations. | Methods / Functional annotation |
| GCTA | Used for LD-based variant selection; genetic association analysis; conditional or joint association analysis. | Methods / Multi-SNP-based conditional and joint association analysis |
| LDSC | Used for cross-trait genetic correlation. | Methods / Genetic correlation |
| METAL | GWAS meta-analysis. | Methods / GWAS and meta-analysis |
| MR-PRESSO | MR pleiotropy/outlier sensitivity. | Methods / MR analysis of risk factors for fractures |
| PLINK | Used for genetic association analysis. | Methods / GWAS and meta-analysis |
| SAIGE | Contributing forearm-fracture cohorts used SAIGE or PLINK logistic models for additive per-allele SNP effects,with sex,age/age-squared,PCs,study site and family structure as applicable. | Methods / GWAS and meta-analysis |

XML SHA-256: `0c44b9e6179811684c6fb08bc74539310819e478131a5ec14a6b2ef51c150098`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P136: Population-specific putative causal variants shape quantitative traits

Nature Genetics · 2024-10-03 · [DOI](https://doi.org/10.1038/s41588-024-01913-5) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525193/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BWA | The Burrows–Wheeler Aligner mapped whole-genome reads to hg19 during construction of the imputation reference panel. Duplicate removal followed alignment. | Methods / WGS and creation of the imputation reference panel |
| BOLT-LMM | Linear mixed-model GWAS. | Methods / Quantitative phenotype curation, QC and normalization |
| FINEMAP | Fine-mapped significant BBJ and corresponding UKB loci using FINEMAP 1.4. The released script uses the largest GWAS sample count at a locus, reads the dosage BCOR panel, allows the sample counts to differ and runs causal caps of both 10 and 20. The paper describes refitting loci that reach 10 inferred signals. | Methods / Statistical fine-mapping |
| GATK | Used HaplotypeCaller and GenotypeGVCFs for BBJ sequences, with editions distinguished for high- and medium-coverage data and 3.8-0 for joint calling. Applied coverage-specific depth thresholds. | Methods / WGS and creation of the imputation reference panel |
| IMPUTE | Genotype imputation. | Methods / WGS and creation of the imputation reference panel |
| LDSC | Used for association inflation assessment. | Methods / LD Score regression |
| LDstore | LDstore 2.0 used dosages from the first BioBank Japan cohort for fine-mapping the Japanese meta-analysis and dosages from White British UK Biobank participants for the UK analysis. The archived script writes BDOSE and BCOR and passes BCOR to FINEMAP 1.4. | Methods / Statistical fine-mapping |
| METAL | GWAS meta-analysis. | Methods / Quantitative and case-control association analysis and meta-analysis |
| Minimac | Separately prephased BBJ first cohort with SHAPEIT2 2.837 and BBJ second/NCGG cohorts with EAGLE2 2.39, then performed genome-wide imputation using Minimac4 1.0.0 after sample overlap and variant concordance/QC exclusions. | Methods / Haplotype phasing and imputation |
| PLINK 2 | Used for genetic association analysis. | Methods / Quantitative and case-control association analysis and meta-analysis |
| PyMOL | Visualized protein structures from PDB6KN8,5LGD and5DO7 with PyMOL for Troponin-T,CD36 and ABCG5/ABCG8. | Methods / Protein visualization |
| SHAPEIT | Phased the BBJ first cohort with SHAPEIT2, reported as v.2.837, before Minimac4 imputation. The separately supplied ToMMo dataset used SHAPEIT2 v2.R837 before IMPUTE2 imputation. | Methods / Haplotype phasing and imputation |
| UCSC liftOver | Mapped ENCODE DHS and conserved-footprint positions to hg19 before variant-overlap and regulatory-element/tissue enrichment analyses. | Methods / Regulatory element and tissue enrichment analysis |
| Ensembl VEP | Variant consequence annotation. | Methods / Variant annotation |

XML SHA-256: `e6075d2ebd3679fe39ea74b8d4c15e1c5e8d7d1a206c4cd4ba5227d13fb7880f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P137: Epigenetically driven and early immune evasion in colorectal cancer evolution

Nature Genetics · 2025-11-05 · [DOI](https://doi.org/10.1038/s41588-025-02349-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BWA | Picard produced FASTQ from unmapped BAM. BWA-MEM aligned the reads to GRCh38/hg38 before downstream analysis. | Methods / Processing of sequencing data |
| DESeq2 | Used DESeq2 variance stabilization for between-sample comparisons of the same gene. TPM was described separately for constitutive gene-expression comparisons; an EPICC 2.Rmd script was referenced. | Methods / Processing of sequencing data |
| GenomicRanges | Genomic-range containers and overlap operations in R. | Methods / SCAA and SCAA loss analysis / TF analysis |
| Mutect2 | Somatic SNV and short-indel calling. | Methods / Processing of sequencing data |
| Picard | Exported FASTQs with SamToFastq and restored the unmapped BAM metadata using MergeBamAlignment after BWA-MEM alignment and before fgbio UMI grouping. | Methods / Processing of sequencing data |
| Strelka2 | Somatic SNV and short-indel calling. | Methods / Immune escape prediction / Mutations in HLA |

XML SHA-256: `d88f004ec6aaa0a27733fb9485e793fa9dc4672b5af4d3154b970485b90de81a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P138: Predictive design of tissue-specific mammalian enhancers that function in the mouse embryo

Nature genetics · 2026-08-25 · [DOI](https://doi.org/10.1038/s41588-026-02729-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553301/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AUCell | Using public mouse embryo single-cell expression, the authors ranked genes within cells with AUCell R 1.26.0 and scored previously defined transcription-factor groups plus an ‘other TFs’ group. They z-scored and averaged the activities by cell type for Extended Data Fig. 3c. | Methods / Single-cell RNA-seq analyses |
| DeepSTARR | Predicted log2(mean ATAC treatment-pileup signal+1) from 1001-base one-hot sequences using a modified DeepSTARR CNN, duplicate runs and three held-out folds. | Methods / Sequence-to-accessibility models / Model architecture and training. |
| MACS | Called mouse embryo ATAC peaks per biological replicate and on merged reads using MACS2 2.2.5 with BAM, mouse genome shortcut, no model, shift -100, extension 200 and keep-all duplicates. Retained peaks supported in both replicates and merged data; used treatment pileup for region-mean accessibility targets. | Methods / Processing of ATAC-seq chromatin accessibility data / Peak calling. |
| SAMtools | The authors merged previously mapped day-11.5 mouse ATAC-seq biological replicates and called peaks on both individual and pooled alignments. | Methods / Processing of ATAC-seq chromatin accessibility data / Peak calling. |
| UCSC bedGraphToBigWig | Converted MACS2 ATAC-seq bedGraph pileup tracks to bigWig after processing mm10 embryo reads and calling peaks on separate and merged biological replicates. | Methods / Processing of ATAC-seq chromatin accessibility data / Peak calling. |

XML SHA-256: `6d21824b8b7b9eb63f2b3c49f6452b00ec2a3c5f1cf17b9cbe5dd5b6ee6cc5bf`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P139: Context transcription factors establish cooperative environments and mediate enhancer communication

Nature Genetics · 2024-10-03 · [DOI](https://doi.org/10.1038/s41588-024-01892-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525195/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BSgenome | The authors described bringing ENCODE GM12878 domain coordinates onto hg19 and named BSgenome.Hsapiens.UCSC.hg19 1.4.3 as the genome reference for comparing domain membership. | Methods / CM quality control |
| BWA | BWA-MEM aligned GM12878 ATAC-seq reads to Ensembl GRCh37 release 75. A separate allele-specific analysis reports the BWA revision before Picard duplicate marking and FreeBayes allele counting. | Methods / GM12878 ATAC–seq processing and peak scoring |
| ChIPseeker | Applied ChIPseeker annotatePeak with TxDb.Hsapiens.UCSC.hg19.knownGene annotations to retain enhancers for caQTL/no-effect SNP sets. Separately sampled 25,000 reference peaks and retained distal/intron categories, yielding approximately 21,000 putative reference enhancers. | Methods / Defining enhancer categories |
| deepTools | Converted sorted/indexed GM12878 ATAC BAMs to bigWig with deepTools3.5.0 bamCoverage; downstream enhancer accessibility summed counts in±350bp around peak centers. | Methods / GM12878 ATAC–seq processing and peak scoring |
| DESeq2 | Used DESeq2 for expression changes in BET-inhibitor-treated cardiomyocytes, keeping genes with at least 10 counts across replicates before differential analysis. | Methods / Assessing BETi sensitivity in CMs |
| MEME | Named MEME Suite as the provider of Tomtom for motif-similarity comparisons. Hierarchically clustered similarities and summarized TF-class motif pairs passing q < 0.1. | Methods / Analysis of TF BS syntax |
| Picard | Marked duplicates after BWA-MEM alignment on GRCh37, before allele counts were obtained with FreeBayes. | Methods / ASA in GM12878 |
| Rsubread | Used Rsubread to load the processed paired-end RNA-seq data into R after separate STAR alignment and SAMtools sorting, indexing and deduplication, before DESeq2 testing. | Methods / Assessing BETi sensitivity in CMs |
| SAMtools | One procedure sorted and indexed alignments before bigWig generation. A second sorted, indexed and deduplicated STAR alignments before Rsubread analysis. | Methods / GM12878 ATAC–seq processing and peak scoring |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Assessing BETi sensitivity in CMs |
| Tomtom | Computed motif similarities with Tomtom using stated default settings, visualized them by hierarchical clustering, and summarized similar pairs passing q < 0.1 as fractions of possible motif pairs within TF classes. | Methods / Analysis of TF BS syntax |

XML SHA-256: `3e30aea6621a602bcd402a2e1ced0d8f4d08f298749bb7a586c813a85872cae0`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P140: Genetic associations with educational fields

Nature Genetics · 2025-11-04 · [DOI](https://doi.org/10.1038/s41588-025-02391-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695639/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| fastGWA | MoBa used GCTA’s fastGWA-GLMM binary mode for ten educational fields, with a sparse relatedness matrix and saddlepoint adjustment for case-control imbalance. MoBa also ran adjusted and sex-specific follow-up analyses. | Methods / Analyses / GWA meta-analyses |
| FUMA | Used FUMA to clump association results with lead P = 5e-8, candidate GWAS P = 0.05, LD thresholds r-squared 0.6 and 0.1 and the 1000 Genomes Phase 3 reference. | Methods / Analyses / GWA meta-analyses |
| GCTA | Used for genetic association analysis. | Methods / Analyses / GWA meta-analyses |
| Genomic SEM | Genetic covariance and structural equation modelling. | Methods / Analyses / GWAS-by-subtraction analyses controlling for educational attainment |
| IMPUTE | Genotype imputation. | Methods / Genetic data QC / MoBa |
| LDSC | SNP heritability, genetic correlation or functional partitioning. | Methods / Analyses / SNP-based heritability analyses |
| METAL | GWAS meta-analysis. | Methods / Analyses / GWA meta-analyses |
| REGENIE | Used REGENIE 2.2.4 binary association with Firth correction for educational-field phenotypes in FinnGen. MoBa used the separate GCTA FastGWA-GLMM procedure. | Methods / Analyses / GWA meta-analyses |
| SBayesR | Bayesian mixture polygenic score estimation. | Methods / Measures / PGIs in Dutch Lifelines |

XML SHA-256: `0fe7de7050ee813d37932b53c07cb52cc920edf4270ad1eff0ae121aaa0d71cc`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P141: Rare variant effect estimation and polygenic risk prediction

Nature Genetics · 2026-08-17 · [DOI](https://doi.org/10.1038/s41588-026-02705-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553284/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| LOFTEE | Generated gene groups with the LoF transcript effect estimator. High-confidence LoF calls defined the LoF class; low-confidence calls entered the missense class. | Methods / UKB data analysis |
| PheWAS R package | The authors mapped ICD-10 diagnoses to phecodes to define binary phenotypes for the rare-variant study. | Methods / UKB data analysis |
| RareEffect | The authors used RareEffect to estimate gene-level heritability and variant effects by empirical Bayes shrinkage. They assessed signed estimates in UK Biobank exomes and used the estimated effects in rare-variant risk scores. | Results / UKB WES data analysis |
| AlphaMissense | Compared AlphaMissense-based rare variant polygenic scores with RareEffect, PrimateAI-3D and DeepRVAT in the UK Biobank exome analysis. | Methods / Rare variant PRS calculation |
| DeepRVAT | The RareEffect study benchmarked DeepRVAT by selecting genes through its discovery pipeline and averaging scores from its 30 pretrained models using 34 annotations. Supplementary Note 2 describes three cholesterol phenotypes. The authors estimated DeepRVAT gene weights in 133,125 UK Biobank 200K participants, and evaluated methods on a common 33,125-person test set. | Methods / Rare variant PRS calculation |
| PRS-CS | Used PRS-CS as an alternative method for the common-variant PRS component when comparing and combining it with separately estimated rare-variant scores. | Methods / Rare variant PRS calculation |
| SAIGE | Used the SAIGE step1 average-information null-GLMM fitting approach and SAIGE two-sided single-variant score-test P values in the RareEffect analyses. | Methods / Fitting the null generalized mixed model (step 1) |
| SAIGE-GENE | Used SAIGE-GENE+ gene-level P values for burden/SKAT-O comparisons and selection of genes for rare-variant PRS;the training-set selection used P<2.5e-6,or the top ten genes when fewer passed. | Methods / Rare variant PRS calculation |
| SBayesR | Bayesian mixture polygenic score estimation. | Methods / Rare variant PRS calculation |
| SKAT-O | Adaptive burden/kernel rare-variant testing. | Results / UKB WES data analysis |

XML SHA-256: `a9307238319b75e931cf3fd7e78604889ea61ea9d2848c78339092c955e4b8a3`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P142: Mosaic chromosomal alterations in blood across ancestries using whole-genome sequencing

Nature Genetics · 2023-10-30 · [DOI](https://doi.org/10.1038/s41588-023-01553-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10632132/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ANNOVAR | Used ANNOVAR annotations to select exonic and potentially splice-affecting variants for ATM and MPL association analyses. | Methods / Association analyses |
| LOFTEE | Used high-confidence LOFTEE loss-of-function predictions in the coding_filter1 rare-variant mask, with separate qualifying missense variants; retained the coding set when adding regulatory variants for coding_noncoding_filter1. | Methods / Association analyses |
| RFMix | Local ancestry inference. | Methods / Estimation of genetic ancestry proportions |
| Ensembl VEP | Variant consequence annotation. | Methods / Association analyses |
| GENESIS | Generalized linear mixed-model association tests in cis and trans, with a sparse fourth-degree PC-Relate kinship matrix as a random effect. | Methods / Association analyses |

XML SHA-256: `03028ba5e150ca461688b1c933746b720067aef46a9353621c4d7b38262d53e4`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P143: MHC Hammer reveals genetic and non-genetic HLA disruption in cancer evolution

Nature Genetics · 2024-10-02 · [DOI](https://doi.org/10.1038/s41588-024-01883-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525181/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ASCAT | Allele-specific tumor copy-number analysis. | Methods / The TCGA cohort |
| GATK | Required PASS from FilterMutectCalls, ten alternate-supporting reads and passing sample/gene WES filters in the MHC Hammer mutation analysis. | Methods / The MHC Hammer pipeline / Filters implemented for somatic HLA mutations |
| Nextflow | Provided MHC Hammer as a Nextflow workflow for allele-specific HLA somatic mutation, loss of heterozygosity, repression and alternative-splicing analysis using WES and RNA-seq data. | Results / A pipeline to evaluate HLA disruption |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Calling alternative splicing in all protein-coding genes |
| Ensembl VEP | Variant consequence annotation. | Methods / The MHC Hammer pipeline / Filters implemented for somatic HLA mutations |

XML SHA-256: `e453ab0b8a0631ac65243f10fc5e52a1d246024f8236a9a15322eaceda27c987`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P144: Functionally dominant hotspot mutations of mitochondrial ribosomal RNA genes in cancer

Nature Genetics · 2025-11-03 · [DOI](https://doi.org/10.1038/s41588-025-02374-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Cell Ranger | Aligned joint single-cell RNA and ATAC reads to human GRCh38 using CellRanger-Arc v2.0.2. | Methods / Analysis of single-cell RNA sequencing and ATAC-seq and calculation of heteroplasmy |
| fgsea | Ranked genes by decreasing Spearman correlation between expression and m.1227G>A heteroplasmy, then ran fgsea with the C5 GO collection to identify enriched or downregulated pathways. | Methods / Gene set enrichment analysis |
| GSEA | Ranked gene-set enrichment. | Methods / Correlation of gene expression and heteroplasmy |
| MaxQuant | Mass-spectrometry proteomic identification and quantification. | Methods / Analysis of proteomic data |
| Mutect2 | Somatic SNV and short-indel calling. | Methods / Somatic mitochondrial mutation calling |
| SAMtools | An in-house paired tumor–normal caller used SAMtools mpileup. The authors intersected its calls with mitochondrial-mode Mutect2 results. | Methods / Somatic mitochondrial mutation calling |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Analysis of single-cell RNA sequencing and ATAC-seq and calculation of heteroplasmy |

XML SHA-256: `880d3a8bb266dbd6172236f4d27161feaf2e49a239b502d71822657893588723`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P145: PLCG2 downregulation impairs synaptic function and increases Alzheimer’s disease hallmarks in neuronal cultures

Nature Genetics · 2026-08-14 · [DOI](https://doi.org/10.1038/s41588-026-02709-5) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553309/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AUCell | The study used pyscenic.aucell to score the inferred transcription-factor regulons across the entire single-nucleus dataset. The preceding pySCENIC 0.12.1 inference used 20,000 sampled nuclei. Scores were averaged by sample and cell type before comparing selected regulons. | Methods / snRNA-seq of hNCs / Regulon analysis |
| BCFtools | Converted multiallelic sites to biallelic variants and left-aligned them with BCFtools 1.10 before downstream filtering and VEP annotation. | Methods / WES data |
| CellChat | Used CellChat2.2.0 with CellChatDB.human excluding non-protein signaling. Replicates were pooled within each condition for default overexpression/communication inference, min.samples3/min.cells10 communication filtering, pathways and incoming/outgoing strengths. Strength differences above0.25 were followed by separate per-sample inference and Wilcoxon comparisons across conditions. | Methods / snRNA-seq of hNCs / Cell–cell communication |
| Cell Ranger | Processed four multiplexed nuclei libraries using Cell Ranger multi in Multiplex Flex mode with GRCh38-2024-A and the v1.1.0_GRCh38-2024-A human probe set. | Methods / snRNA-seq of hNCs / snRNA-seq data preprocessing and annotation |
| DESeq2 | Used DESeq2 1.40.2 on cell-type pseudobulk profiles from SoupX-corrected counts, estimating size factors on the unfiltered pseudobulk population before fitting filtered genes. Adjusted mitochondrial/ambient/batch covariates and selected FDR<0.05, absolute log2FC>0.5. A separate dementia comparison used 70 donors and eight covariates. | Methods / snRNA-seq of hNCs / Differential expression and pathway enrichment analysis |
| Harmony | RunHarmony corrected sample-specific variability in PCs computed from residuals for 3,000 variable genes. The analysis used the leading corrected components downstream. | Methods / snRNA-seq of hNCs / snRNA-seq data preprocessing and annotation |
| Louvain | Used Seurat FindClusters at 0.5 on a shared-neighbor graph of corrected components for nucleus annotation. | Methods / snRNA-seq of hNCs / snRNA-seq data preprocessing and annotation |
| SCENIC | Single-cell regulatory network inference. | Methods / snRNA-seq of hNCs / Regulon analysis |
| sctransform | Used Seurat 5.2.1 SCTransform with mitochondrial-percent regression, then top-3000 residual features, 20 principal components and Harmony. | Methods / snRNA-seq of hNCs / snRNA-seq data preprocessing and annotation |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Analysis of snRNA-seq datasets of human brains |
| SoupX | Estimated ambient contamination with SoupX1.6.2 autoEstCont and corrected the count matrix with adjustCounts, using supplied raw matrices, filtered counts and clusters. | Methods / snRNA-seq of hNCs / snRNA-seq data preprocessing and annotation |
| UCell | Applied AddModuleScore_UCell to a 25-gene maturation signature with maxRank 1,500. Scores were averaged by donor and cell type. | Methods / snRNA-seq of hNCs / Neuronal maturation score calculation |
| Ensembl VEP | Variant consequence annotation. | Methods / WES data |
| cisTarget | Used pySCENIC0.12.1/GRNBoost2 on20000 sampled normalized/log-transformed nuclei with hg38_10kbp_up_10kbp_down_full_tx_v10 rankings and motifs-v10nr TF motifs from the cis-target database; then AUCell on the full dataset. | Methods / snRNA-seq of hNCs / Regulon analysis |

XML SHA-256: `9fdbbf6616ee60cf8d1b808afb0ab48d16a2e156eb5d9dbdd8602fd405fc3b46`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P146: Effects of psoriasis and psoralen exposure on the somatic mutation landscape of the skin

Nature Genetics · 2023-10-26 · [DOI](https://doi.org/10.1038/s41588-023-01545-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10632143/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BSgenome | The authors used BSgenome 1.60.0 with MutationalPatterns 3.4.0 to visualize trinucleotide and pentanucleotide mutation spectra associated with psoralen exposure. | Methods / Mutational signatures / Characterization of the psoralen signature |
| ASCAT | Allele-specific tumor copy-number analysis. | Methods / Somatic mutation calling / Structural variant calling in the exome data with allele-specific copy number analysis of tumors |
| BEDTools | BEDTools intersect counted mutations overlapping annotated genes in each bin. | Methods / Mutational signatures / Characterization of the psoralen signature |
| BWA | BWA-MEM aligned paired-end exome reads to hg38 before on-target coverage and somatic analyses. | Methods / DNA sequencing / Whole-exome sequencing |
| dndscv | Estimated gene-level dN/dS across lesional and nonlesional skin and global selection for11 predefined gene sets; the figure description identifies a pentanucleotide model for pathway-level estimates. | Methods / Selection and driver analyses / Exome-wide driver discovery |
| Picard | Computed duplicate statistics with Picard after biobambam marked PCR duplicates. A second passage cited the Picard SAM flag reference when explaining filters. | Methods / DNA sequencing / Whole-exome sequencing |
| SAMtools | SAMtools depth measured on-target coverage using bases and reads with quality scores reported as greater than 30. | Methods / DNA sequencing / Whole-exome sequencing |
| ConstructASCATFiles | Extracts coverage and BAF for common dbSNP150 GRCh38p7 sites inside the exome panel. | Supplementary PDF, physical page 7; https://pmc-oa-opendata.s3.amazonaws.com/PMC10632143.1/41588_2023_1545_MOESM1_ESM.pdf?md5=1404318e1881cb07856cda7892f268d2 |
| PREASCAT | Performs coverage QC/PCA and generates normalized logR and BAF before ASCAT fitting. | Supplementary PDF, physical page 7; https://pmc-oa-opendata.s3.amazonaws.com/PMC10632143.1/41588_2023_1545_MOESM1_ESM.pdf?md5=1404318e1881cb07856cda7892f268d2 |

XML SHA-256: `bbf17164639a6bbbb9d2437e32807e743c69abae1be5d1e39a9d8d83dcbdf46d`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P147: Liability threshold model-based disease risk prediction based on electronic health record phenotypes

Nature Genetics · 2025-11-03 · [DOI](https://doi.org/10.1038/s41588-025-02370-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597826/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PheWAS R package | The authors used the PheWAS R library and PheCode Map 1.2 to generate 1,866 binary phenotypes from eMERGE-III records. The reported 1.2 version identifies the map. | Results / Applications to eMERGE |
| SoftImpute | Imputed missing targets using nontarget phenotypes. Selected lambda by tenfold cross-validation using mean squared error between imputed and observed values. | Methods / SoftImpute |
| AutoComplete | Described AutoComplete as a nonlinear imputation approach. The study selected SoftImpute for its empirical comparison with LTPI. | Methods / Missing value handling in EHR data |
| LDSC | Used for SNP heritability estimation. | Methods / Liability threshold model / Extension to multiple traits |
| LTPI | LTPI estimated posterior genetic liability from electronic health record phenotypes. The authors evaluated chronic kidney disease prediction in eMERGE and used LTPI scores as phenotypes for nine UK Biobank disease GWAS, selecting up to 30 binary and 20 quantitative traits. REGENIE performed the association tests. | Methods / Comprehensive analysis framework using the UKBB / LTPI score construction |
| PLINK | Used for genotype quality control. | Methods / GWAS association tests |
| PRSice | Clumping and thresholding polygenic score construction. | Methods / Estimate PRSpleiotropy |
| REGENIE | Ran two-step REGENIE on a single CPU thread for LTPI, LTFH and baseline GWAS, explicitly omitting binary, Firth and SPA flags. Models included five PCs, genotyping batch, gender and age after autosomal European-sample QC and HLA-region exclusion. | Methods / GWAS association tests |
| SAIGE | Reused PheWeb SAIGE GWAS summaries for1,402PheCodes to obtain covariance estimates for chronic-kidney-disease LTPI risk analysis. | Results / CKD risk estimation |

XML SHA-256: `7047f4267081204079ed5ccd68a3ca7743fefb589b316ec4a51ed3a26622863d`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P148: Prevalence and chronology of colibactin-associated mutational processes and their microbiome spectra in Japanese colorectal cancer

Nature Genetics · 2026-08-10 · [DOI](https://doi.org/10.1038/s41588-026-02692-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553305/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Bowtie 2 | Identified sequencing-control reads with a fast-local reference alignment and removed them before downstream processing. | Methods / Metagenomic sequencing quality control and taxonomic profiling |
| BWA | BWA-MEM mapped paired-end reads to GRCh37 before somatic mutation analysis. | Methods / Mutation calling |
| CIBERSORT | The authors used CIBERSORTx with the LM22 reference to infer 22 immune-cell fractions from colorectal tumor RNA. They ran B-mode, disabled quantile normalization and retained samples with a CIBERSORTx P value below 0.05. | Methods / Decomposition of tumor immune environments |
| Cutadapt | Cutadapt 1.9.1 removed adapter and primer sequence from paired metagenomic reads and trimmed low-quality 3′ ends. The authors discarded trimmed reads shorter than 50 bases before taxonomic profiling. | Methods / Metagenomic sequencing quality control and taxonomic profiling |
| dndscv | Used dNdScv alongside activation-bias and inactivation-bias methods to find significantly mutated genes, admitting a gene if any method yielded q<0.1. | Methods / Significantly mutated gene analysis |
| HTSeq | Used HTSeq to quantify gene-level read counts against a UCSC human transcriptome reference after STAR alignment to GRCh37/hg19. Described strand-aware FPKM calculation and Wilcoxon differential testing separately. | Methods / Transcriptome sequencing (RNA-seq) |
| SAMtools | The authors generated pileups after removing coordinate-duplicate read pairs, then applied separate somatic mutation criteria. | Methods / Mutation calling |
| SHAP | Model feature attribution. | Methods / Identification of CRC subtypes based on metagenome-derived SHAP values / SHAP analysis and subtype identification |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Transcriptome sequencing (RNA-seq) |

XML SHA-256: `3e088144a4ff911be8ee86605fa795c24a7aa68fc0c04533d55ea445706bc287`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P149: Rare variants with large effects provide functional insights into the pathology of migraine subtypes, with and without aura

Nature Genetics · 2023-10-26 · [DOI](https://doi.org/10.1038/s41588-023-01538-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10632135/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ADMIXTURE | Performed supervised ADMIXTURE 1.23 ancestry inference separately for Danish, Intermountain and Norwegian datasets using five 1000 Genomes reference populations; training samples had first been checked for ancestry outliers with PCA and unsupervised ADMIXTURE. | Methods / Genetic ancestry filtering and principal components |
| Beagle | Imputed FinnGen Release 6 array genotypes with the Finnish SISu v3 whole-genome reference panel. | Methods / Genotyping and whole-genome sequencing / Finland |
| Eagle | Phased Danish array genotypes with Eagle 2.4.1 before a distinct haplotype-sharing HMM imputed high-quality variants into the larger genotyped cohort. | Methods / Genotyping and whole-genome sequencing / Denmark |
| FUMA | Used FUMA GENE2FUNC for overrepresentation of GO cellular-component gene sets from MSigDB c5 and reported-trait genes from the GWAS Catalog. | Methods / Functional data and colocalization analysis |
| GCTA | Used for conditional or joint association analysis. | Methods / Association testing and meta-analysis |
| Graphtyper | Graph-based genotyping. | Methods / Genotyping and whole-genome sequencing / Iceland |
| IMPUTE | Genotype imputation. | Methods / Genotyping and whole-genome sequencing / Denmark |
| kallisto | Computed blood/adipose gene expression from personalized transcript abundances with kallisto; the software table reports0.46. cis-eQTL regression used normal-quantile expression and chromosome-specific LOCO expression PCs. | Methods / Functional data and colocalization analysis |
| LDSC | Used for annotation-stratified genetic enrichment; association inflation assessment. | Methods / Association testing and meta-analysis |
| SHAPEIT | Phased quality-controlled US Intermountain chip genotypes using SHAPEIT4; long-range phased chip samples and in-house methods were then used to prepare the sequence-variant haplotype reference panel. | Methods / Genotyping and whole-genome sequencing / US |
| Ensembl VEP | Variant consequence annotation. | Methods / Genotyping and whole-genome sequencing / Iceland |

XML SHA-256: `1a0fc0dd6a23b6f6035edaf86021ad90a1024a40a474cf1f62c49500ff3a97b1`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P150: Multivariate genomic analysis of 5 million people elucidates the genetic architecture of shared components of the metabolic syndrome

Nature Genetics · 2024-09-30 · [DOI](https://doi.org/10.1038/s41588-024-01933-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| GCTA-COJO | LD-adjusted conditional or joint GWAS analysis. | Methods / MetS multivariate GWAS with Genomic SEM |
| EasyQC | Used EasyQC 23.8 to filter GWAS summary variants against the European 1000 Genomes Phase 3 panel. Removed incompatible, monomorphic, low-frequency, duplicate and multiallelic variants and used the INFO threshold when available. | Methods / Quality control of GWAS |
| FUMA | Used FUMA 1.4.1 for two-step clumping with the literal P < 0.05/r-squared ≥ 0.6 and lead P < 5e-8/r-squared ≥ 0.1 rules, and positional/eQTL/chromatin mapping. Its MAGMA 1.08 SNP-wise-mean analysis used European 1000 Genomes Phase 3 LD and 17674 Ensembl 85 protein-coding genes with Bonferroni threshold 2.83e-6. | Methods / MetS multivariate GWAS with Genomic SEM |
| GCTA | Used for genetic association analysis; conditional or joint association analysis. | Methods / MetS multivariate GWAS with Genomic SEM |
| Genomic SEM | Genetic covariance and structural equation modelling. | Methods / Parallel analysis |
| HEIDI | Applied HEIDI to the genes resulting from cohort-wise Bonferroni-significant SMR analyses, using UKB-derived LD and reported P>0.05 screening. | Methods / Gene prioritization |
| LDSC | Used for cross-trait genetic correlation. | Methods / Parallel analysis |
| MAGMA | Used MAGMA1.08 through FUMA for SNP-wise-mean gene aggregation with European1000Genomes Phase3 LD and17674 protein-coding genes from Ensembl85; Bonferroni gene threshold2.83e-6. | Methods / MAGMA gene-based, gene set and gene property analyses |
| METAL | GWAS meta-analysis. | Methods / Selection of GWAS on MetS components and meta-analysis |
| MR-PRESSO | MR pleiotropy/outlier sensitivity. | Methods / Two-sample Mendelian randomization |
| PLINK 2 | Used PLINK v.2.0 logistic regression with firth-fallback for the KoGES dichotomized MetS GWAS, adjusting for sex, age and ten genetic PCs. Separately computed UKB PRS by summing effect-allele genotypes weighted by posterior mean effects generated with PRS-CS. | Methods / MetS GWAS in the East Asian population |
| Popcorn | Cross-population genetic correlation. | Methods / Crosspopulation genetic correlation |
| PRS-CS | Inferred PRS weights for metabolic-syndrome components and latent factors from UKB-excluded GWAS using phi=0.01,a European 1000 Genomes phase3 LD panel and effective N for binary phenotypes; reported a=1,b=0.5,1000/500/5 sampling settings preceded PLINK2 scoring. | Methods / PRS analysis |
| PRSice | Computed an additional PRSice-2 score analysis when evaluating transferability of European MetS GWAS scores to KoGES; detailed results are referred to the supplement. | Results / MetS GWAS and PRS transferability in East Asians |
| SAIGE | Reused UKB-SAIGE,PanUKB and Neale-laboratory outcome GWAS summaries for two-sample MR of metabolic syndrome;325outcomes were available from350PRS-PheWAS associations. | Methods / Two-sample Mendelian randomization |
| SMR | Prioritized genes using SMR1.03 with brain, blood and other tissue cis-eQTL discovery datasets and separate validation datasets; corrected within each tested cohort and followed with HEIDI. | Methods / Gene prioritization |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Methods / Two-sample Mendelian randomization |
| UCSC liftOver | Converted FinnGen GWAS summary-statistic coordinates from GRCh38 to GRCh37 before harmonizing all datasets to GRCh37. | Methods / Quality control of GWAS |

XML SHA-256: `7c6932a914734569a95e3cbdc6976d0e9bdc128a6b4fdaf51de76407469c2c4f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P151: High-resolution promoter interaction analysis implicates genes involved in activation of type 3 innate lymphoid cells in immune disease risk

Nature Genetics · 2026-08-04 · [DOI](https://doi.org/10.1038/s41588-026-02681-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447110/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Bowtie 2 | Aligned three ILC3 PCHi-C replicates to hg38 before HiCUP quality control and CHiCAGO interaction analysis. | Methods / PCHi-C data preprocessing and detection of significant interactions |
| DESeq2 | Imported Salmon quantification through tximport and used DESeq2 contrasts across baseline/stimulation and targeting/scrambled conditions, separately for CRISPR activation/inhibition, after low-count filtering with alpha=0.05. Also reanalyzed TL1A gene counts. | Methods / RNA-seq data analysis |
| LDSC | Used for annotation-stratified genetic enrichment. | Methods / RELI analysis |
| Salmon | Mapped human and mouse RNA-seq reads to transcripts associated with hg38 and mm10 using Salmon. Imported transcript counts and collapsed to gene counts with tximport for separate DESeq2 differential analyses. | Methods / RNA-seq data analysis |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / Summary-level GWAS imputation and multivariate fine-mapping |
| tximport | Imported Salmon transcript counts and collapsed them to gene counts for DESeq2 analysis of human hg38 and mouse mm10 RNA-seq, with separate CRISPRi/CRISPRa condition contrasts. | Methods / RNA-seq data analysis |
| UCSC liftOver | Converted regulatory-element/PIR intersections from hg38 to hg19 with UCSC liftOverv377, then sorted and merged them for RELI trait enrichment. | Methods / RELI analysis |
| Ensembl VEP | Variant consequence annotation. | Methods / multiCOGS |

XML SHA-256: `1104a9bc5cfeac5ade7332ce7d0f1ab2680e780cdf1d736a3db6a047aa2e9a4c`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P152: Yield of genetic association signals from genomes, exomes and imputation in the UK Biobank

Nature Genetics · 2024-09-25 · [DOI](https://doi.org/10.1038/s41588-024-01930-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549045/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ACAT | Cauchy aggregation of association evidence. | Methods / Association analyses / Gene-based associations |
| GATK | The population sequencing workflow used HaplotypeCaller and Graphtyper after GRCh38 alignment. Two code-availability passages identify GATK 4.0.12 for data preparation. | Methods / UKB data preparation / Genome sequencing |
| Graphtyper | Graph-based genotyping. | Methods / UKB data preparation / Genome sequencing |
| PolyPhen-2 | Counted PolyPhen2 HDIV and HVAR separately alongside SIFT, LRT and MutationTaster in a 0–5 missense score. Five, at least one and zero deleterious calls defined the stated categories. | Methods / Gene and variant annotation |
| REGENIE | Ran REGENIE 3.1.1 for 100 traits: step 1 used QCed observed array genotypes; step 2 added age, age squared, sex, age-by-sex and ten PCs with the step-1 predictions. Analyses included autosomes and chromosome X. | Methods / Association analyses |
| SIFT | Used SIFT as one vote in a 0–5 missense deleteriousness score for canonical protein-coding transcripts. Five votes met the likely deleterious definition, at least one met the possibly deleterious definition and zero met the likely benign definition. | Methods / Gene and variant annotation |
| SKAT | Rare-variant sequence-kernel association. | Methods / Association analyses / Gene-based associations |
| Ensembl VEP | Variant consequence annotation. | Methods / Gene and variant annotation |

XML SHA-256: `9ec1cfa7238a892b8bae50169f30e8e9062215f392cb02a7914cbad6a8ea956b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P153: Mapping enhancer–gene regulatory interactions from single-cell data

Nature Genetics · 2026-08-03 · [DOI](https://doi.org/10.1038/s41588-026-02695-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447104/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ArchR | The authors ran ArchR across all cell types within each dataset and used addPeak2GeneLinks to correlate log-normalized peak accessibility and gene expression across aggregated cells. The uniform benchmark allowed up to one megabase between a peak and transcription start site. | Results / Benchmarking of scE2G models |
| Cell Ranger | Processed genomes/annotations with cellranger-arc mkref v2.0.2 and ran standard ARC pipelines to obtain multiome count matrices and fragments for public and newly generated datasets. | Methods / Collecting and preprocessing of 10x Multiome data |
| FIMO | Quantified the effect of a variant on a transcription-factor motif using JASPAR motifs and FIMO 5.5.9 match scores. The results show TP73 MA0861.1 aligned to reference and alternative rs7696969 sequences and report log-odds-based motif-match P values. | Methods / Applying scE2G to prioritize causal genes and cell types for GWAS loci |
| Harmony | The authors integrated PBMC cell-type information from the Healthy Hematopoiesis scRNA-seq reference using Harmony 1.2.0 before Seurat clustering. | Methods / Cell-type annotation |
| LDSC | Used for SNP heritability estimation; annotation-stratified genetic enrichment. | Methods / Applying scE2G to prioritize causal genes and cell types for GWAS loci |
| MACS | Selected MACS2 2.2.9 peak regions overlapping ABC candidate elements, built/binarized ATAC count matrices and related accessibility to expression; merged cell-type peak resources for comparative predictor inputs. | Methods / Kendall correlation |
| PoPS | Effector-gene prioritization using polygenic features. | Methods / GWAS benchmark |
| scE2G | Single-cell enhancer-to-gene prediction. | Methods / Training and applying scE2G |
| Seurat | Used for cell annotation. | Methods / Quality control for 10x Multiome data |
| Signac | Used Signac with Seurat for multiome QC. Used FeatureMatrix to quantify MACS2 2.2.9 peaks intersecting ABC candidate regions, then BinarizeCounts before a custom Kendall correlation analysis. | Methods / Quality control for 10x Multiome data |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / eQTL benchmark |
| Cicero | Benchmarked Cicero predictions after subsetting candidate pairs by peak accessibility for individual cell types. | Methods / Published predictors |

XML SHA-256: `58d7366dacc144c8821f5657fa302461b72ca21490d647dbd8fef420ae138aa5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P154: Integration of variant annotations using deep set networks boosts rare variant association testing

Nature Genetics · 2024-09-25 · [DOI](https://doi.org/10.1038/s41588-024-01919-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525182/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| kipoi-veff2 | Ran the DeepSEA variant-effect prediction; the Reporting Summary and Table S3 rows 4–9 name the runner. | Nature Research Reporting Summary, Data analysis (PDF page 1) |
| SAMtools | The Reporting Summary identifies SAMtools in the custom exome preprocessing pipeline. Its exact subcommand is unspecified. | Nature Research Reporting Summary, Data analysis (PDF page 1) |
| bgen (Python) | Wrote per-gene scores as BGEN pseudovariants with probabilities yielding a dosage of twice the impairment score. | Methods / DeepRVAT model / Integration into single-marker association testing frameworks |
| DeepRiPe | The authors predicted variant effects on binding of six RNA-binding proteins across three cell lines. Selected DeepRiPe scores contributed to the 34 annotations supplied to DeepRVAT. | Methods / Variant annotations / DeepRiPe |
| SEAK | The authors used SEAK 0.4.3 to test DeepRVAT gene impairment scores for association. They also used SEAK for conventional burden/SKAT and Monti tests. Their conditional analysis included independently associated variants within 500 kb of the gene boundaries as covariates. | Methods / DeepRVAT training and association testing on UKBB data / Association testing |
| AlphaMissense | Used AlphaMissense as one of 34 annotations supplied to DeepRVAT for UK Biobank exome variants. Separately compared phenotype predictions with a rare-variant model based on AlphaMissense alone. | Results / DeepRVAT improves RVAT yield and replication in UKBB |
| BCFtools | Used 1.10.2 on UK Biobank exome pVCFs, applying SNP/indel-specific depth and allelic-balance requirements, missingness and HWE filters, and a cohort-wide coverage criterion. | Methods / UKBB WES data / Variant data and quality control (QC) |
| CADD | Variant deleteriousness annotation. | Methods / Variant annotations / MAF thresholds |
| DeepRVAT | The method developers trained on annotated sets of rare exome variants per person and gene. Their cross-validation used five folds and six models per fold. The ensemble produced gene impairment scores for 307,560 additional UK Biobank participants. They tested scores with SEAK or REGENIE, and separately evaluated whether adding rare-variant scores improved common-variant phenotype predictions. | Methods / DeepRVAT model / Hyperparameters and software |
| PLINK | Used for genotype quality control; LD-based variant selection; genetic association analysis. | Methods / Conditional association tests |
| PolyPhen-2 | Used PolyPhen2 as a DeepRVAT input. For the STAAR comparator, a disruptive missense variant required a probably damaging PolyPhen2 call together with a deleterious SIFT call. | Methods / Alternative RVAT methods / STAAR |
| REGENIE | Compared REGENIE burden and SKAT tests using missense and pLoF masks. Burden used the maximum alternate-allele count across sites; approximate Firth applied below P=0.01 and SKAT used Beta(MAF;1,25) weights. | Methods / Alternative RVAT methods / REGENIE |
| SIFT | Used SIFT as a DeepRVAT input. The STAAR comparator required both a deleterious SIFT call and a probably damaging PolyPhen2 call for disruptive missense variants. The alternative gene burden took the minimum SIFT value across an individual's variants in each gene. | Methods / Phenotype prediction using DeepRVAT and alternative rare variant scores / Burden and gene impairment scores |
| SKAT | Rare-variant sequence-kernel association. | Methods / DeepRVAT model / Ensembling and CV scheme |
| SpliceAI | Variant splice-impact prediction. | Methods / Variant annotations / SpliceAI |
| STAAR | The authors used STAAR with PHRED-scaled annotations shared with DeepRVAT across five variant groups. They applied Bonferroni correction to gene-level tests and across 19,388 genes and evaluated calibration on imbalanced binary traits. | Methods / Alternative RVAT methods / STAAR |
| Ensembl VEP | Variant consequence annotation. | Methods / Alternative RVAT methods / Burden tests and SKAT |

XML SHA-256: `fc8f4f7a20372c8d7efbb1645cda3008e9a3472b0768fcae0105772b0472351d`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P155: Transcription factor switching drives subtype-specific pancreatic cancer

Nature Genetics · 2025-10-30 · [DOI](https://doi.org/10.1038/s41588-025-02389-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695649/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Bowtie 2 | Mapped 50-bp single-end reads to hg38 and excluded reads below MAPQ 5 before combining replicates for peak calling. | Methods / ChIP–seq analyses |
| Cytoscape | The authors used the STRING application within Cytoscape 3.10.3 for network analysis of predicted associations among genes in their ChIP-seq and regulated-gene analysis. They used the R package circlize for a separate circular display. | Methods / ChIP–seq enrichment near regulated genes |
| DESeq2 | Used DESeq2 for RNA-seq expression analysis; the paragraph attaches version 1.14.1 to wording that mentions both the DESeq2 package and R. | Methods / RNA-seq analyses |
| DiffBind | Differential binding or accessibility across peak-count libraries. | Methods / ChIP–seq analyses |
| HiC-Pro | Hi-C read processing. | Methods / Hi-ChIP data processing |
| MACS | Called MACS2 2.1.1.2016 peaks after combining replicate ChIP alignments into one library and using input sequences as background; selected tag-enriched peaks for motif, coverage and differential-binding analyses. | Methods / ChIP–seq analyses |
| MEME | Used MEME 4.9.1 to examine known and newly discovered binding motifs in tag-enriched ChIP-seq sequences following Bowtie2 alignment and MACS2 peak selection. | Methods / ChIP–seq analyses |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / RNA-seq analyses |

XML SHA-256: `4fa8d434acb43c12473250318a50001d3ff308f37ec3ecf8d13507b30f51d08b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P156: Cumulative transcription factor binding and p300-mediated histone acetylation drive enhancer activation frequency

Nature Genetics · 2026-07-31 · [DOI](https://doi.org/10.1038/s41588-026-02703-x) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447113/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Nextflow | Scripted single-molecule-footprinting preprocessing in Nextflow22.10.6. The source separately describes R4.2.2/RStudio analysis and high-performance computing through SLURM using direct Bash or rslurm. | Methods / Statistics, data analysis and high-performance computing |

XML SHA-256: `569106d214f7b1e81e2f535242163acf16331596e461971361d4f70525de44ac`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P157: Statistically and functionally fine-mapped blood eQTLs and pQTLs from 1,405 humans reveal distinct regulation patterns and disease relevance

Nature Genetics · 2024-09-24 · [DOI](https://doi.org/10.1038/s41588-024-01896-3) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525184/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| coloc | Shared-signal colocalization analysis. | Methods / Defining shared and specific QTLs |
| FastQTL | Permutation-based molecular QTL mapping. | Methods / eQTL and sQTL fine-mapping |
| FINEMAP | Fine-mapped human eQTLs, sQTLs and pQTLs using FINEMAP 1.3.1 defaults and in-sample covariate-adjusted LD. The companion SuSiE analysis uses five effects. The authors take the lower of the two marginal PIPs and call a putative causal variant above 0.9. | Methods / eQTL and sQTL fine-mapping |
| GATK | Used LiftoverVcf to move hg19 genotype records to hg38 before QTL analyses. Removed records without unique mapping and later applied MAC and imputation-quality filters. | Methods / Genotyping, RNA-seq and protein expression measurement |
| LeafCutter | Quantified splicing levels using LeafCutter0.2.7 for an sQTL calling/fine-mapping pipeline that included15 PEER factors. | Methods / eQTL and sQTL fine-mapping |
| PEER | Latent confounder estimation. | Methods / eQTL and sQTL fine-mapping |
| RSEM | Quantified transcripts with RSEM 1.3.0 after STAR 2.5.3a alignment to hg38 in a GTEx-based expression/eQTL workflow. | Methods / eQTL and sQTL fine-mapping |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / eQTL and sQTL fine-mapping |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / eQTL and sQTL fine-mapping |
| tensorQTL | Molecular QTL mapping. | Methods / Targeted trans-eQTL and trans-pQTL calling |
| Ensembl VEP | Variant consequence annotation. | Methods / Functional enrichment |
| WASP | Allele-swapped read remapping for allelic mapping-bias filtering. | Methods / eQTL and sQTL fine-mapping |

XML SHA-256: `98edf86475be2175e390999f6b7b6cd2ec2d2aefd39c79956a91384df78b59d1`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P158: Cell-type- and locus-specific epigenetic editing of memory expression

Nature Genetics · 2025-10-29 · [DOI](https://doi.org/10.1038/s41588-025-02368-y) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597831/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| StarDist | Used an in-house machine-learning procedure based on StarDist to classify detected nuclei in the dentate gyrus before intensity thresholding. | Methods / Confocal images acquisition and analysis |
| BCLConvert | Reported BCL Convert 3.9.3 demultiplexing for paired 75-base NextSeq 500 reads, followed by Bowtie 2 alignment to mm10. | Methods / ChIP–seq library preparation and analysis |
| Bowtie 2 | Aligned demultiplexed paired reads to mm10 with defaults before csaw peak analysis. | Methods / ChIP–seq library preparation and analysis |
| Cell Ranger | Aligned scATAC-seq reads and counted features with cellranger-atac count using reported default parameters. | Methods / scATAC-seq and scRNA-seq library preparation and analyses |
| edgeR | Count-based differential expression analysis. | Methods / ChIP–seq library preparation and analysis |
| GenomicRanges | Genomic-range containers and overlap operations in R. | Methods / ChIP–seq library preparation and analysis |
| Integrative Genomics Viewer (IGV) | Visualized ChIP-seq data with Integrative Genomics Viewer v2.16.0 after mm10 alignment and the stated peak/normalization analysis. | Methods / ChIP–seq library preparation and analysis |
| MapMyCells | Used MapMyCells for reference cell annotation in the Parse single-cell workflow. | Methods / scATAC-seq and scRNA-seq library preparation and analyses |
| sctransform | Used SCTransform independently per library with 3000 highly variable genes after Parse Trailmaker 1.4.1 processing against an augmented mm10 reference. | Methods / scATAC-seq and scRNA-seq library preparation and analyses |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / scATAC-seq and scRNA-seq library preparation and analyses |
| Signac | Used Signac with Seurat for scATAC-seq processing and QC after Cell Ranger ATAC. Derived a gene-activity matrix for downstream cell annotation with MapMyCells. | Methods / scATAC-seq and scRNA-seq library preparation and analyses |
| Trailmaker | Used Parse Trailmaker 1.4.1 with an augmented mm10 reference before per-library SCTransform. | Methods / scATAC-seq and scRNA-seq library preparation and analyses |

XML SHA-256: `43ad08ecc1cfa9a6ddc89d82679dcf2b5e69d29c23bdcea15009587bddf2b53a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P159: Federated analysis of autosomal recessive coding variants in 29,745 developmental disorder patients from diverse populations

Nature Genetics · 2024-09-23 · [DOI](https://doi.org/10.1038/s41588-024-01910-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525179/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Called ROH within cohorts and genetic ancestry groups. The supplement specifies common variants, genotype quality and depth filters, four LD-thinning settings, and retention of ROH with mean Phred quality at least 20. It also describes variant QC with 1.16 and bcftools/csq annotation on GENCODE 43 canonical transcripts. | Methods / Runs of homozygosity |
| BWA | DDD used bwa aln and bwa mem with different editions against hs37d5. GeneDx used historical BWA releases selected by sequencing date against hg19/GRCh37. | Methods / Cohorts, sequencing, alignment and variant calling / DDD |
| GATK | One cohort used IndelRealigner, HaplotypeCaller, CombineGVCFs and GenotypeGVCFs with bait padding of 100 bp. Another used 3.7-0 coding regions padded by 50 bp, combined batches of 200 gVCFs, jointly genotyped them and recalibrated SNPs and indels. | Methods / Cohorts, sequencing, alignment and variant calling / DDD |
| GCTA | Used for genetic principal components. | Methods / Ancestry assignment / Assigning broad-scale GIA groups |
| LOFTEE | Included LOFTEE with VEP94.5 and classified canonical-transcript variants using high-confidence LoF calls; placed low-confidence LoF calls in the separate functional-variant category. | Methods / Variant filtering and annotation / Variant annotation |
| Picard | Used MarkDuplicates 1.98 and 1.114 alongside GATK IndelRealigner during sample-level alignment processing against hs37d5. | Methods / Cohorts, sequencing, alignment and variant calling / DDD |
| PLINK | Used for LD-based variant selection. | Methods / Ancestry assignment / Assigning broad-scale GIA groups |
| SAMtools | The authors converted BAM to CRAM and indexed the result before calling individual gVCFs with GATK. | Methods / Cohorts, sequencing, alignment and variant calling / GeneDx |
| SpliceAI | Variant splice-impact prediction. | Methods / Variant filtering and annotation / Variant annotation |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Ancestry assignment / Assigning broad-scale GIA groups |
| Ensembl VEP | Variant consequence annotation. | Methods / Variant filtering and annotation / Variant annotation |

XML SHA-256: `008c4b0ea8d309b4ba19c19cdd9e58124b44510ab62af2216e95ea2633ec7940`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P160: Spatiotemporal gene expression and cellular dynamics of the developing human heart

Nature Genetics · 2025-10-29 · [DOI](https://doi.org/10.1038/s41588-025-02352-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597827/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| CellPhoneDB | Figure7c identifies use of a published CellPhoneDB neural–GPCR interaction module in spatially informed analysis of SAN cardiomyocytes, neighboring cell states and chromaffin cells, highlighting differentially expressed ligand–receptor components within their respective subsets. | Results / Spatially informed analysis of developmental cardiac niches |
| Cell Ranger | Demultiplexed scRNA-seq libraries with cellranger mkfastq v4.0.0 before a separate index-hopping filter. | Methods / ScRNA-seq |

XML SHA-256: `b373f46e2eb1785dfbd4b67a21d9c35eb483dee2cfae618e8ad90d0aa8affe3a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P161: Single-cell spatial mapping of human kidney development implicates the microenvironment in guiding cell fate decisions

Nature Genetics · 2026-07-30 · [DOI](https://doi.org/10.1038/s41588-026-02665-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447095/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Harmony | The paper reports HarmonyPy with default parameters in the Scanpy processing of developmental kidney scRNA-seq data. | Methods / Bioinformatic analysis: scRNA-seq |
| CellBender | Removed ambient RNA using CellBender 0.2.0 with expected cells 10,000, 50,000 included droplets, false-positive rate 0.01, 150 epochs and default learning rate; manually inspected per-sample learning curves. | Methods / Bioinformatic analysis: scRNA-seq |
| CellPhoneDB | Used CellPhoneDB to identify spatially plausible interactions with each pathologist-annotated histologic neighborhood as a distinct microenvironment; Results report569such interactions. Used CytoSignal separately for a spatially resolved signaling analysis. | Methods / Histologic neighborhood annotation |
| Cell Ranger | Aligned scRNA-seq samples with CellRanger v7.2.0 to generate the expression matrix used for annotation and connectivity. | Methods / Bioinformatic analysis: scRNA-seq |
| Enrichr | Gene-set enrichment. | Methods / Pathway analysis |
| gseapy | Used GSEApy1.1.2 through EnrichR for WikiPathway_2023_Human enrichment, with all measured expressed genes as background and input genes selected by adjusted P<0.05. | Methods / Pathway analysis |
| Leiden | Used leidenalg 0.8.10 with 15 neighbors at resolution 1 for RNA annotation. Repeated clustering across spatial, corrected latent and histologic neighborhood representations, including neighborhood resolution 0.3. | Methods / Bioinformatic analysis: scRNA-seq |
| Scanpy | Single-cell expression processing and analysis. | Methods / Bioinformatic analysis: scRNA-seq |
| Scrublet | Used Scrublet 0.2.3 to remove predicted doublets in the single-cell preprocessing workflow. | Methods / Bioinformatic analysis: scRNA-seq |
| scVelo | RNA velocity analysis. | Methods / Bioinformatic analysis: scRNA-seq |
| scVI | Used raw CosMx counts for scVI batch correction with five layers,30 latent variables,max 1000 epochs and learning rate 0.001, then used scANVI with reference/CosMx annotations to recalculate the latent representation for further neighbor calling and annotation. | Methods / Bioinformatic analysis: spatial single-cell transcriptomics |
| Squidpy | Spatial neighborhood and expression analysis. | Methods / Bioinformatic analysis: spatial single-cell transcriptomics |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Bioinformatic analysis: scRNA-seq |

XML SHA-256: `c7641339cc2001905b83a8902fe7fbe7ec934ac6a288b435c2c829ccbb09772f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P162: Multi-ancestry genome-wide association analyses provide insights into the genetic basis of Hashimoto’s thyroiditis

Nature Genetics · 2026-07-29 · [DOI](https://doi.org/10.1038/s41588-026-02704-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447099/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| biomaRt | Filtered hypothyroid/cis-eQTL colocalization results to protein-coding genes according to gene IDs using the biomaRt R package. | Methods / Colocalization of hypothyroid and cis-eQTL associations |
| DEPICT | Gene-set and tissue enrichment of GWAS loci. | Methods / Functional enrichment and tissue expression analysis |
| EasyQC | Checked individual cohort summary statistics before meta-analysis, including duplicates, missing values, SNP and indel harmonization, P-Z plots, allele frequencies, SE-N plots and known hypothyroidism associations. | Methods / Meta-analyses of individual cohort results |
| FUMA | Used MAGMA within FUMA 1.3.7 for gene-set and tissue-expression enrichment across 54 GTEx 8 tissues; independent-variant selection used r-squared 0.05. | Methods / Functional enrichment and tissue expression analysis |
| LDSC | Used for association inflation assessment. | Methods / Meta-analyses of individual cohort results |
| MAGMA | Used MAGMA within FUMA1.3.7 for gene-set and tissue-expression enrichment across54GTEx8 tissues; independent-variant selection used FUMA r-squared0.05. | Methods / Functional enrichment and tissue expression analysis |
| METAL | GWAS meta-analysis. | Methods / Meta-analyses of individual cohort results |
| MR-MEGA | Used MR-MEGA to examine index-variant effect heterogeneity attributable to ancestry rather than residual effects; six index variants showed significant ancestry-related heterogeneity. | Results / Fine-mapping results and ancestry-related heterogeneity |
| PLINK | Used for LD-based variant selection; genetic association analysis. | Methods / Meta-analyses of individual cohort results |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Functional enrichment and tissue expression analysis |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Methods / Mendelian randomization |

XML SHA-256: `2bafca9ee99bacd727b0e5e5e0dad28ab4681e32ffb8073a95172638c310be0f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P163: Pharmacological restriction of genomic binding sites redirects PU.1 pioneer transcription factor activity

Nature Genetics · 2024-09-18 · [DOI](https://doi.org/10.1038/s41588-024-01911-7) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525197/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BD FACSDiva | BD LSRII cytometry acquisition before FlowJo marker analysis. | Methods / Flow cytometry |
| BEDTools | The authors used genomecov to create normalized CUT&Tag bedGraphs from human alignments before peak calling and visualization. | Methods / Data processing |
| Bowtie 2 | Mapped trimmed nascent RNA reads with 2.5.1. CUT&Tag used 2.2.3 on hg38 with very-sensitive end-to-end concordant alignment and 10–700 bp fragments. Classical ChIP used 2.2.3 on hg38 or dm3. | Methods / Data processing |
| Cutadapt | Trimmed PRO-seq adapters with Cutadapt 1.18 before Bowtie2 2.5.1 alignment and NRSA gene-body analysis. | Methods / PRO–seq |
| DESeq2 | Used DESeq2 for RNA-seq normalization/differential expression and Wald-based gene ranking, and VST for ATAC-seq clustering. For chromatin comparisons with n>2, DiffBind 3.12 used DESEQ2 at FDR<0.1; n=1 comparisons used a different Goodpeaks script. | Methods / Data processing |
| DiffBind | Used DiffBind 3.12.0 with DESeq2 when n > 2 and FDR cutoff 0.1; displayed technical variability in PCA/heatmaps and randomized vehicle/DB2115 pairs as a null comparison. Used a custom script when n = 1. | Methods / Data processing |
| Enrichr | Performed additional gene-list enrichment using Enrichr after separate ranked FGSEA analyses. | Methods / Data processing |
| FastQC | Assessed sequence quality in the CUT&Tag, PU.1 ChIP and Omni-ATAC libraries processed with Trim Galore. | Methods / CUT&Tag |
| fgsea | Ranked genes by negative logarithm of adjusted P-value times the sign of fold change, then ran FGSEA against MSigDB 7.4 c1–8 and hallmark gene lists. | Methods / Data processing |
| GoodpeakAnalysis | Used the custom GoodpeaksScript/GoodpeakAnalysis route when n = 1, with average peak intensity >7.5, fold change >4 and summit >3. Classical ChIP differential analysis separately used GoodpeakAnalysis after spike-in normalization. | Methods / Data processing |
| HOMER | Used HOMER 4.11.1 for motif analysis and peak annotation of PU.1 CUT&Tag data; the results also describe motif enrichment in changing ATAC regions during the DB2115 time course. | Methods / Data processing |
| Integrative Genomics Viewer (IGV) | Visualized CUT&Tag bigWig tracks in IGV 2.4.15 and separately used IGV for classical ChIP bigWig visualization. | Methods / Data processing |
| MACS | Called peaks from already normalized CUT&Tag bedGraph with MACS2 2.1.0 bdgpeakcall using minimum length 100 and raw signal cutoff 2. Separately compared replicate MACS2 peak scores to input for CLICK scores and used normalized ChIP alignments for another peak-calling workflow. | Methods / Data processing |
| Nascent RNA Sequencing Analysis (NRSA) | Determined PRO-seq gene-body changes with the Nascent RNA Sequencing Analysis pipeline after Cutadapt, Bowtie2 and SAMtools format conversion. | Methods / PRO–seq |
| Picard | Used Picard tools 2.17.1 to generate FASTQs. A separate classical ChIP workflow used Picard to remove duplicates before spike-in normalization. | Methods / CUT&Tag |
| SAMtools | SAMtools converted the alignment file format before NRSA quantified gene-body changes in nascent RNA sequencing. | Methods / PRO–seq |
| STAR | Mapped RNA-seq reads to the hg38 transcriptome using STAR before raw-count normalization and differential expression with DESeq2. | Methods / Data processing |
| Trim Galore | Used TrimGalore 0.3.7 for adapter removal in CUT&Tag, ChIP-seq and Omni-ATAC-seq workflows after FASTQ generation, with separate FastQC assessment before downstream mapping and peak analysis. | Methods / CUT&Tag |
| UCSC bedGraphToBigWig | Converted normalized CUT&Tag bedGraph to bigWig with bedGraphToBigWig for IGV visualization. | Methods / Data processing |

XML SHA-256: `952a7f7cfb1744af6e4fc1a89ae6f063d4a0bab8d0ecb358d199f722e37b9ee6`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P164: Complete genome assemblies of two mouse subspecies reveal structural diversity of telomeres and centromeres

Nature Genetics · 2025-10-21 · [DOI](https://doi.org/10.1038/s41588-025-02367-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597820/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Used BCFtools to incorporate filtered structural-variant corrections into two mouse assemblies. A separate paragraph reports GFF3 non-overlap with 'bcftools' version 2.31.0 and intersect -v. | Methods / Assembly polishing |
| BEDTools | The authors converted PAF alignments to BED and ran genomecov for per-base depth in centromere analyses. A separate flank command obtained 1-kb regions next to inversion breakpoints. | Methods / Repetitive sequence annotation / Centromere accuracy |
| hifiasm | Generated mouse haplotype assemblies using hifiasm 0.19.5 in trio-binning mode with HiFi and ONT reads and strain-specific parental k-mer databases made with Yak 0.1-r66-dirty; RagTag subsequently anchored the contigs. | Methods / Genome assembly |
| Integrative Genomics Viewer (IGV) | Visualized Minimap2/SAMtools-processed PacBio HiFi seed alignments in IGV v2.8.13 during iterative pseudoautosomal-region assembly walking and manually selected reads matching the seed over4kb. | Methods / PAR assembly using PacBio walking method |
| MashMap | Mapped unplaced telomere/centromere-bearing contigs to chromosome scaffolds with --pi 95 -f one-to-one and compared cumulative alignment lengths for assignment. | Methods / Assembly curation |
| Merqury | Assessed k-mer completeness of candidate mouse genome assemblies. | Methods / Assembly evaluation |
| minimap2 | Mapped F1 ONT reads to a combined two-T2T reference using minimap2 2.17-r941, converting PAF to BED and bedtools genomecov for centromeric coverage assessment. | Methods / Repetitive sequence annotation / Centromere accuracy |
| PretextMap | Generated Hi-C contact maps for manual chromosome assembly curation. | Methods / Assembly curation |
| PretextView | Visualized the Hi-C contact maps used for manual chromosome assembly curation. | Methods / Assembly curation |
| RepeatMasker | Used RepeatMasker4.1.5 with the default Dfam library in Mus musculus mode to annotate repeats in T2T mouse assemblies, including centromeric repeats supporting placement of unplaced telomeric contigs. | Methods / Assembly curation |
| SAMtools | One procedure used 1.1 to process alignments for IGV inspection. A separate procedure used 1.10 to sort and index BAM files for SyRI inversion detection. | Methods / PAR assembly using PacBio walking method |
| seqtk | Detected canonical terminal telomeric repeats with telo to assess assembly ends and locate candidate unplaced telomere-bearing contigs. Also used seqtk in manually supported assembly curation to incorporate missing terminal sequence and introduce 100-bp model gaps. | Methods / Assembly evaluation |
| Sniffles | Used default Sniffles 2.0.7 SV calls from HiFi and ONT alignments for assembly evaluation and a hybrid assembly-correction workflow, with the technologies called independently. | Methods / Assembly evaluation |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Gene prediction and annotation |
| SyRI | The authors aligned C57BL/6J and CAST/EiJ assemblies with minimap2 2.21, sorted and indexed BAMs using samtools 1.10 and called inversions with SyRI 1.6.3. They screened repetitive calls, reviewed dotplots and excluded inversions covered at least 95% by L1 models. | Methods / Inversions methods |
| Verkko | The authors assembled HiFi and nanopore reads in Verkko 1.3.1 with parental haplotype-specific k-mers prepared using Merqury in homopolymer-compressed space. They compared read subsets and assembly quality before selecting base assemblies for subsequent curation. | Methods / Assembly evaluation |
| Winnowmap | Compared chromosome assemblies and required HiFi/ONT reads spanning manual sequence integration boundaries to support assembly curation. | Methods / Assembly evaluation |
| Yak | Ran trioeval against parental Illumina k-mer spectra to estimate haplotype switch and Hamming errors. | Methods / Assembly evaluation |

XML SHA-256: `0a78a7fb735b5d918f9351cd3f354dacb9cdc0e3a00dde991721c385fe79fb97`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P165: Paired mutation calling and spatial transcriptomics identify cellular neighborhoods associated with the neoplastic outcome of mouse colitis

Nature Genetics · 2026-07-28 · [DOI](https://doi.org/10.1038/s41588-026-02673-0) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447109/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Loupe Browser | Extracted spot barcodes assigned to each 2-mm biopsy for pseudo-bulk comparison with the DNA samples. | Methods / Spatial transcriptomics |
| DESeq2 | Used DESeq2 for bulk RNA-seq differential expression and ranked genes by descending log fold change for GSEA. | Methods / Bulk RNA sequencing |
| dndscv | Applied dNdScv to independent-clone mutation counts using a custom GRCm39 reference whose trinucleotide substitution-consequence opportunities were restricted to the targeted genomic regions. | Methods / Quantifying selection using dN/dS |
| GSVA | Applied GSVA to SCT-normalized spot expression using mouse Hallmark gene sets with at least five members. The authors scaled pathway scores before comparing each neighborhood with the others. | Methods / GSVA |
| Harmony | Harmony integrated individual slide objects into a merged Seurat representation before spatial clustering in the mouse colitis analysis. | Methods / Spatial transcriptomics |
| sctransform | Applied SCTransform per Visium FFPE slide after SpaceRanger 3 processing, before Harmony and downstream clustering/markers. | Methods / Spatial transcriptomics |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Spatial transcriptomics |
| Space Ranger | Reported mapping mouse Visium reads against mm10 using 3.0.1. Kept spots with at least 500 counts and 200 detected features before Seurat analysis. Loupe supplied biopsy spot assignments. | Methods / Spatial transcriptomics |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Spatial transcriptomics |

XML SHA-256: `386edeb2a738e47e95aac498040d22bc7ce1b5ae2c0b6e3f151d81aede695a1b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P166: Antagonism between H3K27me3 and genome–lamina association drives atypical spatial genome organization in the totipotent embryo

Nature Genetics · 2024-09-16 · [DOI](https://doi.org/10.1038/s41588-024-01902-8) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525175/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Seurat | Used for exploratory representation. | Methods / Single-cell transcription analyses / Single-cell CEL-seq2 UMAP |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Single-cell DamID analyses / Single-cell DamID UMAP |

XML SHA-256: `f36540742dc0ead9e214c87de531fcece84ff1542e3bf6797b8c72146e6bd393`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P167: Multi-modal spatial characterization of tumor immune microenvironments identifies targetable inflammatory niches in diffuse large B cell lymphoma

Nature Genetics · 2025-10-21 · [DOI](https://doi.org/10.1038/s41588-025-02353-5) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597830/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| CellChat | Combined CellChat human database entries with CellPhoneDB2.0 and iTALK into4028 ligand-receptor pairs for CosMx neighborhood analysis; Spyrrow0.1 commu.cn.call computed adjacent-region activity as the square root of sender-ligand times receiver-receptor expression. | Methods / CosMx data analysis / Neighborhood-based cell–cell communication analysis |
| CellPhoneDB | Reused a reported CellPhoneDB2.0 human ligand–receptor database alongside CellChat and iTALK resources to form a combined4028-pair set for spatial-neighborhood analysis performed by Spyrrow0.1 commu.cn.call. | Methods / CosMx data analysis / Neighborhood-based cell–cell communication analysis |
| Harmony | R Harmony integrated samples in PCA space. A related analysis combined CosMx and single-nucleus data in a joint embedding and displayed both modalities together. | Methods / CosMx data analysis / Data quality control and processing |
| Leiden | Clustered a batch-balanced graph of CODEX protein measurements to assign cell types, followed by marker testing and gating checks. | Methods / CODEX data analysis / Cell typing |
| Louvain | Used Seurat FindClusters at 0.1, producing 19 cell clusters on the expression neighbor graph. | Methods / CosMx data analysis / Data quality control and processing |
| sctransform | Used Seurat 5.0.1 SCTransform and PCA on CosMx data before Harmony and Louvain; the dataset reports very sparse profiles. | Methods / CosMx data analysis / Data quality control and processing |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / CosMx data analysis / Data quality control and processing |
| iTALK | Reused the iTALK human ligand–receptor resource alongside CellChat and CellPhoneDB2.0 for a combined4028-pair set analyzed using Spyrrow0.1. | Methods / CosMx data analysis / Neighborhood-based cell–cell communication analysis |
| Spyrrow | Executed Spyrrow0.1 commu.cn.call under Python3.10.5 to quantify cell-to-neighbor communication from the combined CellChat, CellPhoneDB and iTALK resources, using the reported sqrt(sender-ligand expression×receiver-receptor expression) activity; plotted results with ggplot2. | Methods / CosMx data analysis / Neighborhood-based cell–cell communication analysis |

XML SHA-256: `a82e0b2515908450887efb66565192b57b0c193f2ccde7217ade8d11e6f8e904`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P168: Nanoparticle-enriched mass spectrometry proteomics in British South Asians identifies links between genetic variants, plasma protein levels and disease risk

Nature Genetics · 2026-07-24 · [DOI](https://doi.org/10.1038/s41588-026-02697-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447103/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BWA | The Broad germline exome workflow used BWA-MEM to map paired-end reads to hg38 with ALT contigs. Subsequent processing produced individual CRAM and gVCF files. | Methods / Whole-exome sequencing (WES) |
| DIA-NN | Data-independent acquisition proteomic quantification. | Methods / Proteomic profiling / Seer Proteograph |
| Exome Germline Single Sample | Used the Exome Germline Single Sample 3.0.0 pipeline to preprocess reads and produce per-individual exome gVCFs/CRAMs with Picard, GATK HaplotypeCaller and SAMtools. | Methods / Whole-exome sequencing (WES) |
| GATK | The Broad exome pipeline used HaplotypeCaller to generate single-individual gVCFs. It excluded chrY and MT and used diploid chrX in both sexes. Separate joint genotyping used Hail and GenotypeGVCFs. | Methods / Whole-exome sequencing (WES) |
| Hail | Used HAIL alongside GATK GenotypeGVCFs in the Broad Joint Genotyping pipeline for the WES callset before downstream ancestry and sample/genotype/variant quality control. | Methods / Whole-exome sequencing (WES) |
| KING | Genetic kinship and relatedness estimation. | Methods / Genotyping and imputation |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / Proteomic profiling / Seer Proteograph |
| Picard | Listed Picard 2.23.8 in the Broad Exome Germline Single Sample 3.0.0 workflow alongside GATK and SAMtools. | Methods / Whole-exome sequencing (WES) |
| REGENIE | Ran REGENIE 4.0 pQTL GWAS for 5768 protein groups using separate imputed/WES step-2 sets. Step 1 used common high-coverage genotyped or sequenced markers with stated LD pruning, and sex/age/ancestry/20-PC covariates. | Methods / Genome-wide association analysis |
| SAMtools | The exome workflow listed SAMtools, Picard and GATK HaplotypeCaller for preprocessing and calling. | Methods / Whole-exome sequencing (WES) |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / Integrated statistical fine-mapping and novelty assignment |
| Ensembl VEP | Variant consequence annotation. | Methods / Statistical analysis |

XML SHA-256: `e68251d7b700b83479ee28f992b07c396ca42e800acfa35436035248b1ffc149`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P169: Systematic prioritization of functional variants and effector genes underlying colorectal cancer risk

Nature Genetics · 2024-09-16 · [DOI](https://doi.org/10.1038/s41588-024-01900-w) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525171/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| HaploReg | Obtained gene distances from HaploReg 4.1 for the colorectal cancer effector-gene prioritization. | Methods / Gene evidence |
| bcl2fastq | Converted raw MPRA sequencing data to FASTQ using bcl2fastq before MPRAflow barcode association and counting. | Methods / MPRAs / Data analyses |
| cooltools | Chromosome conformation analysis. | Methods / Micro-C |
| Enrichr | Gene-set enrichment. | Methods / Gene evidence |
| MAGMA | Used MAGMA1.10 to define the top1000 CRC disease-associated genes from GWAS summary statistics for scDRS1.0.1 analyses of Tabula Sapiens and Gut Cell Atlas profiles. | Methods / Cell-type specificity of risk variants |
| Matrix eQTL | Matrix-based QTL association. | Methods / eQTLs and SMR |
| Nextflow | Processed ChIPmentation with nf-core/chipseq1.2.1 and Omni-ATAC with nf-core/atacseq1.2.1, both as Nextflow pipelines with reported default parameters. | Methods / ChIPmentation |
| nf-core | Reusable sequencing analysis pipelines. | Methods / ChIPmentation |
| PolyFun | Baseline-LF v2.2 and CRC-specific chromatin annotations informed nonparametric per-SNP heritability estimates. The authors used LD from 45,498 Genomics England controls and susieR 0.11.92 in 1-Mb regions, with two effects for single signals and the independent-signal count otherwise. | Methods / Fine-mapping of risk loci |
| Presto | Fast single-cell marker testing. | Methods / Gene evidence |
| SMR | Ran SMR1.3.1 on meta-analyzed SOCCS/GTEx colon eQTL and colorectal-cancer GWAS summaries, corrected SMR P within each risk locus and retained corrected P<0.05 with HEIDI P>0.05; repeated the workflow for meta-analyzed tumor eQTL summaries. | Methods / eQTLs and SMR |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / Fine-mapping of risk loci |
| OmniPath | Obtained regulatory interaction evidence from OmniPath and DoRothEA for transcription-factor–target links, combining curated knowledge, ChIP-seq, motif and expression evidence in the effector-gene investigation. Expression-informed interactions use TCGA tumors or GTEx normal tissues. | Methods / Gene evidence |
| DoRothEA | Obtained transcription-factor–target regulatory interactions from the DoRothEA and OmniPath resources, using evidence from curated literature, ChIP-seq peaks, binding-site motifs and expression-inferred interactions. The expression evidence derives from TCGA tumors or GTEx normal tissues. | Methods / Gene evidence |
| scDRS | Used scDRS1.0.1, written as scDRSs in the article, to link CRC GWAS risk with Tabula Sapiens v4 and Gut Cell Atlas expression. MAGMA1.10 defined the top1000 putative disease genes; normalized cell scores were tested against pooled control scores across gene sets and cells. | Methods / Cell-type specificity of risk variants |

XML SHA-256: `35e6eef968caa63cd301d6867f6353d88441df9bd960be9d32288a4e86561782`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P170: Modeling heterogeneity in single-cell perturbation states enhances detection of response eQTLs

Nature Genetics · 2025-10-20 · [DOI](https://doi.org/10.1038/s41588-025-02344-6) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597823/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| coloc | Shared-signal colocalization analysis. | Methods / Colocalization analysis |
| FastQTL | Permutation-based molecular QTL mapping. | Methods / Prioritizing eQTLs in PBMCs bulk expression profiles |
| fgsea | Computed gene–perturbation-score Pearson correlations among 3,000 variable genes, retained genes with correlation Q below 0.05, and ran fgsea on their correlation ranks with set sizes 15–500 and 100,000 permutations using Hallmark and C7 resources. | Methods / Gene pathway enrichment analysis |
| Harmony | Harmony controlled donor and batch effects with a theta of one for each variable. The authors used the first 20 corrected PCs to derive continuous and cell-type-specific perturbation scores. | Methods / Single-cell mRNA quality control |
| PEER | Latent confounder estimation. | Methods / Prioritizing eQTLs in PBMCs bulk expression profiles |
| Picard | Used Picard tools to lift QC-passing variants to hg38 for eQTL mapping. | Methods / Genotype quality control |
| PLINK | Used for genetic principal components. | Methods / Genotype quality control |
| SNPRelate | Genotype principal component analysis on508883 variants previously selected with PLINK indep-pairwise in the IAV perturbation cohort. Genotype principal component analysis on292681 variants previously selected with PLINK indep-pairwise in the CA/PA/MTB perturbation cohort. | Methods / Genotype quality control |

XML SHA-256: `ea3565b3d487b40dbbd57675e2825b39fda6b485cba722cd505701adc18d3739`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P171: A pangenome of tetraploid wheat reveals the genetic architecture underlying domestication and genomic diversity for breeding

Nature Genetics · 2026-07-22 · [DOI](https://doi.org/10.1038/s41588-026-02678-9) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447107/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ADMIXTURE | Estimated ancestry coefficients with ADMIXTURE 1.3.0 in the wheat pangenome study, initially testing K=2..20 and subsequently choosing K=10. | Methods / Phylogenetic tree and population structure analysis |
| BCFtools | Merged VCFs after alignment conversion and again after Paragraph SV genotyping using 1.20. The study retained biallelic SVs; separate tools handled left alignment, graph construction, annotation and imputation. | Methods / Graph-based pangenome construction |
| Beagle | Imputed the filtered wheat VCFs using the reported Beagle 5.4 defaults after retaining biallelic SVs and excluding variants with more than 20 percent missing calls. | Methods / Variant calling and filtering |
| BEDTools | BEDTools extracted candidate genes after the study identified selection regions in wheat. | Methods / Genomic selective-sweeping analysis |
| Bowtie 2 | Aligned ChIP reads to each wheat genome with very-sensitive mode, up to ten placements and a 1,000-bp maximum fragment. Mixed and discordant alignments were disabled. | Methods / Centromeric region identification |
| BWA-MEM2 | Mapped cleaned whole-genome reads from new and published accessions to the Kronos genome using BWA-MEM2 2.3 defaults before LUSH-DNASeq SNP/short-indel genotyping and biallelic quality filtering. | Methods / Variant calling and filtering |
| deepTools | Converted filtered CENH3 ChIP-seq BAMs to normalized bigWig with deepTools3.5.5 defaults for visualization. | Methods / Centromeric region identification |
| DIAMOND | Compared predicted proteins with UniMag, UniPoa and PTREP using DIAMOND2.1.8 as evidence for high-confidence, low-confidence and transposon-related gene-model classifications. | Methods / Genome annotation |
| GCTA | Used for genetic principal components. | Methods / Phylogenetic tree and population structure analysis |
| GEMMA | Mixed-model association or variance components. | Methods / Genome-wide association studies |
| hifiasm | Used hifiasm 0.22.0-r689 for hybrid HiFi plus ONT ultra-long contig construction and a separate ONT-only assembly in wheat; the hybrid-derived assembly later served as the reference framework for independent scaffolding and iterative gap filling. | Methods / Genome assembly / Step 1. Contig construction |
| InterProScan | The authors used InterProScan 5.73 to annotate high-confidence proteins with GO, InterPro and pathway options, disabling precomputed matches. They also used domain predictions in classifying NLR genes. The public workflow includes an example match table and a score-string rule for selecting GO terms. | Methods / Genome annotation |
| IQ-TREE | Used IQ-TREE as an OrthoFinder tree-inference backend with no executable edition specified. A separate direct 2.3.5 analysis inferred single-copy protein trees with the literal -AUTO option before downstream ASTRAL inference. | Methods / Pangenome analysis |
| LDAK | SNP heritability and polygenic modelling. | Methods / Heritability estimation |
| LUSH-DNASeq-pipeline | Genotyped SNPs and indels shorter than 50 bp with LUSH-DNASeq-pipeline 2.2.0 after BWA-MEM2 mapping, then kept biallelic variants and applied separate SNP/indel annotation thresholds. | Methods / Variant calling and filtering |
| MACS | Called CENH3 ChIP peaks with MACS3 3.0.1 using input controls and BAMPE after accession-specific alignment/filters; merged adjacent enriched regions within the reported 1000-kb distance to identify potential centromeres. | Methods / Centromeric region identification |
| MAFFT | Aligned longest-transcript protein sequences from single-copy gene families across 13 wheat subspecies and barley Morex v.3 with 7.526 before IQ-TREE2 gene-tree construction and ASTRAL analysis. | Methods / Phylogenetic tree construction and divergence time estimation |
| Merqury | Assembly k-mer completeness assessment. | Methods / Assembled genome evaluation |
| minimap2 | Mapped ONT reads to 14 wheat chromosomes using minimap2 2.24 for chromosome-wise NextDenovo assembly, and aligned contigs to organelle references with -cx asm20. | Methods / Genome assembly / Step 1. Contig construction |
| pbmm2 | PacBio read alignment. | Methods / Genome annotation |
| PLINK | Genotype QC, association, relatedness, LD or score calculations. | Methods / Graph-based pangenome construction |
| RepeatMasker | Masked plant genomes with RepeatMasker4.1.1 using an EDTA-fragment library whose unknown TE sequences were classified with TERL, then merged and deduplicated annotations to obtain TE annotations and softmasked assemblies. | Methods / Repeat annotation |
| SAMtools | The authors filtered alignments with exclusion mask 1804, required flag 2 and minimum MAPQ 30 before the MACS3 analysis. | Methods / Centromeric region identification |
| SnpEff | Variant consequence annotation. | Methods / Variant calling and filtering |
| StainedGlass | Confirmed tandem-repeat structure in candidate centromere regions using StainedGlass 0.6 with window size 10000. | Methods / Centromeric region identification |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Genome annotation |
| StringTie | Assembled STAR RNA-seq alignments with StringTie3.0.0 using reported -m150 -t -f0.3 -rf; also merged RNA-seq/Iso-seq transcript assemblies and later combined transcriptome-derived/homology annotation evidence. | Methods / Genome annotation |
| Trimmomatic | Used Trimmomatic0.39 on CENH3 ChIP-seq in the literal reported order ILLUMINACLIP:adapter.fa:2:30:10, MINLEN36, SLIDINGWINDOW4:20, before Bowtie2 and MACS3 BAMPE peaks. | Methods / Centromeric region identification |
| Verkko | The authors used Verkko 2.0 and hifiasm for hybrid assembly with HiFi and ultra-long nanopore reads longer than 100 kb and above QV 10. Their chromosome-by-chromosome strategy applied to NextDenovo. | Methods / Genome assembly / Step 1. Contig construction |

XML SHA-256: `ff3ca782d6de1cb39d389e91226f83dec87f7b14265fc75e264318f3724193fa`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P172: A recurrent de novo MAX p.Arg60Gln variant causes a syndromic overgrowth disorder through differential expression of c-Myc target genes

American Journal of Human Genetics · 2023-12-22 · [DOI](https://doi.org/10.1016/j.ajhg.2023.11.010) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10806738/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| REVEL | Reported REVEL among five in silico approaches that predicted pathogenicity for the recurrent MAX p.Arg60Gln variant. | Results / Identification of the recurrent MAX p.Arg60Gln de novo variant in two independent datasets |
| PolyPhen-2 | Reported a pathogenicity prediction for the recurrent de novo MAX p.Arg60Gln variant from PolyPhen2. All five assessments in Figure 1C were concordant. | Results / Identification of the recurrent MAX p.Arg60Gln de novo variant in two independent datasets |
| SIFT | Reported a pathogenicity prediction for the recurrent de novo MAX p.Arg60Gln variant from SIFT. All five assessments in Figure 1C were concordant. | Results / Identification of the recurrent MAX p.Arg60Gln de novo variant in two independent datasets |
| Cutadapt | Trimmed paired-end mRNA-seq FASTQs with Cutadapt 1.16. FastQC evaluated the reads, and reads passing QC were aligned to GRCh38 with STAR before exon counting. | Subjects and methods / mRNA sequencing |
| DESeq2 | Used DESeq2 on Rsubread gene/exon read counts for wild-type versus MAX Arg60Gln transcriptome comparisons. The results describe filtering genes with fewer than five reads in all samples, retaining 20,868 genes and selecting adjusted P<0.05. | Subjects and methods / mRNA sequencing |
| FastQC | Checked cutadapt-trimmed mRNA-seq FASTQ files before aligning reads passing quality control. | Subjects and methods / mRNA sequencing |
| PyMOL | Used explicitly open-source PyMOL v1.7.6.0 for molecular modelling/rendering of a c-Myc/Max heterodimer,choosing a Gln60 rotamer and manually setting K392 chi1-chi4 to gauche+,trans,gauche-,trans. | Subjects and methods / Molecular modeling |
| Rsubread | Obtained exon read counts with Rsubread after separate STAR alignment to GRCh38; a results paragraph describes count filtering before DESeq2 analysis. | Subjects and methods / mRNA sequencing |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Subjects and methods / mRNA sequencing |

XML SHA-256: `7b28cbb7dd78fa4950da9634c7c42ba8548c7580c229037c06f752c9b0b1431c`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P173: DNA methylation-based predictors of metabolic traits in Scottish and Singaporean cohorts

American Journal of Human Genetics · 2024-12-19 · [DOI](https://doi.org/10.1016/j.ajhg.2024.11.012) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739919/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| minfi | Methylation-array preprocessing. | Methods / DNAm in the LBC1936 |

XML SHA-256: `d3ad7541e92e9533104ca41da682f538b83ed875da92748104b80845c6dd6650`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P174: De novo variants in KDM2A cause a syndromic neurodevelopmental disorder

American Journal of Human Genetics · 2025-12-29 · [DOI](https://doi.org/10.1016/j.ajhg.2025.12.004) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824617/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BWA-meth | BWA-meth mapped trimmed blood methylome reads to GRCh38. Picard marked duplicates and MethylDackel subsequently extracted methylation calls. | Subjects and methods / Methylome analysis and episignature |
| CADD | Variant deleteriousness annotation. | Subjects and methods / In silico prediction |
| Cutadapt | Following FastQC, Cutadapt trimmed raw reads from enzymatic methyl-seq capture libraries. BWA-meth aligned the resulting reads to GRCh38 before duplicate marking and methylation calling. | Subjects and methods / Methylome analysis and episignature |
| FastQC | Inspected raw methylome sequencing reads before cutadapt trimming and bisulfite-aware alignment. | Subjects and methods / Methylome analysis and episignature |
| Picard | Marked duplicates using MarkDuplicates on human bisulfite alignments before methylation calling. | Subjects and methods / Methylome analysis and episignature |
| REVEL | Assessed missense variants with REVEL as one of five prediction tools, using published deleteriousness cutoffs and reporting the results in Table S2. | Subjects and methods / In silico prediction |

XML SHA-256: `3297efcf4433f0becf763eb048427d5928cc3c7d18aef51e55d7d9c5318f3a67`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P175: Allele frequency trajectories across age groups reveal ongoing natural selection shaping disease susceptibility

American Journal of Human Genetics · 2026-07-24 · [DOI](https://doi.org/10.1016/j.ajhg.2026.07.002) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504339/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| CADD | Variant deleteriousness annotation. | Material and methods / Annotation of candidate variants and identification of causal variants through LD analyses, VEP, and GTEx |
| PLINK | Used for genotype quality control. | Material and methods / Quality controls for the whole-genome genotyping data |
| Ensembl VEP | Variant consequence annotation. | Material and methods / Annotation of candidate variants and identification of causal variants through LD analyses, VEP, and GTEx |

XML SHA-256: `cccf77ab19ccef0bb718ca6f955d485a32047edf9a44dfcf5142029406b992bf`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P176: MSH3 is a genetic modifier of somatic repeat instability in X-linked dystonia parkinsonism

American Journal of Human Genetics · 2025-12-23 · [DOI](https://doi.org/10.1016/j.ajhg.2025.12.002) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824618/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| DESeq2 | Used DESeq2 median-of-ratios normalization before estimating unwanted technical variation with SVA and residualizing expression values. | Subjects, material, and methods / RNA-sequencing analysis |
| GATK | Described variant discovery under GATK best practices, followed by VEP annotation on GRCh37 and additional variant selection. | Subjects, material, and methods / Whole-exome sequencing |
| GEMMA | Mixed-model association or variance components. | Subjects, material, and methods / Single-variant analysis |
| Picard | Used CollectHsMetrics to assess target exome coverage. Required at least 70% of the exome to reach 10-fold coverage for inclusion. | Subjects, material, and methods / Whole-exome sequencing |
| PLINK | Used Plink v.1.9.0 to QC previously generated genome-wide SNV genotypes in 163 samples: --geno<=0.02, --mind<=0.02, MAF>=0.01 and a heterozygosity deviation rule. The retained variants underwent a separate GEMMA mixed-model GWAS. | Subjects, material, and methods / Genome-wide association analysis |
| PLINK 2 | Used Plink v.2.0.0 to subset and QC exome SNVs. Common-variant QC reports --mind<=0.1, --geno<=0.05, HWE=1e-6, MAF>=0.01 and a heterozygosity deviation rule. Rare-SNV QC uses the same missingness limits and MAF<0.01 before separate gene-based analysis. | Subjects, material, and methods / Whole-exome sequencing |
| SKAT-O | Adaptive burden/kernel rare-variant testing. | Subjects, material, and methods / Gene-based association analysis |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Subjects, material, and methods / RNA-sequencing analysis |
| sva | Latent confounder adjustment. | Subjects, material, and methods / RNA-sequencing analysis |
| Ensembl VEP | Variant consequence annotation. | Subjects, material, and methods / Whole-exome sequencing |

XML SHA-256: `3377c3c179d057758dcc338f4b16cd7a5828a4ba477f6ce4abc75b05cfed0485`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P177: TEMR: Trans-ethnic mendelian randomization method using large-scale GWAS summary datasets

American Journal of Human Genetics · 2024-12-16 · [DOI](https://doi.org/10.1016/j.ajhg.2024.11.006) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739928/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| TEMR | The authors applied TEMR to estimate effects of 16 biomarkers with at least two genetic instruments on five disease outcomes. They used European summary statistics to inform estimates in East Asian, African and Hispanic/Latino populations. | Methods / Application |

XML SHA-256: `b0d9680e5ed48669d81de7e87bb898612252ae743d41a26daa2d437120541c4a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P178: Likelihood-based calibration improves the clinical utility of JAG1 functional data for variant classification

American Journal of Human Genetics · 2026-07-13 · [DOI](https://doi.org/10.1016/j.ajhg.2026.06.016) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13439524/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | AlphaFold2 supplied JAG1 structures. The authors aligned residues 31–333 in PyMOL and measured local C-alpha RMSD within 15 residues on either side of the variant. FoldX and Rosetta supplied separate stability estimates. | Material and methods / Structural and stability analysis |
| PyMOL | Aligned AlphaFold2 wild-type/mutant JAG1 residues31-333 in PyMOL v2.5.4 and quantified local C-alpha RMSD within plus/minus15 residues of each variant. | Material and methods / Structural and stability analysis |

XML SHA-256: `9c850af192a4673f8089b27292690d3c650c0dd1d8318f7e619d70d4b2f11894`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P179: Exonic trinucleotide repeat expansions in ZFHX3 cause spinocerebellar ataxia type 4: A poly-glycine disease

American Journal of Human Genetics · 2023-11-29 · [DOI](https://doi.org/10.1016/j.ajhg.2023.11.008) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC10806739/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Beagle | Phased the two family VCF datasets with the 1000 Genomes reference panel before a separate hap-ibd IBD analysis. | Subjects and methods / Genetic analysis |
| ExpansionHunter | Repeat expansion genotyping. | Subjects and methods / Screening of larger datasets |
| GATK | Received small-variant files from sequencing cores or called them from supplied BAMs using GATK. Also applied the Broad CNV workflow to 1-kb GRCh37 genomic intervals. | Subjects and methods / Genetic analysis |
| hap-ibd | Called shared haplotype segments after Beagle phasing. Supplementary Table S1 gives five nested family sets with increasingly short seeds and output lengths to narrow the shared chromosome 16 interval. | Subjects and methods / Genetic analysis |
| Integrative Genomics Viewer (IGV) | Manually curated CNVs in Integrative Genomics Viewer v2.12.2 after GATK calling and comparison with genomic segments shared by affected relatives. | Subjects and methods / Genetic analysis |
| Ensembl VEP | Variant consequence annotation. | Subjects and methods / Genetic analysis |

XML SHA-256: `4a20c1a75c582c62907aac8dfb24fc725ae94d099bbae2ecb5461b450e27487e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P180: Demographic history and genetic variation of the Armenian population

American Journal of Human Genetics · 2024-11-25 · [DOI](https://doi.org/10.1016/j.ajhg.2024.10.022) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PolyPhen-2 | Reported 10,442 variants annotated by PolyPhen as damaging or potentially damaging, including 7,472 shared with SIFT. A novel MEFV missense variant had a PolyPhen score of 0.998. | Results / Variants statistics for modern Armenian dataset |
| SIFT | Reported 12,172 variants annotated by SIFT as damaging or potentially damaging at varying confidence levels. Of these, 7,472 also had a damaging or potentially damaging PolyPhen annotation. | Results / Variants statistics for modern Armenian dataset |
| HapNe-IBD | Inferred changes in population size from the distribution of retained identity-by-descent segments of at least 3 cM. | Material and methods / Population genomic analyses |
| hap-ibd | Called IBD segments and discarded reported segments shorter than 3 cM before inferring population size histories with HapNe-IBD. | Material and methods / Population genomic analyses |
| ADMIXTURE | Estimated ancestry proportions with ADMIXTURE 1.3 after LD pruning in Armenian-only, comparative-modern and combined-ancient/modern datasets, using 199,955, 203,863 and 289,247 SNPs respectively. Ran each analysis five times and passed membership-coefficient matrices to CLUMPP. | Material and methods / Population genomic analyses |
| BCFtools | Counted SNPs and indels at variant positions in a VCF containing 36 Armenian samples. The authors defined variant loci by observed nonreference alleles. | Material and methods / Variant annotation |
| BWA | BWA aligned whole-genome reads to hs37d5 before clonal-read removal with SAMBLASTER. | Material and methods / Data processing for population genomics analyses with WGS samples |
| CLUMPP | Analyzed cluster-membership coefficient matrices from five ADMIXTURE runs with CLUMPP. | Material and methods / Population genomic analyses |
| GATK | Calibrated bases, called per-person gVCFs, imported them into GenomicsDB and used GenotypeGVCFs for joint calls. Separate SNP and indel recalibration and SelectVariants filtering followed. Syrian comparisons used a distinct Long Ranger workflow. | Material and methods / Data processing for population genomics analyses with WGS samples |
| IMPUTE | Genotype imputation. | Material and methods / Imputation |
| KING | Genetic kinship and relatedness estimation. | Material and methods / Data processing for population genomics analyses with WGS samples |
| Picard | Marked duplicates with Picard after BWA alignment and clonal-read removal with samblaster. | Material and methods / Data processing for population genomics analyses with WGS samples |
| PLINK | Used for genotype quality control. | Material and methods / Population genomic analyses |
| SAMtools | After human alignment preprocessing, SAMtools applied the mapping-quality cutoff of 20 before variant calling with GATK. | Material and methods / Data processing for population genomics analyses with WGS samples |
| SHAPEIT | Used SHAPEIT5 with 1000 Genomes phase3 haplotypes for MSMC demographic analyses. Separately used phase_common_static with that reference before CHROMOPAINTER, and common-marker phasing of Armenian genomes before the IMPUTE5 imputation benchmark. | Material and methods / Population genomic analyses |
| smartpca | Genetic ancestry principal components. | Material and methods / Population genomic analyses |
| Ensembl VEP | Variant consequence annotation. | Material and methods / Variant annotation |

XML SHA-256: `da52d87762688261114ecbab2ed96ddd482f7cf2c6ec4b1360e0df9f2051eb8a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P181: Data-driven RNA phenotyping captures genetically regulated dimensions of the transcriptome

American Journal of Human Genetics · 2026-07-01 · [DOI](https://doi.org/10.1016/j.ajhg.2026.06.005) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13361010/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| coloc | Shared-signal colocalization analysis. | Methods / TWAS |
| deepTools | Converted STAR2.7.11b Geuvadis RNA-seq BAMs to bigWig with deepTools bamCoverage using binSize1; other cohorts reused downloaded recount3 bigWigs. | Methods / RNA-seq datasets |
| eCAVIAR | The authors matched xQTL and FinnGen R12 credible-set variants by coordinates and alleles. They summed the products of the two SuSiE inclusion probabilities across shared variants and used a CLPP threshold above 0.01 for 1,302 traits. | Methods / Colocalization between xQTLs and FinnGen GWAS |
| FUSION | Transcriptome-wide association and conditional follow-up. | Methods / TWAS |
| LaDDR | Ran LaDDR again on each truncated/subsampled read dataset before mapping cis-QTLs with tensorQTL, using the same main-pipeline procedure. | Methods / Read-length and -depth simulations |
| MAJIQ | The authors ran MAJIQ v3 with intron retention enabled, quantified sample PSI and compared retained-intron phenotypes with RNA phenotypes by Spearman correlation. | Methods / Intron retention quantification using MAJIQ |
| pyBigWig | The authors used pyBigWig to compute mean RNA coverage per sample and bin, then scaled it by relative sample depth, added eight and took log₂. | Methods / LaDDR phenotyping |
| seqtk | Used trimfq to truncate paired 75-bp RNA-seq reads to 50 bp, then sample to create 50% and 25% depth datasets with a fixed seed shared across mates before rerunning alignment, coverage analysis, LaDDR and tensorQTL. | Methods / Read-length and -depth simulations |
| Snakemake | Analysis workflow execution. | Methods / Method and parameter comparisons |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / RNA-seq datasets |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / Functional enrichment analysis of fine-mapped xQTLs |
| tensorQTL | Molecular QTL mapping. | Methods / xQTL mapping |

XML SHA-256: `1bf57e8fc7856dd285a55fcae868bd9496d7940ada31f88b80a86897fe0af37b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P182: Primary cartilage transcriptional signatures reflect cell-type-specific molecular pathways underpinning osteoarthritis

American Journal of Human Genetics · 2024-11-22 · [DOI](https://doi.org/10.1016/j.ajhg.2024.10.019) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639091/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Cell Ranger | Processed fetal, pediatric and organoid FASTQs with CellRanger v3.0.2 using the human reference transcriptome reported as GRCh38-1.2.0. | Methods / scRNA-seq of fetal tissues and preprocessing |
| clusterProfiler | Performed separate up/down DEG overrepresentation analyses, naming enrichr and enrichGO from ClusterProfiler, with all QC-detected genes as background, set sizes 10–1,500 and FDR-adjusted P below 0.05. | Methods / Enrichment analyses |
| dupRadar | The Methods jointly credit Picard and dupRadar in the optical-duplicate marking step of the RNA-seq workflow. dupRadar uses alignments with duplicate flags to assess duplication as a function of expression. The paper leaves the division of commands unspecified. | Methods / Bulk RNA-seq of osteoarthritis cartilage samples and preprocessing |
| edgeR | Count-based differential expression analysis. | Methods / Bulk RNA-seq of osteoarthritis cartilage samples and preprocessing |
| Enrichr | Gene-set enrichment. | Methods / Enrichment analyses |
| featureCounts | Counted STAR alignments at the gene level with featureCounts from Subread 2.0.3. Separately, the study aggregated RSEM estimates. The released filtering notebook identifies RSEM expected counts as its input. | Methods / Bulk RNA-seq of osteoarthritis cartilage samples and preprocessing |
| fgsea | Performed fgsea on differential-expression genes ranked by log2 fold-change effect size, using Reactome/Hallmark resources, set sizes 10–1,500 and FDR-adjusted P below 0.05. | Methods / Enrichment analyses |
| LDSC | Used for SNP heritability estimation; annotation-stratified genetic enrichment. | Methods / Functional characterization of co-expression modules |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / Power estimation of differential gene expression between osteoarthritis cartilage tissue grades |
| Louvain | Clustered the fetal tissue expression atlas using Seurat Louvain after PCA of 2,000 variable genes, then assigned marker-based cell types. | Methods / scRNA-seq of fetal tissues and preprocessing |
| MAGMA | Used MAGMA1.10 gene-set enrichment of coexpression modules against osteoarthritis GWAS,with GRCh37 and35kb-upstream/10kb-downstream windows; applied FDR across modules and traits. | Methods / Functional characterization of co-expression modules |
| Picard | Reported optical duplicate marking with Picard Tools and dupRadar during RNA-seq QC. | Methods / Bulk RNA-seq of osteoarthritis cartilage samples and preprocessing |
| RSEM | Described RSEM processing of STAR alignment files against the transcriptome and aggregation of RSEM gene-level results with the GTEx aggregate_rsem_results.py workflow. | Methods / Bulk RNA-seq of osteoarthritis cartilage samples and preprocessing |
| RSeQC | The authors used RSeQC 4.0.0 and excluded cartilage samples when over 30% of reads failed the strandness check, alongside other RNA integrity, mapping and library size criteria. | Methods / Bulk RNA-seq of osteoarthritis cartilage samples and preprocessing |
| Scanpy | Used for marker or differential-expression analysis; cell annotation; exploratory representation. | Methods / scRNA-seq data from osteoarthritis cartilage |
| Scrublet | Ran Scrublet separately per sequencing run after CellRanger 3.0.2 and SoupX 1.3, before Seurat 3 analysis. | Methods / scRNA-seq of fetal tissues and preprocessing |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / scRNA-seq of fetal tissues and preprocessing |
| Snakemake | Analysis workflow execution. | Methods / Bulk RNA-seq of osteoarthritis cartilage samples and preprocessing |
| SoupX | Estimated and removed cell-free mRNA from Cell Ranger count matrices using SoupX1.3.0 before Seurat analysis. | Methods / scRNA-seq of fetal tissues and preprocessing |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Bulk RNA-seq of osteoarthritis cartilage samples and preprocessing |
| Subread suite | Counted STAR alignments at the gene level with featureCounts from Subread 2.0.3. Separately, the study aggregated RSEM estimates. The released filtering notebook identifies RSEM expected counts as its input. | Methods / Bulk RNA-seq of osteoarthritis cartilage samples and preprocessing |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Methods / Causal inference analysis |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / scRNA-seq data from osteoarthritis cartilage |
| voom | Mean-variance weights for expression linear models. | Methods / Power estimation of differential gene expression between osteoarthritis cartilage tissue grades |
| WGCNA | Weighted coexpression networks and modules. | Methods / Construction of weighted gene co-expression network and module identification in osteoarthritis cartilage |

XML SHA-256: `a341dce0f9805f735191516ad0178a8a44ec98248dba13a9941f0a2a8178224e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P183: Genetic control of non-coding RNAs in the human brain and their implications for complex traits

American Journal of Human Genetics · 2025-12-16 · [DOI](https://doi.org/10.1016/j.ajhg.2025.11.012) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824624/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| eCAVIAR | The authors ran eCAVIAR as a sensitivity analysis of long noncoding and circular RNA eQTLs against protein-coding expression or splice QTLs. The patterns broadly agreed with the single-causal COLOC results. | Results / Relationship between lncRNA- or circRNA-eQTLs and PCG-eQTLs/sQTLs |
| LAVA | LAVA estimated local genetic correlations among age at menarche, neuroticism and cognitive performance at C1QTNF4-AS1. The positive local correlations helped interpret concordant SMR effects despite negative genome-wide correlations. | Results / Identifying lncRNAs and circRNAs associated with brain-related traits |
| Bowtie 2 | Mapped human brain RNA reads to hg19 and sent unmapped reads to find_circ in ten datasets. | Material and methods / Identification and quantification of circRNAs in the 10 primary brain RNA-seq datasets |
| BWA | BWA-MEM aligned ten brain RNA-seq datasets to hg19 for subsequent CIRI2 detection. The paper reports four threads, score threshold 19 and an A option without its argument. | Material and methods / Identification and quantification of circRNAs in the 10 primary brain RNA-seq datasets |
| CIRI2 | Used CIRI2-reported back-splice junction counts for circRNA quantification in the single-end MSBB cohort. | Material and methods / Identification and quantification of circRNAs in the 10 primary brain RNA-seq datasets |
| CIRIquant | Constructed pseudo-circular circRNA references and realigned RNA-seq through HISAT2 for CIRIquant circRNA expression and circular-to-linear ratios. | Material and methods / Identification and quantification of circRNAs in the 10 primary brain RNA-seq datasets |
| coloc | Shared-signal colocalization analysis. | Material and methods / Integrative analysis of GWAS and eQTL data |
| Cutadapt | After FastQC, Cutadapt removed low-quality bases and adapters in ten primary brain RNA-seq datasets. The processed reads were mapped to hg19 with two-pass STAR and assembled with StringTie for long noncoding RNA identification. | Material and methods / Identification and quantification of lncRNAs in the 10 primary brain RNA-seq datasets |
| DESeq2 | Used DESeq2 for lncRNA, circRNA and protein-coding gene differences in schizophrenia/control organoids and neuronal/nonneuronal populations. lncRNA/protein-coding filters used TPM>0.1 and more than six reads in at least 20% of samples; BH-adjusted P<0.05 selected differences. | Material and methods / Differential gene expression analysis |
| edgeR | Count-based differential expression analysis. | Material and methods / eQTL mapping analysis |
| FastQC | Assessed raw reads from the ten primary brain RNA-seq datasets before removing adapters and low-quality bases for lncRNA analysis. | Material and methods / Identification and quantification of lncRNAs in the 10 primary brain RNA-seq datasets |
| FUSION | Transcriptome-wide association and conditional follow-up. | Material and methods / Integrative analysis of GWAS and eQTL data |
| HEIDI | Applied HEIDI using three to20 cis-eQTL SNPs, reported eQTL P<1.57e-8 and LD bounds0.05–0.9, and required HEIDI P>0.01 alongside Bonferroni-significant SMR. | Material and methods / Integrative analysis of GWAS and eQTL data |
| HISAT2 | Used HISAT2 through CIRIquant to align RNA-seq to pseudo-circular circRNA references for junction-based circRNA quantification. | Material and methods / Identification and quantification of circRNAs in the 10 primary brain RNA-seq datasets |
| LDSC | Used for SNP heritability estimation; annotation-stratified genetic enrichment. | Material and methods / Heritability enrichment analysis and mediated heritability estimation for lncRNAs and circRNAs |
| PEER | Latent confounder estimation. | Material and methods / eQTL mapping analysis |
| PLINK | Used for LD-based variant selection; genetic association analysis. | Results / Functional and heritability enrichment of lncRNA and circRNA-eQTLs |
| SMR | Integrated eQTL and GWAS summaries using top cis-eQTL SMR at eQTL P<5e-8 and a separate multi-SNP analysis with a500-kb window and stated LD pruning; used Bonferroni correction and HEIDI P>0.01. | Material and methods / Integrative analysis of GWAS and eQTL data |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Material and methods / Identification and quantification of lncRNAs in the 10 primary brain RNA-seq datasets |
| StringTie | Assembled STAR alignments with a supplied GENCODE guide using StringTie -G, then combined sample transcript models with StringTie --merge for lncRNA discovery. | Material and methods / Identification and quantification of lncRNAs in the 10 primary brain RNA-seq datasets |
| tensorQTL | Molecular QTL mapping. | Material and methods / eQTL mapping analysis |
| voom | Mean-variance weights for expression linear models. | Material and methods / eQTL mapping analysis |

XML SHA-256: `f712738d2996e5a02826e4d939365bf1889c12ba08f9f65621cecc07798abedc`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P184: A transparent and generalizable deep-learning framework for genomic ancestry prediction

American Journal of Human Genetics · 2026-07-01 · [DOI](https://doi.org/10.1016/j.ajhg.2026.06.003) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504326/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PLINK | Used for genotype quality control. | Methods / Data processing / Construction of a harmonized SNP set |
| RFMix | Local ancestry inference. | Methods / Data processing / MHIB dataset |
| SHAPEIT | Filled missing genotypes with SHAPEIT5 in cohort-only mode, without an external reference, after constructing the 229,986-SNP harmonized ancestry-prediction input set. | Methods / Data processing / Construction of a harmonized SNP set |

XML SHA-256: `d39ae77884b8c3c248835c92978263f3e618aef2396e982a6595447a57b75998`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P185: The methylomic landscape of human articular cartilage development contains epigenetic signatures of osteoarthritis risk

American Journal of Human Genetics · 2024-11-22 · [DOI](https://doi.org/10.1016/j.ajhg.2024.10.017) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639090/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | BEDTools intersect compared differentially methylated regions with fetal knee ATAC regions and Roadmap chondrocyte chromatin states. | Methods / Differential methylation and differential methylated region analyses |
| coloc | Shared-signal colocalization analysis. | Methods / Colocalization analysis |
| limma | Linear modelling and empirical-Bayes differential analysis. | Methods / Differential methylation and differential methylated region analyses |
| Matrix eQTL | Matrix-based QTL association. | Methods / mQTL analysis |
| minfi | Methylation-array preprocessing. | Methods / Generation of genotype and methylation data |
| sva | Latent confounder adjustment. | Methods / Differential methylation and differential methylated region analyses |

XML SHA-256: `48dbc40e346a8d65e1a814b418469c3c669ec7721c44428623df05ba82d85848`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P186: Inherited infertility: Mapping loci associated with impaired female reproduction

American Journal of Human Genetics · 2024-11-19 · [DOI](https://doi.org/10.1016/j.ajhg.2024.10.018) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639076/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Beagle | Imputed Eagle 2.3.5-prephased genotypes with the SISu 4.2 reference panel using the explicitly reported Beagle 08Jun17.d8b build. | Subjects and methods / Genotyping and imputation |
| Eagle | Pre-phased array genotypes and phased the SISu reference-panel whole-genome callset with Eagle 2.3.5, using 20,000 conditioning haplotypes and otherwise reported defaults. | Subjects and methods / Genotyping and imputation |
| GATK | Used a Broad WGS callset produced with HaplotypeCaller under GATK best practices. Hail performed genotype-, sample- and site-level QC iteratively. | Subjects and methods / Genotyping and imputation |
| Hail | Applied iterative genotype-, sample- and variant-level QC using Hail v0.2 to the whole-genome sequences used to construct the SISu v4.2 reference panel, before Eagle phasing and Beagle-based imputation. | Subjects and methods / Genotyping and imputation |
| LDSC | Used for SNP heritability estimation; cross-trait genetic correlation. | Subjects and methods / Genetic correlations and disease enrichment |
| REGENIE | Ran REGENIE 2.2.4 additive and recessive GWAS on imputed genotypes in FinnGen women, adjusting for follow-up/death age, birth year, batch and ten PCs. Recessive tests required at least two minor-allele homozygotes. | Subjects and methods / GWAS |
| SuSiE | Bayesian fine-mapping and credible sets. | Subjects and methods / GWAS |

XML SHA-256: `0d895551794d073cddbc9ea40cac2c5e1778ca28df63e5272f3ef06651c3ea64`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P187: Liver single-nucleus multiome profiling reveals cell-type mechanisms for cardiometabolic traits

American Journal of Human Genetics · 2025-12-02 · [DOI](https://doi.org/10.1016/j.ajhg.2025.11.009) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| popscle | Used the popscle implementation of demuxlet to find singlets and match against all 40 candidate donors per liver multiome well. | Material and methods / Identification of singlet droplets and donor deconvolution |
| ataqv | Computed pseudobulk ATAC quality metrics including TSS enrichment and the percentage of reads overlapping peaks using ataqv 1.0.0. | Material and methods / Cell-type accessible chromatin regions |
| Azimuth | Reference mapping and cell annotation. | Material and methods / Nuclei filtering and cell-type annotation |
| BCFtools | Retained imputed genotypes with R² greater than 0.3. Used BCFtools 1.15.1 and BEDTools to select SNPs overlapping gene coordinates for donor deconvolution. | Material and methods / Genotyping and imputation |
| BEDTools | The authors used BEDTools for variant and read overlaps, BAM-to-BED conversion, blacklist exclusion, union peak sets and comparisons between cell-type and bulk peaks. They also used annotations to compare variants with repressor motifs. | Material and methods / Identification of singlet droplets and donor deconvolution |
| BWA | The authors remapped ATAC-seq reads per cell type and donor in WASP using BWA-MEM 0.7.17 with -M and a forward–reverse insert distribution of 250,150. They then counted peaks by donor. | Material and methods / Mapping caQTL |
| Cell Ranger | Aligned multiome reads with CellRanger-ARC count v2 against GRCh38-2020-A with filtered GENCODE32 annotations, supplying BAMs, barcodes and reference annotations for later donor/cell-type analyses. | Material and methods / 10× multiome assays |
| demuxlet | Ran popscle demuxlet for each multiome well on barcodes with at least 1,000 RNA UMIs. Used GT, base quality 20, mapping quality 30, MAC 4 and call rate 0.95. Tested all 40 donors to identify sample swaps and retained the best-matched singlets. | Material and methods / Identification of singlet droplets and donor deconvolution |
| DESeq2 | Used EDASeq GC correction and DESeq2 size factors for cell-type ATAC marker comparisons, retaining mean counts>=10 and differential peaks at FDR<0.05. Additional caQTL/eQTL workflows used DESeq2 normalization/VST before inverse-normal transformation and FastQTL. | Material and methods / Cell-type marker ATAC-seq peaks |
| FastQTL | Permutation-based molecular QTL mapping. | Material and methods / Mapping caQTL |
| featureCounts | Counted ATAC pseudobulk BAM overlaps with merged cell-type peaks using featureCounts, before EDASeq GC correction and DESeq2 size-factor/marker analyses. | Material and methods / Cell-type marker ATAC-seq peaks |
| GREAT | The authors tested marker peaks for functional enrichment using GREAT, the GO Biological Process ontology and all merged cell-type peaks as background. The marker analysis used downsampled hepatocyte data. | Material and methods / Cell-type marker ATAC-seq peaks |
| Harmony | The authors integrated 50 RNA PCs with Harmony through Seurat IntegrateLayers and used Harmony on 50 LSI components for chromatin accessibility before weighted-nearest-neighbour integration. | Material and methods / Nuclei filtering and cell-type annotation |
| HOMER | Tested liver cell-type marker ATAC peaks for enrichment of known TF motifs with HOMER 4.11, using -size 200 and all merged cell-type peaks as the background. | Material and methods / Cell-type marker ATAC-seq peaks |
| LDSC | Used for SNP heritability estimation; annotation-stratified genetic enrichment. | Material and methods / Heritability enrichment in cell-type peaks |
| Louvain | Clustered liver nuclei by batch on shared-neighbor graphs from 20 PCs at 0.25 to derive cell types used in ambient RNA removal. | Material and methods / Nuclei filtering and cell-type annotation |
| MACS | Called cell-type ATAC peaks with the dated MACS2 2016-02-15 release on merged donor pseudobulk BED reads using no model, shift -100, extension 200, q-value 0.05 and keep-all duplicates. The paper explicitly retained same-location reads from different nuclei after prior nucleus-level deduplication. | Material and methods / Cell-type accessible chromatin regions |
| Picard | Used ReorderSam to align chromosome order in filtered BAMs to the VCF order before genotype-based donor assignment. | Material and methods / Identification of singlet droplets and donor deconvolution |
| SAMtools | The first procedure selected STAR alignments with MAPQ 255. A separate procedure removed flagged alignments, required qualifying pairs and pooled donor BAMs within cell type before peak calling. | Material and methods / Identification of singlet droplets and donor deconvolution |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Material and methods / Nuclei filtering and cell-type annotation |
| Signac | Used Signac to quantify accessibility over bulk ATAC-derived peaks in 138 individuals and to support nuclei QC, including fragments in peaks and TSS enrichment using EnsDb.Hsapiens.v86 annotations. | Material and methods / Nuclei filtering and cell-type annotation |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Material and methods / Identification of singlet droplets and donor deconvolution |
| UCSC liftOver | Converted cell-type ATAC-peak coordinates to GRCh37 before a seven-annotation LDSC analysis with GRCh37 1000G/HapMap references. | Material and methods / Heritability enrichment in cell-type peaks |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Material and methods / Nuclei filtering and cell-type annotation |
| WASP | Allele-swapped read remapping for allelic mapping-bias filtering. | Material and methods / Mapping caQTL |

XML SHA-256: `7dbc798c9834346d9395498d85b3c5d4885248e7f15eb34d3c77ccc41fe234e5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P188: Bi-allelic PRMT9 loss-of-function variants cause a syndromic form of intellectual disability

American Journal of Human Genetics · 2025-11-18 · [DOI](https://doi.org/10.1016/j.ajhg.2025.10.014) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808985/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PyMOL | Prepared images of the determined apo-PRMT9 structure in PyMOL. | Subjects and methods / PRMT9 production, purification, crystallization, and structural determination |

XML SHA-256: `9a8ca2fb7bc8e9d675bb1200f1ed5e2c00a6c3101e4b5ce094b6fab522b9ac51`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P189: Proteome-wide Mendelian randomization and functional studies uncover therapeutic targets for polycystic ovarian syndrome

American Journal of Human Genetics · 2024-11-13 · [DOI](https://doi.org/10.1016/j.ajhg.2024.10.008) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639085/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| clusterProfiler | Tested GO and KEGG functional enrichment of primary-MR PCOS therapeutic targets with nominal MR P below 0.05, using Fisher exact tests and FDR below 0.05. | Material and methods / Functional enrichment analysis for therapeutic targets for PCOS |
| coloc | Shared-signal colocalization analysis. | Material and methods / Bayesian colocalization analysis |
| HEIDI | Used HEIDI to investigate whether protein–PCOS associations reflected distinct linked variants; reported P<0.05 as heterogeneity evidence and P>0.05 as the pass criterion in the results. | Material and methods / SMR and heterogeneity in dependent instruments tests |
| MR-PRESSO | MR pleiotropy/outlier sensitivity. | Material and methods / Genetic instrument selection and primary mendelian randomization analysis |
| MungeSumstats | GWAS summary-statistic formatting, QC and genome-build harmonization. | Material and methods / Genetic instrument selection and primary mendelian randomization analysis |
| SMR | Used SMR as a supplementary association analysis after primary plasma-protein Mendelian-randomization findings for PCOS, with SMR P<0.05 and a separate HEIDI screen. | Material and methods / SMR and heterogeneity in dependent instruments tests |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Material and methods / Genetic instrument selection and primary mendelian randomization analysis |

XML SHA-256: `6fe50057926dacbc242d400e391db7d721751ba8d706e5c00a5e9cb668bdb723`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P190: A deep dive into statistical modeling of RNA splicing QTLs reveals variants that explain neurodegenerative disease

American Journal of Human Genetics · 2025-11-12 · [DOI](https://doi.org/10.1016/j.ajhg.2025.10.012) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12626415/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| MAJIQTL | MAJIQTL integrated splicing and isoform-ratio phenotypes, weighted multiple tests for sGene discovery and modeled variant effects. This is a distinct downstream tool. | Results / MAJIQTL offers a robust and powerful statistical framework for sQTL discovery and analysis |
| ACAT | Cauchy aggregation of association evidence. | Results / Analysis of GTEx tissues points to potential improvement for sQTL modeling |
| coloc | Used COLOC to compare MAJIQTL-derived splicing QTLs with Alzheimer and Parkinson GWAS summary statistics and retained colocalized signals at PPH4>0.5. | Results / MAJIQTL improves sQTL enrichment in functional annotation and identifies sQTLs that explain the GWAS signal for neurodegenerative disorders |
| LeafCutter | Used LeafCutter intron-cluster splicing quantification as one molecular representation in the standard sQTL benchmark across five GTEx tissues, comparing it with MAJIQ LSVs and normalized Salmon isoform expression. | Results / Analysis of GTEx tissues points to potential improvement for sQTL modeling |
| MAJIQ | The authors used MAJIQ local splicing variation measurements to represent junction use in their sQTL analysis and integrated this information with isoform ratios. | Results / Analysis of GTEx tissues points to potential improvement for sQTL modeling |
| QTLtools | Molecular QTL mapping and QC. | Results / Analysis of GTEx tissues points to potential improvement for sQTL modeling |
| rMATS | Discussed rMATS as an example of event-based splicing quantification and described compatibility with MAJIQTL. The study does not establish that the authors ran rMATS. | Results / MAJIQTL offers a robust and powerful statistical framework for sQTL discovery and analysis |
| Salmon | Used Salmon transcript TPM and normalized isoform abundance within each gene to form percentage phenotypes for sQTL comparisons. MAJIQTL combines these isoform representations with MAJIQ splice-junction/event quantifications. | Results / Analysis of GTEx tissues points to potential improvement for sQTL modeling |
| SpliceAI | Defined splice-site-disrupting sQTL annotations using SpliceAI delta scores>0.2 at the relevant 5-prime or 3-prime junction site, then compared their enrichment among discovered sQTLs. | Results / MAJIQTL improves sQTL enrichment in functional annotation and identifies sQTLs that explain the GWAS signal for neurodegenerative disorders |

XML SHA-256: `44f6ab09c1f38e8f26fa9d8f37c3c88fde3a61efa85113a67259d2bb9927fb71`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P191: Integrating social determinants of health and genetic risk in disease risk models

American Journal of Human Genetics · 2026-06-22 · [DOI](https://doi.org/10.1016/j.ajhg.2026.05.014) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13384252/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Hail | Lifted the supplied eMERGE risk variants from GRCh37 to GRCh38 using Hail0.2.130 before calculating raw polygenic scores with the separate AoUPRS library. | Methods / Genetic data analysis and genome-wide association study / PGS calculation |
| KING | Genetic kinship and relatedness estimation. | Methods / Genetic data analysis and genome-wide association study / PCA and genetic relationship matrix generation |
| METAL | GWAS meta-analysis. | Methods / Genetic data analysis and genome-wide association study / GWAS |
| PLINK | Used for genotype quality control; LD-based variant selection. | Methods / Genetic data analysis and genome-wide association study / PCA and genetic relationship matrix generation |
| PLINK 2 | Used for genetic principal components. | Methods / Genetic data analysis and genome-wide association study / PCA and genetic relationship matrix generation |
| SAIGE | Used SAIGE1.3.6 to build ancestry-specific sparse GRMs and run two-stage binary GWAS on BGEN srWGS data;single-variant tests required MAC>=200 and Firth effect correction at P<=0.05. | Methods / Genetic data analysis and genome-wide association study / GWAS |
| SHAP | Model feature attribution. | Methods / Risk prediction / Shapley Additive Explanations values |
| GENESIS | PC-AiR principal components for non-European ancestry groups using SNPRelate KING-robust relatedness. | Methods / Genetic data analysis and genome-wide association study / PCA and genetic relationship matrix generation |
| SNPRelate | KING-robust pairwise relatedness supplied to GENESIS PC-AiR for principal components in non-European ancestry groups. | Methods / Genetic data analysis and genome-wide association study / PCA and genetic relationship matrix generation |

XML SHA-256: `bbebe3e62f8b9224f40e8de19d2bd1d63234fcaabf742de36a379b05a0750db2`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P192: An abdominal obesity missense variant in the adipocyte thermogenesis gene TBX15 is implicated in adaptation to cold in Finns

American Journal of Human Genetics · 2024-11-01 · [DOI](https://doi.org/10.1016/j.ajhg.2024.10.001) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568758/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| popscle | Used popscle demuxlet with donor genotypes for pooled droplets and imputed genotypes for nuclei, selecting best-matched singlets with minimum mapping quality 30. | Methods / Processing of SAT snRNA-seq data in KOBS |
| HaploReg | Reported HaploReg 4.2 r² of zero for rs10494217 and rs4659153. The study separately reported r² of 0.03 in its Finnish METSIM cohort. | Discussion |
| CADD | Reported a database-derived value of 25.7 for rs10494217, labeled CADD-SV in the source, as one component of TBX15 variant interpretation. | Results / Identification of an abdominal obesity GWAS missense variant within a unique adipocyte marker gene |
| CELLECT | CELLECT 1.3.0 used adipose cell-type specificity profiles and GWAS summary statistics for WHRadjBMI, MASLD and type 2 diabetes to estimate cell-type enrichments across three Finnish cohorts. | Methods / Prioritizing adipose cell types based on enriched heritability of abdominal obesity |
| CELLEX | The authors used CELLEX on annotated subcutaneous-adipose single-nucleus counts from CRYO-Twin, KOBS and RYSA to obtain gene-by-cell-type expression specificity estimates for CELLECT. | Methods / Prioritizing adipose cell types based on enriched heritability of abdominal obesity |
| demuxlet | Demultiplexed an eight-sample pool with donor genotypes and minimum mapping quality 30. Excluded doublets and ambiguous droplets. In a separate nuclei workflow, used imputed genotypes, retained best-matched singlets and followed with DoubletFinder. | Methods / Processing of SAT snRNA-seq data in KOBS |
| DoubletFinder | Single-cell doublet detection. | Methods / Processing of SAT snRNA-seq data in RYSA |
| Eagle | Used Eagle 2.4 for haplotype phasing in the Michigan Imputation Server workflow, followed by minimac4 imputation with HRC r1.1 2016. | Methods / Genotype quality control and imputation in KOBS, RYSA, and METSIM |
| FastQC | Evaluated raw and mapped single-nucleus RNA-seq data from adipose tissue. The methods give neither the FastQC version nor the mapped-input settings. | Methods / Processing of SAT snRNA-seq data in RYSA |
| featureCounts | Generated gene counts using featureCounts for paired 75-bp SAT RNA-seq from BMI-discordant monozygotic twins after STAR two-pass mapping to hg38/Ensembl 104. | Methods / SAT bulk RNA-seq data from the BMI-discordant MZ twin cohort |
| Harmony | The authors integrated adipose nuclei by batch with Harmony before Louvain clustering using the first 30 corrected dimensions. | Methods / Processing of SAT snRNA-seq data in RYSA |
| KING | Genetic kinship and relatedness estimation. | Methods / Study cohorts / Metabolic syndrome in men cohort |
| LDSC | Used for SNP heritability estimation; annotation-stratified genetic enrichment. | Methods / Prioritizing adipose cell types based on enriched heritability of abdominal obesity |
| Louvain | Clustered adipose nuclei on 30 PCs at 0.8 in KOBS and 0.5 in RYSA. Repeated RYSA clustering on Harmony components after decontamination. | Methods / Processing of SAT snRNA-seq data in KOBS |
| Minimac | Used Michigan Imputation Server/Eagle 2.4/Minimac4 with HRC r1.1 (2016) for KOBS genotype imputation after allele/duplicate checks; separate METSIM data usedTOPMed server/Eagle 2.4/Minimac4 with TOPMed r2. Post-imputation QC excluded R2 < 0.3. | Methods / Genotype quality control and imputation in KOBS, RYSA, and METSIM |
| Picard | Obtained RNA-seq QC metrics with Picard. Converted UK Biobank genotypes from hg19 to hg38 for LD and haplotype analyses, including a chromosome 1 analysis. | Methods / SAT bulk RNA-seq data from the BMI-discordant MZ twin cohort |
| PLINK | Used for genotype quality control. | Methods / Genotype quality control and imputation in KOBS, RYSA, and METSIM |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / Processing of SAT snRNA-seq data in KOBS |
| SIFT | Read SIFT deleteriousness predictions for rs10494217 through the VEP-based transcript interpretation, including a low-confidence prediction for one transcript. | Results / Identification of an abdominal obesity GWAS missense variant within a unique adipocyte marker gene |
| SingleR | Reference-based cell annotation. | Methods / Processing of SAT snRNA-seq data in KOBS |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Processing of SAT snRNA-seq data in KOBS |
| Ensembl VEP | Used VEP to inspect predicted consequences of TBX15 missense variant rs10494217 across two transcripts, including the SIFT annotations reported through that interpretation. | Results / Identification of an abdominal obesity GWAS missense variant within a unique adipocyte marker gene |

XML SHA-256: `6d8f96c90682633e9bbb02269e6cf2d94690dfe31e6f72d9c68770825e1ef658`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P193: Origins and implications of intron retention quantitative trait loci in human tissues

American Journal of Human Genetics · 2025-11-04 · [DOI](https://doi.org/10.1016/j.ajhg.2025.10.002) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808957/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| coloc | Shared-signal colocalization analysis. | Methods / Colocalization analysis |
| GCTA | Heritability, mixed-model association or conditional analysis. | Methods / Narrow-sense heritability estimates of irQTL |
| PEER | Latent confounder estimation. | Methods / irQTL analysis |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / Perturbation experiments |

XML SHA-256: `8611f79305c31cde3c28ee50d799c8652e494c8d089878a3403ea284c2b12703`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P194: Individuals who deviate from polygenic expectation are enriched for damaging variants in genes linked to rare disease

American Journal of Human Genetics · 2026-06-22 · [DOI](https://doi.org/10.1016/j.ajhg.2026.05.013) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504349/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Used +split-vep to separate variant consequences by transcript, prioritizing protein-coding MANE Select transcripts with a GENCODE 39 canonical fallback for genes without MANE Select. | Methods / Variant consequence annotation |
| CADD | Variant deleteriousness annotation. | Methods / Variant consequence annotation |
| LOFTEE | Used LOFTEE v.1.04_GRCh38 with VEP105 to annotate exome loss-of-function confidence, selecting MANE Select protein-coding transcripts with GENCODE v39 canonical fallback for downstream variant categories. | Methods / Variant consequence annotation |
| PLINK | Used for genotype quality control. | Methods / Burden testing on phenotype misalignment |
| REGENIE | Used REGENIE 4.1 for MAF <0.1% pLoF and damaging-missense gene tests of phenotype misalignment. Step 1 used QCed array genotypes and sequencing tranche; misaligned-status tests used binary mode, while original continuous-trait comparisons used apply-rint. | Methods / Burden testing on phenotype misalignment |
| REVEL | Read REVEL scores through VEP 105 and the dbNSFP 4.3 plugin. For eligible protein-altering consequences, REVEL ≥ 0.773 or CADD ≥ 28.1 supported the damaging category. | Methods / Variant consequence annotation |
| SAIGE | Used a SAIGE array-genotype GRM as input to phenotype-specific greedy maximal-unrelated-set selection,excluding third-degree-or-closer relationships with G>2^-3.5. | Methods / Misaligned phenotype classification / Filtering to unrelated individuals |
| SpliceAI | Variant splice-impact prediction. | Methods / Variant consequence annotation |
| Ensembl VEP | Variant consequence annotation. | Methods / Variant consequence annotation |

XML SHA-256: `c2a5cbd8fc6f6234e930a0c736a47423455b1c2e40dba96e20ffeb306737a2fd`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P195: 3D genome topology distinguishes molecular subgroups of medulloblastoma

American Journal of Human Genetics · 2024-10-30 · [DOI](https://doi.org/10.1016/j.ajhg.2024.10.003) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639096/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | The authors compared compartment signs with brain H3K27ac using Jaccard similarity, intersected features and used reldist, closest and window to examine boundaries around differentially expressed genes. | Material and methods / Transcriptome analysis / Differential expression |
| BWA | The authors list BWA as a dependency of Juicer 1.6 CPU for building human Hi-C contact maps with hg38 coordinates. | Material and methods / Hi-C contact maps |
| ChIPseeker | Analyzed Hi-C loop-anchor coordinates with ChIPseeker using the reported UCSC.hg38.knownGene annotations after Juicer contact-map processing and resolution/long-range-contact quality checks. | Material and methods / Hi-C contact maps |
| HISAT2 | Mapped RNA-seq to the stated no-alt-plus-hs38d1 hg38 reference with HISAT2 2.1.0 --rna-strandness RF --downstream-transcriptome-assembly. | Material and methods / Transcriptome analysis / Differential expression |
| HTSeq | Used the HTSeq count function, reported as version 0.13, to prepare a count table after HISAT2 alignment to hg38 and SAMtools sorting/conversion. Differential expression used limma with voom transformation. | Material and methods / Transcriptome analysis / Differential expression |
| Integrative Genomics Viewer (IGV) | Reported IGV v2.12.3 among the tools used to visualize Hi-C contacts and annotated features,together with Juicebox,HiCExplorer and pyGenomeTracks. | Material and methods / General statistical analysis and plotting |
| Juicer | Hi-C read processing and contact maps. | Material and methods / Hi-C contact maps |
| limma | Linear modelling and empirical-Bayes differential analysis. | Material and methods / Transcriptome analysis / Differential expression |
| SAMtools | SAMtools sorted HISAT2 output, converted it to BAM and indexed it for subsequent HTSeq counting. | Material and methods / Transcriptome analysis / Differential expression |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Material and methods / SNF clustering |
| voom | Mean-variance weights for expression linear models. | Material and methods / Transcriptome analysis / Differential expression |

XML SHA-256: `4fccad7f6d187f3b1195ea7b65ab9b044a80d33440a548954e6787ac13b95da8`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P196: De novo variants in LDB1 are linked to distinct neurodevelopmental phenotypes determined by variant location and differing pathomechanisms

American Journal of Human Genetics · 2026-06-19 · [DOI](https://doi.org/10.1016/j.ajhg.2026.05.012) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504347/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaMissense | Used AlphaMissense among five missense predictors for LDB1. The p.Arg181Gln variant had the lowest reported AlphaMissense score, 0.59. | Subjects and methods / In silico analysis |
| CADD | Variant deleteriousness annotation. | Subjects and methods / In silico analysis |
| REVEL | Compared LDB1 missense variants using REVEL and four other predictors. The p.Arg181Gln variant had the lowest reported REVEL score, 0.53. | Subjects and methods / In silico analysis |
| SIFT | Used SIFT alongside CADD, REVEL, AlphaMissense and PrimateAI to assess LDB1 missense variant pathogenicity. | Subjects and methods / In silico analysis |
| SpliceAI | Variant splice-impact prediction. | Subjects and methods / In silico analysis |

XML SHA-256: `95faa1a0d1c00735514e9c2c97c83e61f5a6b83865b373e6f129842ccd286299`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P197: MARK2 variants cause autism spectrum disorder via the downregulation of WNT/β-catenin signaling pathway

American Journal of Human Genetics · 2024-10-16 · [DOI](https://doi.org/10.1016/j.ajhg.2024.09.006) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568763/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | The authors incorporated AlphaFold2 information when combining the modeled KA1 domain of human MARK2 with the kinase and ubiquitin-associated domains from experimental structure 1ZMU. | Material and methods / Model construction and calculation |
| CADD | Variant deleteriousness annotation. | Material and methods / Detection of MARK2 variants |
| clusterProfiler | Used clusterProfiler GO analysis and GSEA for genes meeting the RNA-seq differential-expression criteria P below 0.05 and absolute log2 fold change above 1.5. | Material and methods / RNA sequencing |
| DESeq2 | Reported DESeq2 normalization and differential expression after Salmon transcriptome quantification, with P<0.05 and absolute log2FC>1.5 selection. The paragraph states R 4.2.2. | Material and methods / RNA sequencing |
| GSEA | Ranked gene-set enrichment. | Material and methods / RNA sequencing |
| PolyPhen-2 | Counted the PolyPhen2 call together with SIFT, CADD and REVEL when filtering MARK2 missense variants. At least three of the four had to predict a deleterious effect. | Material and methods / Detection of MARK2 variants |
| REVEL | Counted deleterious predictions from REVEL, PolyPhen2, SIFT and CADD. The study retained missense variants supported by more than two of the four tools. | Material and methods / Detection of MARK2 variants |
| Salmon | Used Salmon 1.0.0 in the reported SAF Pattern workflow to map paired-end 150 bp RNA-seq reads against GRCh38 genome/transcriptome resources before DESeq2 differential expression. | Material and methods / RNA sequencing |
| SIFT | Counted the SIFT call among four predictors used to screen MARK2 missense variants. Inclusion required deleterious predictions from more than two of the four. | Material and methods / Detection of MARK2 variants |

XML SHA-256: `88e5e37c9ddcd71c7aaa2429af134c25a7260edde6981956f685345e73b87082`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P198: Where is the boundary of the human pseudoautosomal region?

American Journal of Human Genetics · 2024-10-14 · [DOI](https://doi.org/10.1016/j.ajhg.2024.09.005) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568759/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Bowtie 2 | Mapped human haploid-cell reads to hg38 with the chrY pseudoautosomal region masked before donor-level alignment aggregation and genotyping. | Methods / Single-sperm sequencing |
| RepeatMasker | Masked simple repeats in Y-chromosome assemblies with RepeatMasker4.1.5 before separate tandem-repeat masking with TRF4.09 and progressiveMauve alignment for clock-model comparisons. | Methods / Reanalysis of Y chromosomes sequenced by Hallast and colleagues |
| Sambamba | Alignment processing and duplicate removal. | Methods / Single-sperm sequencing |
| SAMtools | SAMtools combined pseudoautosomal-region alignments across cells of the same donor. Sambamba then marked duplicates and FreeBayes called variants. | Methods / Single-sperm sequencing |

XML SHA-256: `c00fe16d9e42a3dd58df478207b86b0fbe70bfee6a4d0609b637c4c22080e1af`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P199: Logica: A likelihood framework for cross-ancestry local genetic correlation estimation using summary statistics

American Journal of Human Genetics · 2025-10-23 · [DOI](https://doi.org/10.1016/j.ajhg.2025.10.001) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12739644/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| METAL | GWAS meta-analysis. | Material and methods / Real data applications |
| Popcorn | Cross-population genetic correlation. | Material and methods / Simulations |
| Ensembl VEP | Variant consequence annotation. | Material and methods / Real data applications |

XML SHA-256: `1f93b12ec761a3159a6d77d4cab15112418959284039e1ed4018dd815acc1fed`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P200: Genome-wide analysis implicates inner ear development in Ménière disease

American Journal of Human Genetics · 2026-06-16 · [DOI](https://doi.org/10.1016/j.ajhg.2026.05.011) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13393102/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| LDSC | Used for SNP heritability estimation. | Subjects and methods / Heritability estimate |
| MAGMA | Mapped meta-analysis SNP P-values to build38 NCBI protein-coding genes with symmetric10kb windows,European1000Genomes Phase3 LD and uniform GWAS sample size; used Bonferroni over annotated genes. | Subjects and methods / MAGMA gene association |
| METAL | GWAS meta-analysis. | Subjects and methods / GWAS meta-analysis |
| PLINK | Used Plink 1.9 LD clumping with r2=0.05 and a European 1000 Genomes reference to select index variants. Applied P<5e-8 first, then P<5e-7 for regions without an earlier clump, and retained unsupported singleton loci separately. | Subjects and methods / Index SNP selection |
| PLINK 2 | Used for genotype quality control. | Subjects and methods / Contributing biobanks and GWASs / AoU Research Program |
| REGENIE | Ran All of Us Meniere disease GWAS with REGENIE using age, sex, age squared, age-squared-by-sex and ten PCs after CDR v8 sequencing/phenotype selection and PLINK2 QC. | Subjects and methods / Contributing biobanks and GWASs / AoU Research Program |
| SAIGE | Reused SAIGE-generated Ménière-disease GWAS summaries from MVP,Pan-UKB and BBJ in a multibiobank analysis. | Subjects and methods / Contributing biobanks and GWASs / MVP |
| Seurat | Used for cell annotation. | Subjects and methods / Human inner ear gene expression |
| SuSiE | Bayesian fine-mapping and credible sets. | Subjects and methods / Fine-mapping |
| UCSC liftOver | Converted Pan-UKB and BBJ GWAS summary-statistic coordinates from GRCh37 to GRCh38 before METAL meta-analysis. | Subjects and methods / GWAS meta-analysis |
| Ensembl VEP | Variant consequence annotation. | Subjects and methods / Variant consequences |

XML SHA-256: `56c38e0cf1ead752938f859157f6b57f053b897937df0573ddc492f8cdb8fa61`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P201: Profiling genetically driven alternative splicing across the Indonesian archipelago

American Journal of Human Genetics · 2024-10-08 · [DOI](https://doi.org/10.1016/j.ajhg.2024.09.004) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568790/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | The authors use AlphaFold predictions to interpret a DNM3 exon-skipping event and report little apparent structural impact. | Results / Characterization of Indonesian cis-sQTLs in whole blood |
| clusterProfiler | Tested GO and KEGG overrepresentation with all tested genes as universe and FDR 0.05, then simplified GO results with REVIGO using similarity 0.9 and the SimRel metric. | Subjects, material, and methods / Gene ontology overrepresentation analysis |
| coloc | Shared-signal colocalization analysis. | Subjects, material, and methods / Colocalization analysis with genome-wide association study hematological traits |
| DEXSeq | The authors applied DEXSeq to transcripts within genes in pairwise population comparisons. Their IST_DEX helper fit a differential-usage model after filtering and abundance adjustment and selected switches by isoform-fraction difference and adjusted P value. | Subjects, material, and methods / Isoform switching analyses |
| FastQC | Assessed raw RNA-seq reads for all 115 samples before quality trimming and alignment. | Subjects, material, and methods / RNA-seq processing |
| LeafCutter | Used LeafCutter to cluster intron excision events and calculate standardized, quantile-normalized excision ratios for sQTL phenotypes. The paper reports50reads per cluster and a500kb maximum intron length. | Subjects, material, and methods / Differential alternative splicing analysis |
| liftOver R workflow (rtracklayer interface) | Converted BLUEPRINT sQTL coordinates from hg19 to hg38 with the reported R liftOver packagev1.26.0 before cross-population comparison using mashr. | Subjects, material, and methods / Identifying shared cis-sQTLs and differences in effect sizes |
| limma | Linear modelling and empirical-Bayes differential analysis. | Subjects, material, and methods / Isoform switching analyses |
| mashr | Population sQTL sharing uses QTLTools effect/SE, a random40% set for null correlation and prior fitting, and a strong minimum-P SNP/intron-cluster set for covariance learning and prediction. Sharing requires the same sign and magnitudes within factor0.5; significance is LFSR<0.05. European MAF exclusions leave some variants untested. | Subjects, material, and methods / Identifying shared cis-sQTLs and differences in effect sizes |
| PEER | Latent confounder estimation. | Subjects, material, and methods / cis-sQTL mapping |
| QTLtools | Molecular QTL mapping and QC. | Subjects, material, and methods / cis-sQTL mapping |
| Salmon | Obtained transcript TPM with Salmon 1.9.0 and supplied these abundances to SUPPA2 to calculate sample-wise alternative-splicing PSI for events generated from GRCh38 Ensembl release 110 annotations. | Subjects, material, and methods / Differential alternative splicing analysis |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Subjects, material, and methods / RNA-seq processing |
| SUPPA2 | The authors used SUPPA2 to generate events from Ensembl GRCh38 release 110 and calculate percent spliced in from Salmon 1.9.0 transcript TPM. They subsequently adjusted PSI for study covariates with fractional regression and selected events by absolute change and FDR. | Subjects, material, and methods / Differential alternative splicing analysis |
| Trimmomatic | Used Trimmomatic0.36 to remove leading/trailing RNA-seq bases below Phred20, then STAR with EndToEnd and sjdbOverhang100 against GRCh38 Ensembl110. | Subjects, material, and methods / RNA-seq processing |

XML SHA-256: `405d53aae833dabbdca2d4dcf82fd0ce5d250102cd27c27f0e707acbb3b4163f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P202: Maternal age and genome-wide failure of meiotic recombination are associated with triploid conceptions in humans

American Journal of Human Genetics · 2025-10-14 · [DOI](https://doi.org/10.1016/j.ajhg.2025.09.014) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808983/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BWA | BWA aligned biopsy sequence data to GRCh37 in a bespoke examination of ploidy. FreeBayes subsequently identified variants. | Subjects, material, and methods / Sequencing data analysis |

XML SHA-256: `b7f481c36d061c0258e1e1741805793fb19acb9077119e713e4b14f508c63a69`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P203: Cross-ancestry analysis of brain QTLs enhances interpretation of schizophrenia genome-wide association studies

American Journal of Human Genetics · 2024-10-02 · [DOI](https://doi.org/10.1016/j.ajhg.2024.09.001) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568756/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Picard | Used PicardTools 1.1 to remove duplicate genomic reads. Used PicardTools 1.139 with STAR and RNA-SeQC to collect technical covariates for expression analysis. | Subjects and methods / Variant identification |
| BWA | BWA-MEM mapped cleaned DNA reads to hg19/GRCh37 before mapping-quality and duplicate filtering for variant identification. | Subjects and methods / Variant identification |
| coloc | Shared-signal colocalization analysis. | Subjects and methods / Colocalization |
| FastQC | Evaluated per-base sequence quality, duplication levels and quality-score distributions for each sample in the SOAPnuke-filtered DNA and RNA sequencing workflow. | Subjects and methods / Data quality control |
| GATK | Reported GATK best-practices discovery of SNPs and short indels after alignment processing, yielding approximately 29 million variants. | Subjects and methods / Variant identification |
| HEIDI | Included the default-described SMR HEIDI test and retained prioritized schizophrenia genes with HEIDI P>0.05 together with Bonferroni-significant SMR. | Subjects and methods / Summary-data-based mendelian randomization |
| LDSC | Used for annotation-stratified genetic enrichment. | Subjects and methods / Partitioned LDSR |
| METAL | GWAS meta-analysis. | Subjects and methods / eQTL fine-mapping |
| MetaXcan | Predicted expression association. | Subjects and methods / Prioritizing genes underlying GWAS hits using MetaXcan |
| PEER | Latent confounder estimation. | Subjects and methods / Covariate selection |
| PLINK | Genotype QC, association, relatedness, LD or score calculations. | Subjects and methods / Population validation, imputation, and filtering |
| QTLtools | Molecular QTL mapping and QC. | Subjects and methods / cis-eQTL mapping |
| RSEM | Quantified genes and transcripts with RSEM 1.3.0 after STAR 2.4.2a alignment. | Subjects and methods / Gene expression quantification and quality control |
| SAMtools | SAMtools removed human alignments below MAPQ 10. Picard performed duplicate removal. | Subjects and methods / Variant identification |
| SMR | Applied SMR to significant QTL summaries filtered at FDR<0.05 and schizophrenia GWAS summaries filtered at P<5e-8, then required Bonferroni-significant SMR and HEIDI P>0.05. | Subjects and methods / Summary-data-based mendelian randomization |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Subjects and methods / Gene expression quantification and quality control |
| voom | Mean-variance weights for expression linear models. | Subjects and methods / Gene expression quantification and quality control |

XML SHA-256: `2d035da198a42fbfd1067cedca09c0fc77b108e5269d02af3481cebd8bd1d644`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P204: A scalable framework for identifying allelic series from summary statistics

American Journal of Human Genetics · 2025-10-13 · [DOI](https://doi.org/10.1016/j.ajhg.2025.09.012) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808971/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaMissense | Obtained quantitative AlphaMissense scores from dbNSFP v4. Tested missense categories based on genome-wide score tertiles and, separately, gene-specific category weights based on mean scores. | Results / Alternate annotation and weighting schemes provide consistent results |
| Hail | Used Hail0.2.116 for UKB WES preprocessing and QC, including the LD-pruned high-confidence sample-QC set and QC metrics residualized on20 genotype PCs. Hail with Python also calculated per-gene LD matrices and per-variant MAFs reused by COAST-SS. | Material and methods / Preparation of UKB data / Quality control |
| LOFTEE | Filtered low-confidence LOFTEE calls from protein-truncating variants annotated with VEP109.3, then retained the most severe consequence per variant-gene pair. | Material and methods / Preparation of UKB data / Whole-exome sequencing data |
| PolyPhen-2 | Required probably or possibly damaging PolyPhen together with deleterious SIFT for the damaging mask, and benign PolyPhen together with tolerated SIFT for the benign mask. Both SIFT conditions included their low-confidence labels. | Material and methods / Preparation of UKB data / Whole-exome sequencing data |
| SAIGE | Calculated per-variant lipid-trait effects and standard errors with SAIGE1.3.0 among390,865UKB participants,using inverse-normalized traits and a sparse GRM. | Material and methods / Preparation of UKB data / Association analysis |
| SIFT | Required deleterious SIFT, including low-confidence deleterious, together with probably or possibly damaging PolyPhen for the damaging mask. Tolerated SIFT, including low-confidence tolerated, together with benign PolyPhen defined the benign mask. | Material and methods / Preparation of UKB data / Whole-exome sequencing data |
| SKAT | Rare-variant sequence-kernel association. | Material and methods / COAST from summary statistics |
| Ensembl VEP | Variant consequence annotation. | Material and methods / Preparation of UKB data / Whole-exome sequencing data |

XML SHA-256: `19095a8cf795209c6a2cfb83096a9dddd3cecfe3915390f841d2ff5f7ed6d4cf`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P205: DiscoDivas: Leveraging genetic-ancestry continuum information to interpolate PRS for admixed populations

American journal of human genetics · 2026-06-03 · [DOI](https://doi.org/10.1016/j.ajhg.2026.05.006) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504350/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| DiscoDivas | DiscoDivas interpolated polygenic scores that had been fine-tuned in different ancestry groups, using distances based on 1000 Genomes principal components. The authors evaluated seven quantitative UK Biobank traits and used All of Us for fine-tuning and UK Biobank and Mass General Brigham for testing coronary artery disease and type 2 diabetes. | Results / Overview of DiscoDivas |
| LDpred | Used LDpred2 to adjust SNP effects for real GWAS data in the conventional multi-population PRS comparator, then selected predictive scores and trained their linear combination in fine-tuning data. | Results / Overview of multi-population GWAS PRS model |
| PLINK 2 | Genotype QC, association and score calculation. | Methods / Data / Simulated data |
| PRS-CS | Used PRS-CS to adjust SNP effects for simulated GWAS data in the conventional multi-population PRS comparator pipeline, followed by independent tuning and linear combination of single-GWAS scores. | Results / Overview of multi-population GWAS PRS model |

XML SHA-256: `2d74f341fbaacb04f31bae9c0f28e72ed1c23c0e3cd10aff3a3d14062a77db32`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P206: Large-scale application of ClinGen-InSiGHT APC-specific ACMG/AMP variant classification criteria leads to substantial reduction in VUS

American Journal of Human Genetics · 2024-10-01 · [DOI](https://doi.org/10.1016/j.ajhg.2024.09.002) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568752/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| LOVD | Merged APC locus-specific databases into a LOVD 3.0 reference, downloaded the May 2022 data and reconciled variant records with ClinVar for expert curation. | Methods / ClinVar and LOVD variant extraction and annotation |
| SpliceAI | Variant splice-impact prediction. | Methods / Predictive data (PVS1, PP3, BP1, BP4, and BP7) |
| sva | Latent confounder adjustment. | Methods / ClinVar and LOVD variant extraction and annotation |
| Ensembl VEP | Variant consequence annotation. | Methods / ClinVar and LOVD variant extraction and annotation |

XML SHA-256: `cf61e571df9618218aa676f6ddce6af371a26e3a66aa0bdab433ef4cd516db91`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P207: Joint testing of rare variant burden scores using non-negative least squares

American Journal of Human Genetics · 2024-10-01 · [DOI](https://doi.org/10.1016/j.ajhg.2024.08.021) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11480795/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ACAT | Cauchy aggregation of association evidence. | Methods / Sparse burden association test |
| GCTA-COJO | LD-adjusted conditional or joint GWAS analysis. | Methods / Analysis of UK Biobank data |
| GCTA | Used for LD-based variant selection; conditional or joint association analysis. | Methods / Analysis of UK Biobank data |
| REGENIE | Used REGENIE for common-variant GWAS/step-1 predictors and exome gene tests in quantitative UKB traits. Compared SBAT, SKAT-O, ACAT-V and multiple-mask BURDEN-ACAT, then combined them into GENE_P; variants were grouped by four annotation classes and multiple AAF bins. | Methods / Analysis of UK Biobank data |
| SKAT-O | Adaptive burden/kernel rare-variant testing. | Methods / Combining different gene-based tests into a single p value per gene |
| SnpEff | Variant consequence annotation. | Methods / Annotations and AAF cutoffs for burden scores |

XML SHA-256: `fc9fc558adee3f0801b7367540e3bcae265c7016ef2abe8e02a190680a2a45dd`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P208: Distinguishing syndromic and nonsyndromic cleft palate through analysis of protein-altering de novo variants in 818 trios

American journal of human genetics · 2025-10-06 · [DOI](https://doi.org/10.1016/j.ajhg.2025.09.009) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808955/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ANNOVAR | Annotated de novo variants with ANNOVAR and selected the exonic and splicing classes for analysis of protein-altering variants in cleft-palate trios. | Subjects and methods / Variant annotation |
| DRAGEN | Used BaseSpace DRAGEN Germline 3.7.5 for alignment, calling and QC of CPSeq trios. The aligner and variant caller produced gVCFs, and the joint caller combined them with pedigree data to flag potential de novo variants in trio VCFs. | Subjects and methods / WGS |
| GATK | Attributed hg38 alignment and GATK variant calling to the Broad Institute for the cleft-palate cohorts. The paper lists controlled study accessions. | Subjects and methods / WGS |
| g:Profiler | Functional gene-set enrichment. | Subjects and methods / Enrichment analyses and creation of gene sets |

XML SHA-256: `89d54610e6bd493a525acc90eada392bf2a98f090e991e08652c33963f7b38e2`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P209: Multiple-testing corrections in selection scans using identity-by-descent segments

American Journal of Human Genetics · 2025-09-26 · [DOI](https://doi.org/10.1016/j.ajhg.2025.09.004) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12668784/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ibd-ends | Refined called IBD endpoints in TOPMed and UK Biobank, using mismatch probabilities of 0.00015 and 0.0003 after preliminary chromosome 19–22 estimates. Also varied effective population size in a simulation. | Material and methods / Pre-processing genetic data / TOPMed |
| ADMIXTURE | Reused TOPMed ancestry groups defined in prior work by PCA and validated with ADMIXTURE; the cited validation supplies YRI-reference ancestry summaries for the AFR subset. | Material and methods / Pre-processing genetic data / TOPMed |
| Beagle | Separately phased the Indian British and Black British UKBB subsets with Beagle 5.4; other TOPMed and White British datasets reused earlier Beagle 5.2 phasing. | Material and methods / Pre-processing genetic data / UKBB |
| hap-ibd | Detected UK Biobank segments with 1.8 cM seeds, 0.5 cM extensions, 1.8 cM minimum output and a 0.001 minor allele frequency threshold. Combined hap-ibd with endpoint refinement in bottleneck simulations. | Material and methods / Pre-processing genetic data / UKBB |

XML SHA-256: `04c2a90b6f70a8b838619f096ddfd1c8c25ce3187c1dbca3cc16bf5e57dd18cd`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P210: Meta-analysis across six global biobanks identifies recessive coding associations with complex traits and diseases

American Journal of Human Genetics · 2026-05-01 · [DOI](https://doi.org/10.1016/j.ajhg.2026.04.005) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13277689/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BWA | The workflow aligned reads with BWA-MEM to GRCh38DH, or to GRCh37D5 followed by coordinate liftover for BBJ, before harmonized variant analysis. | Methods / Variant calling |
| CADD | Variant deleteriousness annotation. | Methods / Variant annotation |
| GATK | Described BaseRecalibrator, HaplotypeCaller gVCFs, GenomicsDBImport and GenotypeGVCFs in the multi-biobank workflow. SNPs and indels had separate VariantRecalibrator and ApplyVQSR stages. Hail was also used in processing. | Methods / Variant calling |
| Hail | Reports ES/WGS processing using GATK or Hail; the outlined pipeline separately names BWA-MEM alignment, Picard duplicate marking and GATK recalibration, gVCF calling, joint genotyping and VQSR. | Methods / Variant calling |
| LOFTEE | Used LOFTEE v1.04 with VEP105 to classify protein-truncating variants as high- or low-confidence loss-of-function calls before hierarchical variant categorization. | Methods / Variant annotation |
| Picard | Marked duplicate reads with Picard during genome processing before GATK base-quality recalibration and variant calling. | Methods / Variant calling |
| REGENIE | Used SAIGE or REGENIE to test ancestry-stratified recessive gene burdens with age/sex/interactions/PC covariates, RINT quantitative traits and Firth correction below P=0.01 for binary traits. Gene-phenotype tests required at least five bi-allelic carriers; matching additive tests used the same available gene universe. | Methods / Association analysis |
| REVEL | Read REVEL v7 through dbNSFP 4.3 and VEP 105 to classify missense and protein-altering variants. A REVEL score ≥ 0.773 was one route into the damaging category. | Methods / Variant annotation |
| SAIGE | Tested supplied recessive burdens with SAIGE or REGENIE per ancestry/subcohort,and subsequently tested additive burdens for genes with available recessive summaries. | Methods / Association analysis |
| SHAPEIT | Used a Snakemake SHAPEIT5 wrapper for chromosome chunks in G&H, BBJ and BioMe, combining exome and array genotypes with exome variants prioritized at overlaps. Common variants, described as MAF>0.001, formed the scaffold for rare-variant phasing; the UKB expansion used a similar two-stage procedure. Downstream compound-heterozygote analyses retained PP>0.90. | Methods / Statistical phasing and recessive burden calculation |
| Snakemake | Analysis workflow execution. | Methods / Statistical phasing and recessive burden calculation |
| SpliceAI | Variant splice-impact prediction. | Methods / Variant annotation |
| Ensembl VEP | Variant consequence annotation. | Methods / Variant annotation |
| WhatsHap | Read-based haplotype phasing. | Methods / Statistical phasing and recessive burden calculation |

XML SHA-256: `3f6fcfe1b9243e9970791a2f6799682576114a1b5d8f05b9572c6e4b12b9b31b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P211: Disentangling mechanisms behind the pleiotropic effects of proximal 16p11.2 BP4-5 CNVs

American Journal of Human Genetics · 2024-09-26 · [DOI](https://doi.org/10.1016/j.ajhg.2024.08.014) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568757/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PLINK | Genotype QC, association, relatedness, LD or score calculations. | Material and methods / Study material / Software versions |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Material and methods / Study material / Software versions |

XML SHA-256: `32880fd62b705a534f47ad5333c87bed94a1292433f919865023a1be0eda5a64`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P212: Skeletal muscle eQTL meta-analysis implicates genes in the genetic architecture of muscular and cardiometabolic traits

American Journal of Human Genetics · 2025-09-23 · [DOI](https://doi.org/10.1016/j.ajhg.2025.09.003) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| APEX | APEX mapped eQTLs separately in GTEx and FUSION muscle, using eGene counts to select 40 and 20 PEER factors, respectively. It combined the studies and identified distinct signals using fixed-effect stepwise conditional analysis at P ≤ 10⁻⁵. Apex2R supplied isolated signal statistics for multi-signal genes. | Methods / Meta-analyses |
| GCTA-COJO | LD-adjusted conditional or joint GWAS analysis. | Methods / GWAS data for colocalization |
| coloc | Shared-signal colocalization analysis. | Methods / Colocalization with GWAS signals |
| edgeR | Count-based differential expression analysis. | Methods / Study-level eQTL analyses |
| FastQTL | Permutation-based molecular QTL mapping. | Methods / T2D colocalizations across tissues |
| FUSION | Transcriptome-wide association and conditional follow-up. | Results / Skeletal muscle eQTL colocalization with GWAS signals |
| GATK | Computed per-person likelihoods with HaplotypeCaller and joint genotypes with GenotypeGVCFs. Trained and applied distinct SNP and indel VQSR models using specified public resources. | Methods / Study cohorts / FUSION |
| GCTA | Used for LD-based variant selection; genetic association analysis; conditional or joint association analysis. | Methods / GWAS data for colocalization |
| METAL | GWAS meta-analysis. | Methods / eQTL signal characterization |
| PEER | Latent confounder estimation. | Methods / Study-level eQTL analyses |
| PLINK | Used for genotype quality control; LD-based variant selection; genetic association analysis. | Methods / Colocalization with GWAS signals |
| SAMtools | SAMtools performed WGS quality checks before VerifyBamID compared sequencing and array data. | Methods / Study cohorts / FUSION |
| tximport | Used tximport to calculate what the paper calls length-scaled TPM for SGBS RNA-seq, then used median expression across replicates to measure INHBB expression. | Methods / Transcriptional reporter assays |

XML SHA-256: `92008590eafb6a68abea130c2562bd521c2a12802c66d58289643b773eed00aa`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P213: The impact of sex on the immune system explored at the single-cell level

American Journal of Human Genetics · 2026-05-01 · [DOI](https://doi.org/10.1016/j.ajhg.2026.04.003) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13277697/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Azimuth | Reference mapping and cell annotation. | Methods / OneK1K data and cell-type classification |
| Cell Ranger | Reported OneK1K preprocessing with Cell Ranger v2.2.0 for pool demultiplexing and STAR-based mapping to GRCh37/hg19 release84. | Methods / OneK1K data and cell-type classification |
| mashr | Cell-type meta-analysis uses Z scores derived from log2FC, canonical covariances and residual measurement-correlation EM. Untested log2FC is set to0. LFSR<0.05 and original cell-type \|log2FC\|>0.1 are separate gates; Seurat/MAST are upstream steps. | Methods / Sex-differential expression analysis |
| Matrix eQTL | Matrix-based QTL association. | Methods / Sex-specific eQTL and sex-interacting eQTL analysis / Sex-specific eQTL discovery (stratified approach) / Step 2: Filtering |
| Minimac | OneK1K cohort data were imputed through Michigan Imputation Server/Minimac4 with HRC. The study separately imputed chromosome X non-PAR and PAR1/PAR2 segments through that server; Y haplogroup assignment used yhaplo instead of genotype imputation. | Methods / OneK1K data and cell-type classification |
| PEER | Latent confounder estimation. | Methods / Sex-specific eQTL and sex-interacting eQTL analysis / Joint eQTLs |
| sctransform | Used Seurat 4.4 batch processing and SCTransform on OneK1K counts aligned with CellRanger 2.2 to hg19 before Azimuth reference annotation. | Methods / OneK1K data and cell-type classification |
| Seurat | Used for expression normalization; dataset integration. | Methods / OneK1K data and cell-type classification |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / OneK1K data and cell-type classification |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Methods / Sex-chromosome gene-expression analysis |

XML SHA-256: `959d396766e52593b434ed2bdb8b14f926e2213e84c92615dcd3a13e5069d952`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P214: Sensitivity of HiFi long-read genome sequencing for difficult-to-detect pathogenic variants when applied to real-world clinical laboratory samples

American Journal of Human Genetics · 2026-04-27 · [DOI](https://doi.org/10.1016/j.ajhg.2026.04.001) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13277683/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Identified ROH using BCFtools 1.14. Supplementary Table S5 specifies one worker thread and a default allele frequency of 0.4 for DeepVariant calls. It also specifies splitting multiallelics, FASTA normalization and sorting, and lists csq in annotation processing. | Material and methods / HiFi lrGS (HiFi sequencing) |
| Integrative Genomics Viewer (IGV) | Independently reviewed methylation-containing HiFi BAMs in IGV with two scientists,inspecting relevant CpG islands in positive and control samples;the Results also note a mosaic SCN1A deletion visible in IGV despite a missed automatic call. | Material and methods / Detection of imprinting-related methylation signatures using HiFi |
| pbmm2 | PacBio read alignment. | Material and methods / HiFi lrGS (HiFi sequencing) |
| WhatsHap | Read-based haplotype phasing. | Material and methods / HiFi lrGS (HiFi sequencing) |

XML SHA-256: `ef45a614ac3c79fc40bdd8c8b9b72fea4de882a2ad8340dc4c65ad43c94d0e53`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P215: ARID1A-BAF coordinates ZIC2 genomic occupancy for epithelial-to-mesenchymal transition in cranial neural crest specification

American Journal of Human Genetics · 2024-09-02 · [DOI](https://doi.org/10.1016/j.ajhg.2024.07.022) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11480806/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BWA | The authors used the MEM algorithm of the Burrows–Wheeler Alignment tool to align trimmed ChIP-seq and ATAC-seq reads to hg19 before filtering and peak analysis. | Material and methods / ChIP- and ATAC-seq analysis |
| BEDTools | The study names BEDTools in its software lists and explicitly assigns FASTA generation from genomic intervals to it. | Material and methods / RNA-sequencing analysis |
| deepTools | Listed deepTools among statistical-analysis software after Kallisto quantification and DESeq2; the paragraph does not identify a deepTools command or settings. | Material and methods / RNA-sequencing analysis |
| DESeq2 | Used raw gene counts from Kallisto as DESeq2 inputs for control-versus-CSS expression differences, reporting P<0.05 and FDR<5%. TPM values were used separately in violin plots. | Material and methods / RNA-sequencing analysis |
| FastQC | Examined all raw RNA-seq FASTQ files before Trim Galore adapter removal and transcript quantification. | Material and methods / RNA-sequencing analysis |
| FIMO | Quantified transcription-factor motif presence with FIMO on the background of ARID1A-bound regions lost in CSS cells, including the ZIC-family motif in lost enhancers. A separate HOMER de novo motif-enrichment analysis used shuffled input sequences and E < 0.001. | Material and methods / Motif analysis |
| HOMER | Analysed lost ARID1A-bound regions, bound promoters, gained ARID1A regions and relocated ZIC2 regions with HOMER using BEDTools-derived FASTA and shuffled-input background; motif presence in lost regions was subsequently quantified with FIMO. | Material and methods / Motif analysis |
| Integrative Genomics Viewer (IGV) | Visualized ChIP/ATAC peaks in IGV on hg19;the supporting figure descriptions show retained/lost ARID1A peaks and lost/gained ZIC2 binding in the compared cell lines. | Material and methods / ChIP- and ATAC-seq analysis |
| kallisto | Quantified gene-mapping RNA-seq reads with kallisto after Trim Galore/FastQC; estimated count-scale matrices fed DESeq2 and TPMs were used in gene violin plots. | Material and methods / RNA-sequencing analysis |
| MACS | Called ATAC peaks with MACS2 at reported 5% FDR after hg19 BWA-MEM alignment, MAPQ/duplicate filtering and strand-specific Tn5 offsets; visualized peak tracks separately. | Material and methods / ChIP- and ATAC-seq analysis |
| MEME | Attributed transcription-factor motif quantification in lost ARID1A-bound regions to FIMO from MEME Suite. The resulting motif occurrences informed the reported ZIC-family enhancer interpretation. | Material and methods / Motif analysis |
| Trim Galore | Trimmed RNA-seq adapters with Trim Galore before Kallisto quantification. Separate ChIP-seq/ATAC-seq methods also report Trim Galore adapter trimming and FastQC assessment before alignment and assay-specific processing. | Material and methods / RNA-sequencing analysis |

XML SHA-256: `2c2eadf4d1372a82a1c0a402917e9eb2434b4d634407b33cf24117b39a3abd6f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P216: MosCoverY: A method to estimate mosaic loss of Y chromosome from sequencing coverage data

American Journal of Human Genetics · 2025-09-11 · [DOI](https://doi.org/10.1016/j.ajhg.2025.08.016) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696490/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| GCTA-COJO | LD-adjusted conditional or joint GWAS analysis. | Subjects and methods / Genetic validation: GWAS |
| GATK | Used available TCGA WGS segmentation from the cited GATK4 CNV workflow as a comparison. Downsampled UKB exome CRAMs for 4,200 individuals at fractions 0.1, 0.3 and 0.6 with DownsampleSam. | Subjects and methods / Other mLOY estimation methods in TCGA |
| GCTA | Used for LD-based variant selection; genetic association analysis; conditional or joint association analysis. | Subjects and methods / Genetic validation: GWAS |
| Picard | Ran DownsampleSam through GATK 4.4.0.0 on exome CRAMs at three retention fractions. Picard appears in the linked tool documentation. | Subjects and methods / Exome coverage downsampling |
| PLINK 2 | Used for LD-based variant selection. | Subjects and methods / Genetic validation: GWAS |
| REGENIE | Ran REGENIE in two steps: ridge whole-genome predictors on 611713 variants, then association on 9607831 imputed variants with age, ever-smoking, batch, WES release and ten PCs. | Subjects and methods / Genetic validation: GWAS |
| SNPRelate | snpgdsLDpruning generated a set of 149605 SNPs used by PLINK2 for principal components in European-ancestry men. | Subjects and methods / Genetic validation: GWAS |

XML SHA-256: `b4f22a1a3ee0ce4ac55290d2a0ded9d2b62f193e2e5e1363198f2068676a1967`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P217: Substitution of a single non-coding nucleotide upstream of TMEM216 causes non-syndromic retinitis pigmentosa and is associated with reduced TMEM216 expression

American Journal of Human Genetics · 2024-08-26 · [DOI](https://doi.org/10.1016/j.ajhg.2024.07.020) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393691/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| FIMO | Used FIMO from MEME Suite 5.5.4 with JASPAR and HOCOMOCO PWMs to scan supplied sequences and retain motif occurrences at P < 0.001. Compared predicted transcription-factor binding in wild-type and TMEM216 promoter-variant sequence contexts, alongside separate expression and reporter experiments. | Subjects and methods / Impact of TMEM216 c.−69 G>A and G>T variants on transcription factor binding |
| Integrative Genomics Viewer (IGV) | Used IGV read-depth analysis of blood-derived ONT TMEM216 transcripts to assess allele imbalance in a carrier,reporting23,255 versus8,184 reads(74%/26%) at the linked coding SNV. Supporting Results describe inspection of apparent homozygotes and the cDNA-read display. | Results / Skewed allele balance in a c.−69G>T carrier |
| MEME | Used FIMO from MEME Suite 5.5.4 to scan supplied sequences with JASPAR/HOCOMOCO PWMs and retain individual motif matches at P < 0.001 in the TMEM216 promoter-variant analysis. | Subjects and methods / Impact of TMEM216 c.−69 G>A and G>T variants on transcription factor binding |
| minimap2 | Mapped 800-1,800-bp ONT TMEM216 transcript reads to GRCh38 with minimap2 2.22 after Porechop/NanoFilt filtering, then inspected alleles in IGV. | Subjects and methods / Sequencing of TMEM216 transcript from blood samples of individuals with TMEM216 c.−69G>T |
| SAMtools | SAMtools generated BAM files from minimap2 alignments for visualization in IGV. | Subjects and methods / Sequencing of TMEM216 transcript from blood samples of individuals with TMEM216 c.−69G>T |

XML SHA-256: `9860f0d9499a3fd0e9a4fabda90c1a207535b40ba08dd29e5873f3809dbddeab`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P218: Bi-allelic deleterious variants in SNAPIN, which encodes a retrograde dynein adaptor, cause a prenatal-onset neurodevelopmental disorder

American Journal of Human Genetics · 2025-09-09 · [DOI](https://doi.org/10.1016/j.ajhg.2025.08.015) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12500174/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | Figure 1 identifies a helical SNAPIN structure generated with AlphaFold and displays model confidence by residue. | Figure 1 caption |
| Integrative Genomics Viewer (IGV) | Visualized fibroblast RNA-seq alignments in IGV after STAR alignment to GRCh38/hg38 and aggregation into a Picard BAM file,including cultures with and without cycloheximide treatment. | Material and methods / RNA sequencing of human fibroblasts (family B) |
| Picard | Described demultiplexed RNA-seq data aggregated into one Picard BAM per sample before visualization. | Material and methods / RNA sequencing of human fibroblasts (family B) |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Material and methods / RNA sequencing of human fibroblasts (family B) |

XML SHA-256: `64d88796d3092074bbe981603650af6fe01a645bbd7dadd282c7e13b8600aeb2`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P219: Genetic effects on the skin methylome in healthy older twins

American Journal of Human Genetics · 2024-08-12 · [DOI](https://doi.org/10.1016/j.ajhg.2024.07.010) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393713/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BEDTools | BEDTools helped define CpG islands, shores, shelves and open seas and annotate genic features. TF binding BED files were merged across samples before LOLA enrichment. | Material and methods / Genomic and functional enrichment of meQTL-CpG pairs |
| GCTA-COJO | LD-adjusted conditional or joint GWAS analysis. | Material and methods / Identification of skin meQTLs |
| coloc | Shared-signal colocalization analysis. | Material and methods / Sharing of skin meQTLs and skin eQTLs |
| Eagle | Used Eagle 2.3 phased genotypes within Michigan Imputation Server imputation with HRC r1.1 2016 and the European population setting. | Material and methods / Genotypes |
| GCTA | Used for genetic association analysis; conditional or joint association analysis. | Material and methods / Identification of skin meQTLs |
| Matrix eQTL | Matrix-based QTL association. | Material and methods / Identification of skin meQTLs |
| PEER | Latent confounder estimation. | Material and methods / Identification of local skin eQTLs |
| QTLtools | Molecular QTL mapping and QC. | Material and methods / Skin gene expression profiles |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Material and methods / Skin gene expression profiles |
| SuSiE | Bayesian fine-mapping and credible sets. | Material and methods / Sharing of skin meQTLs and skin eQTLs |
| GENESIS | Twenty genetic principal components from common HapMap3 SNPs after exclusion of long-range LD regions; used in ancestry-outlier assessment. | Material and methods / Identification of skin meQTLs |

XML SHA-256: `e4fadb062adf4cc95728affb2ee19c5e59af94b50cce138a693a6dbb5f073112`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P220: Combining evidence from human genetic and functional screens to identify pathways altering obesity and fat distribution

American Journal of Human Genetics · 2025-09-04 · [DOI](https://doi.org/10.1016/j.ajhg.2025.08.013) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696503/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Separated variants by transcript using +split-vep. Selected protein-coding MANE Select transcripts, falling back to the GENCODE 39 canonical transcript for genes lacking MANE Select. | Material and methods / Variant consequence annotation |
| CADD | Variant deleteriousness annotation. | Material and methods / Variant consequence annotation |
| DESeq2 | Used DESeq2 1.42.0 to normalize RSEM transcript counts in adipose cells. In CRISPR adipocyte RNA-seq, removed raw counts below 10 and compared with the Cas9 empty baseline. A separate pathway analysis used regularized-log-transformed counts for GSEA. | Material and methods / Wet lab methods / RNA-seq of human white adipose tissue cells |
| FINEMAP | Ran FINEMAP 1.4 shotgun stochastic search with a cap of 10 causal variants per common-variant locus. The UKB researchers used LDstore 2.0 to estimate LD in the participants for each trait. Their BMRC script selects a single master-file dataset per array task. | Material and methods / Common-variant association testing in imputed data / Fine-mapping |
| GATK | Accessed gnomAD VCFs containing previously GATK-called genotypes for 454,671 participants and applied sample and variant QC. | Material and methods / ES data QC / ES data QC summary |
| GSEA | Ranked gene-set enrichment. | Material and methods / Wet lab methods / Pathway enrichment in CRISPR RNA-seq data |
| Hail | Ran Hail sample_qc() for UKB exome sample QC, applying median-plus-or-minus-four-MAD exclusions within ancestry super-populations and separately by ES tranche. Separately obtained previously calculated Genebass gene-association summaries in Hail MatrixTable format. | Material and methods / ES data QC / Variant and sample-level QC |
| Revvity Harmony | Revvity Harmony 4.9 on the Opera Phenix high-content platform quantified fluorescence intensity in adipocyte images for the obesity study. | Material and methods / Wet lab methods / Lipid staining with BODIPY |
| LDSC | Used for cross-trait genetic correlation. | Material and methods / Genetic correlation estimates |
| LDstore | LDstore 2.0 calculated a separate LD matrix using the individuals included in each trait’s GWAS. FINEMAP 1.4 then performed shotgun stochastic search with up to ten causal SNPs per locus. | Material and methods / Common-variant association testing in imputed data / Fine-mapping |
| LOFTEE | Used LOFTEE v1.04 GRCh38 with VEP105 for exome loss-of-function confidence before defining gene-testing categories, using MANE Select protein-coding transcripts and GENCODE v39 canonical fallback. | Material and methods / Variant consequence annotation |
| PLINK | Used for LD-based variant selection. | Material and methods / Genetic association testing |
| PoPS | Effector-gene prioritization using polygenic features. | Material and methods / Common-variant gene prioritization scores |
| REVEL | Annotated exome variants with VEP 105 and dbNSFP 4.3. For eligible protein-altering variants, REVEL ≥ 0.773 or CADD ≥ 28.1 contributed to the damaging category. | Material and methods / Variant consequence annotation |
| RSEM | Estimated transcript quantities using RSEM 1.3.2 after STAR 2.7.10b alignment of paired-end human adipocyte RNA-seq. | Material and methods / Wet lab methods / RNA-seq of human white adipose tissue cells |
| SAIGE | Ran SAIGE common-variant association with1.1.6.3 and exome variant/gene tests with container1.1.9,using sparse-GRM null models,categorical variance ratios and quantitative inverse-normal transformation. | Material and methods / Genetic association testing |
| SKAT-O | Adaptive burden/kernel rare-variant testing. | Material and methods / Rare-variant and gene-level testing in ES data / Obesity and fat distribution trait-gene-level association tests |
| SpliceAI | Variant splice-impact prediction. | Material and methods / Variant consequence annotation |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Material and methods / Wet lab methods / RNA-seq of human white adipose tissue cells |
| Ensembl VEP | Variant consequence annotation. | Material and methods / Variant consequence annotation |

XML SHA-256: `d8be6d2b664a13ccf501559a92f41fc70280248d93b67c5872cd6d70a7d767f3`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P221: Multi-ancestry transcriptome prediction with functionally informed variants in TOPMed MESA improves performance of transcriptome-wide association studies

American Journal of Human Genetics · 2026-04-01 · [DOI](https://doi.org/10.1016/j.ajhg.2026.03.008) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13078710/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ACAT | Cauchy aggregation of association evidence. | Material and methods / Omnibus approach of FIV-based methods |
| MetaXcan | Predicted expression association. | Material and methods / TWAS |
| PEER | Latent confounder estimation. | Material and methods / Prediction accuracy validation analysis / JHS |
| PrediXcan | Genetically predicted expression association. | Material and methods / TWAS |
| PUMICE | Ran PUMICE with default settings using epigenomic annotations to distinguish essential/nonessential predictors and3D-genome regions to define cis-regulatory candidate sets for transcriptome prediction. | Material and methods / Transcriptome prediction methods / PUMICE |
| SuSiE | Bayesian fine-mapping and credible sets. | Material and methods / Transcriptome prediction methods / EN-FM |
| UCSC liftOver | Mapped hg19 epigenomic tracks and3D-genome regulatory regions to hg38 to align functional annotations with TOPMed MESA genotypes for PUMICE prediction. | Material and methods / Transcriptome prediction methods / PUMICE |

XML SHA-256: `927bc7bc410e96e1682ea57155b66dc3b7e436caeedabc7e9819a6e254d8bdda`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P222: Rare variants in PRKCI cause Van der Woude syndrome and other features of peridermopathy

American Journal of Human Genetics · 2025-09-02 · [DOI](https://doi.org/10.1016/j.ajhg.2025.08.008) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12510259/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaMissense | Used AlphaMissense, SIFT and PolyPhen-2 to assess rare protein-altering variants. Figure 1B groups variants by how many of the three tools predicted a deleterious effect. | Material and methods / Sample preparation and whole-genome sequencing / Variant filtering and annotation |
| ANNOVAR | Annotated variants with ANNOVAR, retained rare protein-altering variants and removed synonymous variants in the orofacial-cleft analysis. | Material and methods / Sample preparation and whole-genome sequencing / Variant filtering and annotation |
| DRAGEN | Used BaseSpace DRAGEN Germline 3.7.5 for alignment, calling and QC, reporting single-sample VCFs. For de novo analysis the authors separately joint-called gVCFs with trio pedigrees to generate candidate tags. | Material and methods / Sample preparation and whole-genome sequencing / VWS and CPSeq cohorts |
| GATK | Attributed hg38 sequencing analysis and GATK variant calling to the Broad Institute, referring to a separate publication for harmonization details. | Material and methods / Sample preparation and whole-genome sequencing / GMKF |
| PolyPhen-2 | Used PolyPhen-2, SIFT and AlphaMissense to assess rare protein-altering PRKCI variants. Figure 1B colored variants by the number of predictors calling them damaging, from zero to three. | Material and methods / Sample preparation and whole-genome sequencing / Variant filtering and annotation |
| PyMOL | Modelled PRKCI variants from PDB1ZRZ with a backbone-independent rotamer in PyMOL and measured them with the Wizard Measurement tool. | Material and methods / Protein 3D structure modeling |
| SIFT | Used SIFT, PolyPhen-2 and AlphaMissense to assess rare protein-altering PRKCI variants. Figure 1B colored variants by the number of predictors calling them damaging, from zero to three. | Material and methods / Sample preparation and whole-genome sequencing / Variant filtering and annotation |

XML SHA-256: `61ee16460af7c0e99cc2cb7c0a5c008929f32efa3863efb62d910f55bf8e648f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P223: RNA variant assessment using transactivation and transdifferentiation

American Journal of Human Genetics · 2024-07-30 · [DOI](https://doi.org/10.1016/j.ajhg.2024.06.018) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339655/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Ballgown | Transcript expression analysis with assembled RNA transcripts. | Subjects, material, and methods / Short-read RNA-seq |
| BEDTools | The authors intersected ATAC peaks with regions within 2 kb of promoters and ran multicov to count alignments in promoter peaks. | Subjects, material, and methods / Assay for transposase-accessible chromatin with high-throughput sequencing (ATAC-seq) |
| biomaRt | Assigned Ensembl identifiers to gene symbols with biomaRt for short-read RNA-seq differential-expression analysis using edgeR. | Subjects, material, and methods / Short-read RNA-seq |
| Bowtie 2 | Aligned trimmed reads to hg38 with GNU parallel before mitochondrial and exclusion-list filtering, duplicate removal and peak calling. | Subjects, material, and methods / Assay for transposase-accessible chromatin with high-throughput sequencing (ATAC-seq) |
| Cell Ranger | Processed targeted scRNA-seq and guide-RNA sequencing files with cellranger v7.1.0 before integrating their count matrices in Seurat. | Subjects, material, and methods / scRNA-seq |
| edgeR | Count-based differential expression analysis. | Subjects, material, and methods / Short-read RNA-seq |
| fastp | Applied fastp standard adapter/quality trimming to ATAC-seq reads before Bowtie2 mapping and subsequent read/peak/promoter processing. | Subjects, material, and methods / Assay for transposase-accessible chromatin with high-throughput sequencing (ATAC-seq) |
| featureCounts | Used Rsubread/seqinr featureCounts and juncCounts with custom GENCODE transcript annotations to extract splice-junction read counts. | Subjects, material, and methods / Short-read RNA-seq |
| Guppy | Basecalled human amplicons in super-accuracy mode using Guppy 7.1.4 inside MinKNOW 23.07.12. Spliced alignment to GRCh38 and read visualization followed separately. | Subjects, material, and methods / Oxford nanopore amplicon sequencing |
| HISAT2 | Used the HISAT2/StringTie/Ballgown short-read RNA-seq workflow to map paired 150-bp reads to GRCh38/hg38. | Subjects, material, and methods / Short-read RNA-seq |
| Integrative Genomics Viewer (IGV) | Visualized GRCh38-mapped Oxford Nanopore amplicon reads in IGV;the supporting data-analysis paragraph also reports genome visualization with IGV and UCSC Genome Browser. | Subjects, material, and methods / Oxford nanopore amplicon sequencing |
| MACS | Called MACS2 ATAC peaks after hg38 mapping, mitochondrial/exclusion-list removal and SAMtools markdup using no model, extension 150, shift -75, human genome shortcut and keep-all duplicates; intersected promoter windows and normalized promoter counts. | Subjects, material, and methods / Assay for transposase-accessible chromatin with high-throughput sequencing (ATAC-seq) |
| MAJIQ-CAT | The authors used the MAJIQ-CAT portal to compare splicing of 2,484 expressed neurological genes in clinically accessible and clinically relevant tissues. | Subjects, material, and methods / Data resources and analysis |
| Rsubread | Used Rsubread featureCounts with junction-count reporting and custom GENCODE transcript annotations to extract junction reads; seqinr supplied a separate biological-sequence role. | Subjects, material, and methods / Short-read RNA-seq |
| Salmon | Used Salmon to generate read-count estimates from short-read RNA-seq in a workflow that also used HISAT2, StringTie and Ballgown. Performed differential expression with edgeR and gene-symbol assignment with biomaRt. | Subjects, material, and methods / Short-read RNA-seq |
| SAMtools | SAMtools markdup identified and removed duplicates before MACS2 peak calling. | Subjects, material, and methods / Assay for transposase-accessible chromatin with high-throughput sequencing (ATAC-seq) |
| seqinr | Used seqinr for biological sequence retrieval/analysis in a custom Rsubread junction-read extraction workflow. | Subjects, material, and methods / Short-read RNA-seq |
| Seurat | Used for dataset integration. | Subjects, material, and methods / scRNA-seq |
| StringTie | Included StringTie in an unspecified HISAT2/StringTie/Ballgown short-read RNA-seq workflow on GRCh38/hg38 iNeuron data. | Subjects, material, and methods / Short-read RNA-seq |

XML SHA-256: `12a39771e280e2ac90433d9881faae4b4b3d11bde9e35070997f405b2409a342`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P224: A semi-empirical Bayes approach for calibrating weak instrumental bias in sex-specific Mendelian randomization studies

American Journal of Human Genetics · 2025-09-01 · [DOI](https://doi.org/10.1016/j.ajhg.2025.07.015) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12416758/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| KING | Estimated kinship using KING v.2.0 and removed related individuals at coefficients>=0.0884 before sex-specific sleep GWAS, including relatives across the sex strata. | Appendix A / Sex-specific sleep GWASs in MVP |
| MR-PRESSO | MR pleiotropy/outlier sensitivity. | Results / Results from secondary analyses |
| PLINK 2 | Performed separate sex-stratum MVP GWASs for four sleep phenotypes using PLINK v.2.00a3LM. Analyses adjusted for age and ten PCs; each trait had models with and without BMI, with linear and squared BMI terms in the adjusted model. | Appendix A / Sex-specific sleep GWASs in MVP |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Appendix A / MVMR analysis |

XML SHA-256: `d4736392299f52787aaccdcc55081d1632f433b08e3468c73e9b4b647c9a5535`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P225: Cell-type-specific effects of autism-associated 15q duplication syndrome in the human brain

American Journal of Human Genetics · 2024-07-29 · [DOI](https://doi.org/10.1016/j.ajhg.2024.07.002) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339625/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Bionano Access | The authors reviewed optical-map results in Bionano Access 1.6.1, applied masks for difficult GRCh38 regions, filtered calls by prevalence in healthy controls and event-type confidence, then curated the remaining events. | Supplemental methods / Optical mapping, Document S1, physical PDF page 15 |
| Bionano Solve | Bionano Solve 3.6.1 analyzed optical maps from human postmortem brain. The rare-variant pipeline aligned molecules to GRCh38 and realigned consensus maps. A separate de novo assembly used downsampled molecules to build haplotype maps. Reference coverage supported copy-number assessment in both workflows. | Supplemental methods / Optical mapping, Document S1, physical PDF page 15 |
| infercnvNGCHM | The authors used the infercnvNGCHM 0.1.1 R adapter with NGCHM to generate interactive heat-map files from inferCNV data. | Material and methods / Bioinformatics analysis |
| NGCHM | The authors used NGCHM 0.13.0 alongside the infercnvNGCHM adapter to produce clustered heat-map files and inspected the data in the NGCHM interactive viewer. The reported version belongs to the R package. The viewer version is unspecified. | Material and methods / Bioinformatics analysis |
| Cell Ranger | Reported Cell Ranger v6.1.1 in the snRNA-seq processing workflow against GRCh38-2020-A, and separately used CellRanger ARC v2.0.0 for multiome mapping to a reference labelled CRCh38-2020-A-2.0.0. | Material and methods / Bioinformatics analysis |
| chromVAR | Computed per-cell motif activities with chromVAR, reported as1.5.0, within a multiome workflow that separately used Signac1.9.0 motif annotation/differential analysis and genomic visualization. | Material and methods / Bioinformatics analysis |
| clusterProfiler | Performed GO enrichment after per-cluster single-nucleus differential-expression analysis and treated pathways with BH-adjusted P below 0.05 as enriched. | Material and methods / Bioinformatics analysis |
| Harmony | Following Signac preprocessing, Harmony integrated multiome samples before annotation and subsequent accessibility analyses. | Material and methods / Bioinformatics analysis |
| inferCNV | The authors applied inferCNV 1.14.2 to single-nucleus RNA expression. They report more high-dosage six-state HMM calls in dup15q than in non-dup15q ASD nuclei (chi-square P < 0.001). Supplementary Fig. S5A shows a distinct comparison of relative expression in controls and dup15q. The caption places controls above the grey divider and dup15q below it. | Material and methods / Bioinformatics analysis |
| scCODA | The authors used scCODA's Bayesian hierarchical model to test differences in relative cell-type abundance in human postmortem brain single-nucleus data. Separate Seurat and clusterProfiler analyses addressed expression and enrichment. | Material and methods / Bioinformatics analysis |
| scds | The authors used SoupX for ambient RNA and scds during per-sample doublet filtering. They also filtered extreme library sizes and feature counts and nuclei with more than 10% mitochondrial reads. | Material and methods / Bioinformatics analysis |
| SCENIC | Single-cell regulatory network inference. | Material and methods / Bioinformatics analysis |
| Seurat | Used for cell clustering. | Material and methods / Bioinformatics analysis |
| Signac | Used Signac 1.9 for multiome preprocessing/QC, AddMotifs annotation, reported motif overrepresentation through FindMarkers, and CoveragePlot visualization of accessibility with gene annotations. Used chromVAR 1.5 separately. | Material and methods / Bioinformatics analysis |
| SoupX | Removed ambient RNA with SoupX during sample-wise single-cell preprocessing. | Material and methods / Bioinformatics analysis |

XML SHA-256: `f4c7cb7cfd0297a8b747f96b56b034512cdcfc8203327f8da0cf4653c2f3c347`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P226: Pathogenic variants in TMEM184B cause a neurodevelopmental syndrome associated with alteration of metabolic signaling

American Journal of Human Genetics · 2025-08-29 · [DOI](https://doi.org/10.1016/j.ajhg.2025.08.004) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12440709/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | The study used AlphaFold with MMseqs2 for the native protein and five variants. It assessed pLDDT and predicted aligned error, examined Ramachandran plots, and visualized the model overlays in PyMOL. | Subjects, material, and methods / Structure prediction |
| AlphaMissense | Compared AlphaMissense predictions across missense variants on transcript NM_012264.5. Three coding variants had scores above 0.8 and two fell in an intermediate range. | Subjects, material, and methods / Genome sequencing and analysis |
| CADD | Variant deleteriousness annotation. | Subjects, material, and methods / Genome sequencing and analysis |
| DESeq2 | Reported Salmon TPM quantification followed by differential expression with DESeq2 through Galaxy. | Subjects, material, and methods / RNA and transcriptomic analysis |
| FastQC | Inspected raw iPSC RNA-seq reads before adapter trimming and transcript abundance estimation. | Subjects, material, and methods / RNA and transcriptomic analysis |
| PyMOL | Created native/variant TMEM184B structure visualizations and overlays using PyMOL v2.6. | Subjects, material, and methods / Structure prediction |
| REVEL | Scored missense changes on NM_012264.5. Two of five coding variants had REVEL scores above 0.77 and three were between 0.3 and 0.63. | Subjects, material, and methods / Genome sequencing and analysis |
| Salmon | After FastQC and Trimmomatic 0.39, mapped trimmed RNA-seq reads to a human v38 transcriptome index with Salmon 1.8.0 for transcriptomic analysis of TMEM184B. | Subjects, material, and methods / RNA and transcriptomic analysis |
| Trimmomatic | Removed adapters with Trimmomatic0.39 after FastQC, then quantified against a human v38 transcriptome using Salmon1.8.0. The source describes TPM-form transcript counts analyzed with DESeq2 in Galaxy. | Subjects, material, and methods / RNA and transcriptomic analysis |

XML SHA-256: `917b552cde86031ade53ca222a1a96b494ecbf0a2fee979cb0bb83bea2c43377`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P227: Misexpression of inactive genes in whole blood is associated with nearby rare structural variants

American Journal of Human Genetics · 2024-07-24 · [DOI](https://doi.org/10.1016/j.ajhg.2024.06.017) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339615/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AnnotationHub | Used AnnotationHub2.18.0 with tximport1.14.2,BiocFileCache and BiocGenerics to obtain transcript- or gene-level count matrices after Salmon1.1.0 quantification. | Subjects and methods / Salmon transcript quantification |
| BEDTools | The authors measured both read count and the fraction of bases covered between a gene and an SV breakpoint, with strand matching and split BAM entries. | Subjects and methods / Selection and characterization of transcriptional readthrough candidate SVs |
| BiocFileCache | Listed BiocFileCache1.10.2 among the R packages applied with tximport to obtain count matrices from Salmon1.1.0 quantifications. | Subjects and methods / Salmon transcript quantification |
| BiocGenerics | Listed BiocGenerics0.32.0 among supporting R packages applied with tximport,AnnotationHub and BiocFileCache for transcript/gene count matrices. | Subjects and methods / Salmon transcript quantification |
| BWA | BWA MEM aligned paired-end whole-genome reads to GRCh38 with decoy sequences (HS38DH) before GATK variant calling. | Subjects and methods / WGS |
| CADD | Variant deleteriousness annotation. | Subjects and methods / SV properties |
| FastQC | Assessed sequencing quality in the whole-blood RNA-seq workflow that aligned reads with two-pass STAR. | Subjects and methods / RNA-seq alignment |
| featureCounts | Counted exonic reads at gene level with featureCounts 2.0.0. The study reports 60,617 genes and 4,778 samples and used assigned read depth during sample QC. | Subjects and methods / RNA-seq alignment |
| GATK | Called variants against HS38DH with GATK 4.0.10.1 and used variant quality score recalibration to identify likely false positives before sample and variant QC. | Subjects and methods / WGS |
| g:Profiler | Functional gene-set enrichment. | Subjects and methods / Gene-level features |
| Nextflow | Used the linked rna_seq_interval_5591 Nextflow workflow for RNA-seq QC, STAR and Salmon alignment. Describes FastQC0.11.8, STAR2.7.3a with GRCh38/Ensembl97 and sjdbOverhang75, pooled-junction two-pass alignment and featureCounts2.0.0 exon read counts. | Subjects and methods / RNA-seq alignment |
| QTLtools | Molecular QTL mapping and QC. | Subjects and methods / Quality control of RNA-seq samples |
| Salmon | Built a GRCh38 cDNA Salmon 1.1.0 index and generated transcript-level RNA-seq quantifications, then obtained transcript/gene matrices with tximport 1.14.2 and annotation/cache packages. The captured linked rna_seq_interval_5591 Salmon module specifies paired ISR reads, sequence/GC/position bias corrections, --useVBOpt and 100 bootstraps. Examined ROPN1B transcript-specific misexpression in inversion carriers. | Subjects and methods / Salmon transcript quantification |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Subjects and methods / RNA-seq alignment |
| tximport | Used tximport1.14.2 with AnnotationHub,BiocFileCache and BiocGenerics to obtain transcript- and gene-level count matrices from Salmon1.1.0 GRCh38-cDNA quantifications. | Subjects and methods / Salmon transcript quantification |
| Ensembl VEP | Variant consequence annotation. | Subjects and methods / Genetic variant enrichment calculations |

XML SHA-256: `13a02fb8730969fc33caee388001ecaad9df350a92c96439ca7db88ca49636f8`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P228: Molecular and developmental deficits in Smith-Magenis syndrome human stem cell-derived cortical neural models

American Journal of Human Genetics · 2025-08-28 · [DOI](https://doi.org/10.1016/j.ajhg.2025.07.020) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696504/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| featureCounts | Summarized uniquely mapped exonic reads to gene_id with Subread featureCounts 1.5.2. The released report describes strand-aware counting for strand-specific libraries. Eight deposited single-sample hit tables can be compared with the combined raw counts and two DESeq2 input matrices. | Material and methods / Bulk RNA-seq and RT-qPCR |
| Harmony | After SCTransform normalization, the authors integrated individual samples with the HarmonyIntegration method. The first 15 PCs were used for UMAP. | Material and methods / snRNA-seq and data analysis |
| bcl2fastq | Converted NovaSeq BCL data to FASTQ and demultiplexed paired-end RNA-seq with bcl2fastq 2.20, allowing one index mismatch. | Material and methods / Bulk RNA-seq and RT-qPCR |
| Bowtie 2 | HiC-Pro 3.1.0 mapped human replicates with very-sensitive end-to-end alignment, a 30-base seed, linear minimum score L,-0.6,-0.2 and reordered output. | Material and methods / Hi-C and data analysis |
| Cell Ranger | Used Cell Ranger count to align droplet reads to human GRCh38 and quantify annotated-gene transcripts per cell; its outputs also supplied later velocity counting. | Material and methods / snRNA-seq and data analysis |
| cooltools | Chromosome conformation analysis. | Material and methods / Hi-C and data analysis |
| DESeq2 | Used DESeq2 Wald testing with adjusted P<0.1 and removed Y-chromosome genes downstream. A separate comparison collapsed technical replicates with collapseReplicates and described a one-sided Wald test for SMS downregulation versus control. | Material and methods / Bulk RNA-seq and RT-qPCR |
| edgeR | Count-based differential expression analysis. | Material and methods / Hi-C and data analysis |
| Enrichr | Gene-set enrichment. | Material and methods / snRNA-seq and data analysis |
| fgsea | Ran fgsea on genes preranked by t statistics from batch-adjusted pseudobulk limma analyses. | Material and methods / snRNA-seq and data analysis |
| g:Profiler | Functional gene-set enrichment. | Material and methods / Bulk RNA-seq and RT-qPCR |
| HiC-Pro | Hi-C read processing. | Material and methods / Hi-C and data analysis |
| limma | Linear modelling and empirical-Bayes differential analysis. | Material and methods / snRNA-seq and data analysis |
| nf-core | Reusable sequencing analysis pipelines. | Material and methods / Hi-C and data analysis |
| sccomp | Used sccomp to compare cell composition after single-cell preprocessing and annotation. | Material and methods / snRNA-seq and data analysis |
| scDblFinder | Single-cell doublet detection. | Material and methods / snRNA-seq and data analysis |
| sctransform | Applied SCTransform and HarmonyIntegration after scDblFinder doublet handling, followed by 15-PC analysis, clustering and marker testing. | Material and methods / snRNA-seq and data analysis |
| scVelo | RNA velocity analysis. | Material and methods / snRNA-seq and data analysis |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Material and methods / snRNA-seq and data analysis |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Material and methods / Bulk RNA-seq and RT-qPCR |
| Subread suite | Summarized uniquely mapped exonic reads to gene_id with Subread featureCounts 1.5.2. The released report describes strand-aware counting for strand-specific libraries. Eight deposited single-sample hit tables can be compared with the combined raw counts and two DESeq2 input matrices. | Material and methods / Bulk RNA-seq and RT-qPCR |
| UMAP | Produced an exploratory low-dimensional representation of the measured profiles. | Material and methods / snRNA-seq and data analysis |
| velocyto | Spliced/unspliced counting and RNA velocity. | Material and methods / snRNA-seq and data analysis |

XML SHA-256: `c548343d1317fbd6fcf857ffcd429bb3b2cc4bdc89d0f77206c0589eb4c35ee2`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P229: Adaptive admixture at ACKR1, the Duffy blood group locus, may have shaped Plasmodium vivax prevalence in Oman

American Journal of Human Genetics · 2026-03-24 · [DOI](https://doi.org/10.1016/j.ajhg.2026.02.023) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13078719/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ADMIXTURE | Ran ADMIXTURE 1.3.0 for K=4..11 with 10-fold CV and 100 bootstrap replicates after reference merging, complete-genotype filtering and LD pruning. CV favored K=8, with K=5 having similar error; component outputs also supplied downstream summary statistics for ABC. | Subjects and methods / Global ancestry inference and principal-component analysis |
| BCFtools | Matched Omani genotypes with 1000 Genomes Phase 3 variants by position and allele using BCFtools and PLINK. A separate reference merge preceded global-ancestry inference. | Subjects and methods / Global ancestry inference and principal-component analysis |
| BEDTools | Genomecov provided coverage after removing unmapped, duplicate, nonprimary and low-MAPQ alignments. The study compared chromosomes 7 and X for a sex check. | Subjects and methods / Read mapping and variant calling |
| BWA | BWA-MEM aligned raw reads to the specified GRCh38 no-alt analysis set. Coverage and variant calling used separately filtered and merged alignments. | Subjects and methods / Read mapping and variant calling |
| Eagle | Phased Omani genotypes with Eagle 2.4.1 and a GRCh38 genetic map before RFMix2 local-ancestry inference. | Subjects and methods / Local ancestry inference with RFMix v.2 |
| GATK | The methods name Sentieon as the actual caller implementing GATK best practices on Omani genomes. The results describe the workflow more broadly as GATK. | Subjects and methods / Read mapping and variant calling |
| PLINK 2 | Used for genetic principal components. | Subjects and methods / Global ancestry inference and principal-component analysis |
| RFMix | Local ancestry inference. | Subjects and methods / Local ancestry inference with RFMix v.2 |
| SAMtools | The authors removed PCR duplicates and combined lane-level BAM files into one file per individual after adding read groups. | Subjects and methods / Read mapping and variant calling |
| smartpca | Genetic ancestry principal components. | Subjects and methods / Global ancestry inference and principal-component analysis |

XML SHA-256: `9fd25a19989d361f91180bd6a64ce9e9c9506acabca080bef5ba1db23eb1877b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P230: De novo missense variants in HDAC3 leading to epigenetic machinery dysfunction are associated with a variable neurodevelopmental disorder

American Journal of Human Genetics · 2024-07-23 · [DOI](https://doi.org/10.1016/j.ajhg.2024.06.015) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Exome Germline Single Sample | Single-sample exome preprocessing and germline gVCF workflow. | Subjects and methods / Sequencing analysis |
| MaxQuant | Mass-spectrometry proteomic identification and quantification. | Subjects and methods / Mass-spectrometry (MS) analysis |
| PyMOL | Adjusted and visualized the PDB4A69 NCoR2 DAD-domain/HDAC3 structure in PyMOL v2.5.5. | Subjects and methods / Protein modeling |

XML SHA-256: `01e3a3b8b419e5da5cddad02253ade46a72fc64d9a083ced768aa0fc02c9986c`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P231: Genome-wide detection of human 5′ UTR variants that impact protein translation

American Journal of Human Genetics · 2026-03-24 · [DOI](https://doi.org/10.1016/j.ajhg.2026.02.020) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087467/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| CADD | Variant deleteriousness annotation. | Material and methods / 5ULTRA score training and test datasets |
| SpliceAI | Variant splice-impact prediction. | Material and methods / 5ULTRA development and annotation |
| Ensembl VEP | Variant consequence annotation. | Material and methods / 5ULTRA score training and test datasets |

XML SHA-256: `8b616234e1c89b18dea50c509bd64f903979330d006912b1374914b7a41f5146`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P232: Functional characterization of 2,832 JAG1 variants supports reclassification for Alagille syndrome and improves guidance for clinical variant interpretation

American Journal of Human Genetics · 2024-07-22 · [DOI](https://doi.org/10.1016/j.ajhg.2024.06.011) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339624/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ColabFold | The authors specify ColabFold v1.5.5 with MMseqs2 for AlphaFold2 modeling involving JAG1 and for predicted template modeling scores. | Material and methods / Structural modeling |
| LOVD | Used LOVD to supplement JAG1 control variants with two benign or likely benign and six pathogenic or likely pathogenic entries. | Material and methods / Curation of benign and pathogenic JAG1 variant control set |
| AlphaFold | The authors used ColabFold 1.5.5 for JAG1 modeling, compared variant pTM scores, and reported pTM and interface pTM for a JAG1–NOTCH2 complex. They aligned a modeled complex to the deposited 5UK5 structure in PyMOL. | Material and methods / Structural modeling |
| AlphaMissense | Downloaded JAG1 AlphaMissense scores and compared them with measured membrane expression. The analysis included 435 missense variants with abnormal or likely abnormal expression and 2,194 missense variants overall. | Material and methods / AlphaMissense and CADD analysis |
| CADD | Variant deleteriousness annotation. | Material and methods / Bioinformatic analysis |
| GATK | Used DepthOfCoverage for per-position read depth and allele counts in JAG1 exons 1–7 before variant annotation and downstream abundance filtering. | Material and methods / Bioinformatic analysis |
| pbmm2 | PacBio read alignment. | Material and methods / Bioinformatic analysis |
| PyMOL | Generated structural figures using PyMOL v2.5.4 for the human JAG1/NOTCH2 modelling analysis. | Material and methods / Structural modeling |
| SpliceAI | Variant splice-impact prediction. | Material and methods / Curation of benign and pathogenic JAG1 variant control set |
| Ensembl VEP | Variant consequence annotation. | Material and methods / Bioinformatic analysis |

XML SHA-256: `b93bbcabe1199d22864bdf378570a032a491d755a97060012d67dd98791c8ef7`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P233: Single-cell analysis of human fibrous dysplasia bone reveals a fibrotic transcriptome and GNAS variants in endothelial, perivascular, and stromal cells

American Journal of Human Genetics · 2025-08-22 · [DOI](https://doi.org/10.1016/j.ajhg.2025.07.018) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461018/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Cell Ranger | Processed scRNA-seq files with Cell Ranger v3.1.0 to generate expression matrices, and also ran Cell Ranger on targeted GNAS sequencing files before barcode intersection and genotype assignment. | Methods / scRNA-seq data analysis |
| Harmony | Harmony corrected PCA embeddings for dataset of origin. The authors used the leading ten Harmony dimensions for downstream cell clustering. | Methods / scRNA-seq data analysis |
| Monocle | Converted Seurat objects to cell_data_set objects through a wrapper and inferred Monocle 3 stromal trajectories after condition-specific FD/WT subsetting and reclustering. | Methods / scRNA-seq data analysis |
| Seurat | Single-cell QC, normalization, integration, clustering or annotation. | Methods / scRNA-seq data analysis |
| SingleR | Reference-based cell annotation. | Methods / scRNA-seq data analysis |
| SoupX | Removed ambient RNA from Cell Ranger count matrices with SoupX1.6.2 before Seurat preprocessing. | Methods / scRNA-seq data analysis |

XML SHA-256: `bbb6dfe0c3463e42e5fec1b8f58ca3b48fcb6cda5a5d776fe21a98a4d3eeb901`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P234: Focus on single-gene effects limits discovery and interpretation of complex-trait-associated variants

American Journal of Human Genetics · 2026-03-23 · [DOI](https://doi.org/10.1016/j.ajhg.2026.02.022) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087463/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| coloc | Shared-signal colocalization analysis. | Methods / Colocalization of pcQTL, eQTL, and GWAS hits |
| PEER | Latent confounder estimation. | Methods / Processing of GTEx RNA-seq data |
| PLINK | Used for LD-based variant selection; genetic association analysis. | Methods / Colocalization of pcQTL, eQTL, and GWAS hits |
| SuSiE | Bayesian fine-mapping and credible sets. | Methods / Discovery and fine-mapping of pcQTLs and eQTLs |
| tensorQTL | Molecular QTL mapping. | Methods / Phenotype-level permutation-based FDR |
| Ensembl VEP | Variant consequence annotation. | Methods / PIP-weighted variant annotations |

XML SHA-256: `e9f518b47ea11fda0d58555e269e27a83b3a27a62a1491b07f1c17646ebf4d2f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P235: Structural and genetic diversity in the secreted mucins MUC5AC and MUC5B

American Journal of Human Genetics · 2024-07-10 · [DOI](https://doi.org/10.1016/j.ajhg.2024.06.007) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| PheWAS R package | The authors used the PheWAS R package for diagnosis-code mapping and condition-level genetic association. They applied aggregate.fun to duplicate EHR entries. | Material and methods / MUC5AC and MUC5B phenome-wide association studies (PheWASs) in All of Us |
| ggtree | Constructed plotted phylogenetic trees in R from the inferred alignments/trees. | Material and methods / Sequence extractions and phylogenetic analyses |
| hifiasm | Reused published HPRC trio-hifiasm assemblies, assembled 54 HGSVC samples with hifiasm 0.16.1 into pseudo-haplotypes, and assembled three HGSVC trios with hifiasm 0.15.1 and Yak 0.1 parental databases; a neighboring paragraph describes reused hifiasm 0.15.1 nonhuman-primate assemblies. | Material and methods / Long-read sequence assembly and QC |
| IQ-TREE | Used 1.6.12 for maximum-likelihood tree inference with automatic model selection and 1,000 bootstraps. Separately used iqtree2 for coalescence-time estimation with a 6.4-million-year chimpanzee calibration. | Material and methods / Sequence extractions and phylogenetic analyses |
| Jalview | The authors inspected MAFFT alignments of intronic and intergenic mucin sequences in Jalview, removed segments they judged misaligned, and passed the curated sequences to IQ-TREE. | Material and methods / Sequence extractions and phylogenetic analyses |
| Locityper | The authors built CHM13 mucin panels from 99 diploid genomes, assessed leave-one-out predictions and genotyped short-read cohorts using Locityper 0.10.9. They compared haplogroup calls with tagging variants. | Material and methods / Genotyping of MUC5AC haplogroups in 1KG populations using Locityper |
| MAFFT | Aligned recombination-aware intronic/intergenic genomic sequences with 7.487 global pairwise alignment and a reported 100-iteration setting, followed by Jalview inspection, manual removal of misaligned segments and phylogenetic inference. | Material and methods / Sequence extractions and phylogenetic analyses |
| MEME | Used STREME from MEME Suite 5.5.4 to detect H3-associated k-mers in an intronic MUC5AC VNTR analysis. | Material and methods / NHP allele alignments and intronic VNTR analysis |
| minimap2 | Aligned phased HPRC/HGSVC/NHP assemblies to CHM13 using minimap2 2.24 with CIGAR inclusion, secondary alignments suppressed, stated divergence <10% and minimum peak alignment score 25,000. | Material and methods / Sequence extractions and phylogenetic analyses |
| PLINK | Used for LD-based variant selection. | Material and methods / LD block structure and selection detection analyses |
| rustybam | Identified specific-locus coordinates in individual haplotype assemblies after genome alignment. | Material and methods / Sequence extractions and phylogenetic analyses |
| SAMtools | SAMtools was named as a dependency of Locityper for MUC5AC and MUC5B genotyping. | Material and methods / Genotyping of MUC5AC haplogroups in 1KG populations using Locityper |
| seqtk | Extracted locus sequences from phased genome assemblies after minimap2 alignment to CHM13 and rustybam coordinate identification, for subsequent multiple alignment and phylogenetic analyses. | Material and methods / Sequence extractions and phylogenetic analyses |
| STREME | Detected H3-associated k-mers in intronic MUC5AC VNTR sequences with STREME from MEME Suite 5.5.4. | Material and methods / NHP allele alignments and intronic VNTR analysis |
| Strobealign | Strobealign 0.11.0 was the short-read mapper in Locityper 0.10.9 for MUC5AC and MUC5B haplogroup genotyping. The study built a panel of 198 haplotypes from 99 diploid genomes. Locityper used the alignments to infer genotypes. | Material and methods / Genotyping of MUC5AC haplogroups in 1KG populations using Locityper |
| SuSiE | Bayesian fine-mapping and credible sets. | Material and methods / Long-read sequence assembly and QC |
| Verkko | The mucin study used six previously generated Primate T2T assemblies built with Verkko 2.0 from HiFi and ultra-long nanopore reads. These assemblies supplied sequence for comparison of the mucin region. | Material and methods / Long-read sequence assembly and QC |
| Yak | K-mer-based haplotype separation error evaluation. | Material and methods / Long-read sequence assembly and QC |

XML SHA-256: `20c83444997cdaf2df0fa3c4774c3ff01f898ece45ec04463618a0ec5268ffe1`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P236: Exploring the omnigenic architecture of selected complex traits

American Journal of Human Genetics · 2025-08-04 · [DOI](https://doi.org/10.1016/j.ajhg.2025.07.006) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461020/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| MAGMA | Aggregated GWAS summary statistics into MAGMA gene-level z-scores as graph-node features,combined with GTEx7 and blood-atlas expression features; dropped nodes missing any required feature. | Methods / Input data |

XML SHA-256: `49c50282cf2897c9f2968a9aeb392f7f900921855258bd4e73f7f7bab8662b0e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P237: Selective chr21 homolog silencing reveals polymorphisms influence the epigenetic silencing and functional dosage of RWDD2B

American Journal of Human Genetics · 2026-03-13 · [DOI](https://doi.org/10.1016/j.ajhg.2026.02.014) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087474/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| edgeR | Count-based differential expression analysis. | Material and methods / Gene expression analysis across RNA-seq datasets |
| featureCounts | Counted GRCh38 iPSC/differentiated-cell RNA-seq alignments with featureCounts after HISAT2, excluding multi-mapped reads. | Material and methods / Brief description of previous sequencing studies using this iPSC panel and differentiated derivatives |
| HISAT2 | Aligned directional-library RNA-seq from an iPSC panel/differentiated derivatives to GRCh38 with HISAT2 before featureCounts quantification excluding multi-mapped reads. | Material and methods / Brief description of previous sequencing studies using this iPSC panel and differentiated derivatives |

XML SHA-256: `632943002d2be4f3ac5c25410d55d8084c5479c6bee4011804d95a1aef9e08e3`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P238: Splicing-specific transcriptome-wide association uncovers genetic mechanisms for schizophrenia

American Journal of Human Genetics · 2024-06-25 · [DOI](https://doi.org/10.1016/j.ajhg.2024.06.001) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339621/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| DeepRiPe | The authors applied DeepRiPe to human cis-SNPs within 500 bases of either splice site of associated exons. They compared absolute differences in predicted binding between the reference and observed variant alleles with random controls. | Material and methods / Enrichment of SNPs within RBP binding sites and binding levels |
| biomaRt | Downloaded Ensembl gene-ontology terms for each query and control gene through biomaRt. | Material and methods / GO analysis |
| FUSION | Transcriptome-wide association and conditional follow-up. | Material and methods / Alternative splicing imputation and association testing with summary statistics |
| GCTA | Heritability, mixed-model association or conditional analysis. | Material and methods / Predictive models of alternative splicing |
| LeafCutter | Compared SpliTWAS associations with a LeafCutter-plus-FUSION splicing-based TWAS comparator, assessing overlapping and method-specific associated genes. | Results / SpliTWAS uncovered more biologically plausible associations than TWAS |
| PLINK | Used for genotype quality control. | Material and methods / Datasets |

XML SHA-256: `9fd7fe14cbd31d5549507415ad91c6c1770f726c6c753ed8f8e32c4afe467ba9`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P239: Genomics-informed drug-repurposing strategy identifies two therapeutic targets for preventing liver disease associated with metabolic dysfunction

American Journal of Human Genetics · 2025-08-01 · [DOI](https://doi.org/10.1016/j.ajhg.2025.06.014) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12335671/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| AlphaFold | The authors used AlphaFold3 and DiffDock in binding-site identification. They report generating AlphaFold3 structures for targets lacking experimental models, followed by Rosetta refinement, and describe an AlphaFold3 FADS1 model. | Methods / Protein preparation for molecular docking |
| PrediXcan | Genetically predicted expression association. | Methods / Predicting gene-expression profiles of MASLD genes |
| TwoSampleMR | Instrument harmonization and two-sample Mendelian randomization. | Methods / Evaluation of drug candidates |

XML SHA-256: `3f91ce277adbee318777e429e6c70c6365f3f0e4b1d6f0d182d12fa534548c0c`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P240: Inclusion bias affects common variant discovery and replication in a health-system linked biobank

American Journal of Human Genetics · 2026-03-10 · [DOI](https://doi.org/10.1016/j.ajhg.2026.02.011) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087405/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| FlashPCA | Genetic principal components. | Subjects and methods / Genetic and phenotypic data collection and preprocessing |
| PLINK | Used for genetic association analysis. | Subjects and methods / Replication of variant-level associations with select phenotypes |
| SBayesR | Bayesian mixture polygenic score estimation. | Subjects and methods / Phenome-wide association studies using PGSs |

XML SHA-256: `3cd64ce1cee66f9120aed378f77ea739c9e019906cc4c4cadaff26f22ca9e52e`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P241: Truncated variants of MAGEL2 are involved in the etiologies of the Schaaf-Yang and Prader-Willi syndromes

American Journal of Human Genetics · 2024-06-21 · [DOI](https://doi.org/10.1016/j.ajhg.2024.05.023) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267527/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Enrichr | Gene-set enrichment. | Material and methods / Computational analyses |

XML SHA-256: `a117b4d635a4a6109167099c7872c18198e39b3bce412647df3e889760e0d8ee`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P242: Sparse modeling of interactions enables fast detection of genome-wide epistasis in biobank-scale studies

American Journal of Human Genetics · 2025-07-29 · [DOI](https://doi.org/10.1016/j.ajhg.2025.07.004) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461027/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| CrossMap | Used CrossMap together with GenomicRanges to map UKB SNPs to DHS genomic intervals for functionally informed marginal-epistasis analysis. | Material and methods / Software tools and data sources |
| FAME | Ran FAME as a marginal-epistasis comparator on the same simulated SNPs/traits, with100 stochastic trace draws; software was archived at commit prefixcfdd03f dated2024-05-07. | Material and methods / Simulation studies |
| GenomicRanges | Used GenomicRanges alongside CrossMap to map UKB SNPs to DHS intervals when constructing epistasis masks. | Material and methods / Software tools and data sources |
| mvMAPIT | Used the R mvMAPIT implementation of MAPIT as a comparator in marginal-epistasis analyses; defaults were used unless otherwise stated. | Material and methods / Software tools and data sources |
| PLINK | Used the generically named PLINK --hwe 0.000001 step to remove HWE-deviating SNPs during cohort-specific UKB QC. The surrounding MAF and complete-call filters explicitly name PLINK2. | Material and methods / Preprocessing the UK Biobank |
| PLINK 2 | Used PLINK 2.0 --maf 0.01 and --geno 0.00 in cohort-specific UKB variant QC, after removing structural and AT/CG variants. The intervening --hwe 0.000001 step is called PLINK without restating its version. | Material and methods / Preprocessing the UK Biobank |
| Sparse marginal epistasis (SME) | Applied sparse marginal epistasis: each focal SNP’s interactions were restricted by external functional masks, using a variance-component model and stochastic trace computations. Reported simulation settings used100 random vectors,100-SNP blocks and shared draws across25 focal SNPs. | Material and methods / The SME test |

XML SHA-256: `35ab6372dcbd6d8b49da5fd2ad4cf3a9d81dcc12d4d86f2dee7fcda17bfa519a`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P243: Genome-wide analyses reveal a potential role for the MAPT, MOBP, and APOE loci in sporadic frontotemporal dementia

American Journal of Human Genetics · 2024-06-17 · [DOI](https://doi.org/10.1016/j.ajhg.2024.05.017) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267522/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| Eagle | Phased each of three separately imputed cohorts with Eagle 2.4 through Michigan Imputation Server, alongside Minimac4/HRC GRCh37 imputation. | Subjects and methods / Imputation |
| FUMA | Used FUMA alongside GTEx to interpret functional consequences, expression and splicing after GWAS and joint association analysis, considering the full SNP P-value distribution as well as prioritized markers. | Subjects and methods / Functional analysis |
| LDSC | Used for SNP heritability estimation. | Subjects and methods / Heritability and genetic correlation analyses |
| METAL | GWAS meta-analysis. | Subjects and methods / Association analyses |
| Minimac | Imputed three cohorts separately through Michigan server using Minimac4, HRC/GRCh37, Eagle 2.4, EUR population and an imputation rsq filter 0.3; cohortI was lifted from hg18 to hg19 beforehand. | Subjects and methods / Imputation |
| PLINK | Used for genotype quality control; genetic principal components; genetic association analysis. | Subjects and methods / Association analyses |
| UCSC liftOver | Converted cohortI genotype coordinates from hg18 to hg19 using the reported LIFTOVER tool before Michigan-server Minimac4/HRC imputation. | Subjects and methods / Imputation |
| Ensembl VEP | Variant consequence annotation. | Subjects and methods / Association analyses |

XML SHA-256: `05908fb2da8a957ed2e08dd47a39928b89b803dd503c551eefc7d84fa5782752`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P244: Sparse matrix factorization robust to sample sharing across GWASs reveals interpretable genetic components

American journal of human genetics · 2025-07-28 · [DOI](https://doi.org/10.1016/j.ajhg.2025.07.003) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461026/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| ashr | The authors supplied conditional Fisher log odds ratios and their maximum-likelihood standard errors to ashr::ash for platelet and Panglao enrichments. Their figure code used the posterior probability of positive enrichment and local false sign rate. | Methods / UKBB analysis across 137 diverse GWASs / GLEANR factor evaluation / SNP gene mapping and gene set enrichment analysis. |
| Enrichr | Gene-set enrichment. | Methods / UKBB analysis across 137 diverse GWASs / GLEANR factor evaluation / SNP gene mapping and gene set enrichment analysis. |
| LDSC | SNP heritability, genetic correlation or functional partitioning. | Methods / GLEANR model |
| PLINK | Used for LD-based variant selection; genetic association analysis. | Methods / UKBB analysis across 137 diverse GWASs / SNP selection |
| PLINK 2 | Used for genotype quality control; LD-based variant selection; genetic association analysis. | Methods / FinnGen and UKBB cross-cohort analysis / Study selection |
| SAIGE | Reused SAIGE-generated FinnGen/PheWeb and Pan-UKBB GWAS summaries for GLEANR cross-cohort factorization and137-phenotype UKBB analysis. | Methods / FinnGen and UKBB cross-cohort analysis / Study selection |

XML SHA-256: `ce8b5567a13d32a8b07666f10843f116c6f0a1d530456cfc74c40df2a1e0f2ec`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P245: A scalable and robust variance components method reveals insights into the architecture of gene-environment interactions underlying complex traits

American Journal of Human Genetics · 2024-06-11 · [DOI](https://doi.org/10.1016/j.ajhg.2024.05.015) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267529/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| GCTA | Used for genotype quality control; LD-based variant selection. | Material and methods / Estimating GxE in the UK Biobank |
| LDAK | SNP heritability and polygenic modelling. | Results / Estimating GxE heritability from imputed SNPs |
| LDSC | Used for annotation-stratified genetic enrichment. | Results / Partitioning GxE heritability across tissue-specific genes |

XML SHA-256: `b9fa462033adb20912de4ac0ef5c2225048ffc2606b045c11524f8b629347f64`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P246: A calcium-sensing receptor allelic series and underdiagnosis of genetically driven hypocalcemia

American Journal of Human Genetics · 2025-07-14 · [DOI](https://doi.org/10.1016/j.ajhg.2025.06.013) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12414667/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| coloc | Shared-signal colocalization analysis. | Subjects, material, and methods / In vitro and computational analyses |
| Hail | Performed QC with HAIL0.2.78 and PLINK2 on the UKB CASR variants restricted to the named MANE transcript ENST00000639785.2/RefSeq NM_000388.4 before downstream locus/phenotype analyses. | Subjects, material, and methods / UKB |
| KING | Genetic kinship and relatedness estimation. | Subjects, material, and methods / MGB Biobank |
| PLINK 2 | Used explicitly named PLINK v.2.00a3.1LM alongside HAIL v.0.2.78 for QC of qualifying CASR variants in the MANE transcript within UKB. | Subjects, material, and methods / UKB |
| SKAT | Rare-variant sequence-kernel association. | Subjects, material, and methods / In vitro and computational analyses |
| SKAT-O | Adaptive burden/kernel rare-variant testing. | Subjects, material, and methods / In vitro and computational analyses |
| SuSiE | Bayesian fine-mapping and credible sets. | Subjects, material, and methods / In vitro and computational analyses |

XML SHA-256: `ee8566722fcb23f987013f28182d693347f6013ae3df653212feb758f564a5ea`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P247: Locityper enables targeted genotyping of complex polymorphic genes

Nature Genetics · 2025-10-17 · [DOI](https://doi.org/10.1038/s41588-025-02362-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597825/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BCFtools | Reconstructed haplotypes with consensus 1.21 from three phased variant call sets. The authors removed conflicting overlaps and unsupported symbolic alternative alleles, retaining symbolic deletions where usable. | Methods / Benchmarking Locityper |
| Locityper | The authors constructed panels for complex loci, recruited reads, estimated diploid genotypes, compared full and leave-one-out reference panels and measured family transmission by sequence edit distance. The methods report 0.18.0. The released 3,202-sample Illumina calls and trio data are labelled 0.17.3. | Results / Locityper accurately genotypes challenging loci / Locityper outperforms variant calling pipelines |
| minimap2 | Used minimap2 for long-read mapping within Locityper WGS preprocessing against a predefined background region for insert-size, error-profile and read-depth modeling. | Methods / WGS dataset preprocessing |
| SAMtools | The authors reported SAMtools among the dependencies used in their Locityper evaluations. | Methods / Benchmarking Locityper |
| Sniffles | Generated phased structural variants with Sniffles 2.4 from HiFi reads haplotagged after WhatsHap phasing, for comparison with Locityper and a Sniffles-plus-DeepVariant call set. | Results / Locityper accurately genotypes challenging loci / Locityper outperforms variant calling pipelines |
| Strobealign | Locityper 0.18.0 used Strobealign 0.13.0 to map recruited short reads for background modeling and to align recruited read ends to target haplotypes. Locityper used edit distance and read length for subsequent alignment filtering and genotype likelihoods. Long reads used Minimap2. | Methods / WGS dataset preprocessing |
| WhatsHap | Read-based haplotype phasing. | Methods / Benchmarking Locityper |

XML SHA-256: `3424ff42c2a02975a58df7a566c74b39db78eecd4b194f35ce75c4ed4c3a450b`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P248: Pangenome-resolved structural variation drives adaptation and trait evolution in cucumber

Nature Genetics · 2026-07-21 · [DOI](https://doi.org/10.1038/s41588-026-02682-z) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447089/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| BWA | The Burrows–Wheeler Aligner mapped short reads back to cucumber assemblies for quality assessment. The MEM algorithm subsequently aligned resequencing reads for SNP and indel calling against CLv4.0. | Methods / Long-read sequencing, assembly and quality assessment |
| ADMIXTURE | Assessed cucumber population structure with ADMIXTURE 1.3.0 for K=2..12 using 18,600 fourfold-degenerate third-codon transversion sites from 422 accessions. | Methods / Phylogeny and population structure |
| Beagle | Imputed missing SNP genotypes before cucumber GEMMA GWAS with the explicitly reported 21Jan17.6cc Beagle build. | Methods / SNP- and SV-based GWAS |
| BEDTools | The authors used BLASTN and BEDTools to identify cucumber regions enriched in a centromere-associated satellite repeat. | Methods / Centromere and telomere identification |
| clusterProfiler | Performed GO enrichment following the RNA-seq/eQTL/TWAS analysis and differential-gene selection with adjusted P below 0.05 and absolute log2 fold change at least one. | Methods / RNA-seq, eQTL and TWAS analysis |
| coloc | Shared-signal colocalization analysis. | Methods / RNA-seq, eQTL and TWAS analysis |
| DESeq2 | Used DESeq2 R package 1.30.1 for RNA-seq differential expression, selecting adjusted P<0.05 and absolute log2FC>=1. FPKM/TPM quantifications were described separately in the broader expression/QTL workflow. | Methods / RNA-seq, eQTL and TWAS analysis |
| DIAMOND | Used DIAMOND2.0.15 against NR for functional annotation with E<1e-5, and for all-versus-all protein comparisons at a1e-5 cutoff before syntenic gene-family clustering. | Methods / Repeat and protein-coding gene annotations |
| fastp | Applied default fastp 0.25.0 quality assessment/preprocessing to resequencing reads before BWA-MEM alignment, Picard duplicate removal and GATK variant calling. | Methods / SNP and InDel calling of 422 accessions |
| GATK | Called SNPs and small indels on the CLv4.0 reference with HaplotypeCaller. Used different SNP and indel hard filters and additional biallelic/depth criteria. | Methods / SNP and InDel calling of 422 accessions |
| GCTA | Used for genetic principal components. | Methods / Phylogeny and population structure |
| GEMMA | Mixed-model association or variance components. | Methods / SNP- and SV-based GWAS |
| HiC-Pro | Hi-C read processing. | Methods / Chromatin interaction analysis |
| hifiasm | Assembled cucumber HiFi reads into contigs with hifiasm 0.19.5 at reported default parameters; RagTag 2.1.0 subsequently anchored those contigs to chromosomes. | Methods / Long-read sequencing, assembly and quality assessment |
| HISAT2 | Aligned strand-specific RNA-seq from 29 reference-cultivar tissues to each of 125 cucumber assemblies with HISAT2 2.2.1. | Methods / Repeat and protein-coding gene annotations |
| InterProScan | The authors initially identified nucleotide-binding resistance genes among EVidenceModeler annotations using InterProScan 5.59_91.0. Their subsequent genomic search and gene-model annotation used NLR-Annotator and BRAKER2. | Methods / Reannotation and classification of nucleotide-binding resistance genes |
| IQ-TREE | Inferred a GTR+R10 maximum-likelihood phylogeny of 422 cucumber accessions from 18,600 fourfold-degenerate transversion SNPs. | Methods / Phylogeny and population structure |
| Merqury | Assembly k-mer completeness assessment. | Methods / Long-read sequencing, assembly and quality assessment |
| minimap2 | Aligned high-quality long reads to cucumber genome assemblies with minimap2 2.17-r941 as an assembly-integrity assessment. | Methods / Long-read sequencing, assembly and quality assessment |
| PAL2NAL | Used PAL2NAL with ClustalW2 to prepare homolog-pair alignments for PAML CODEML Ka/Ks analysis within syntenic gene families. | Methods / Syntenic gene family analyses |
| pbmm2 | PacBio read alignment. | Methods / SV-based graph pangenome construction and SV genotyping |
| Picard | Removed duplicate reads after BWA alignment in the cucumber variant pipeline, before variant calling with GATK. | Methods / SNP and InDel calling of 422 accessions |
| PLINK | Used for LD-based variant selection. | Methods / RNA-seq, eQTL and TWAS analysis |
| RepeatMasker | Annotated genome repeats using RepeatMasker4.1.2-p1 with homology evidence from RepBase20180823 after RepeatModeler2.0.3 library construction; downstream gene annotation filtered transcripts overlapping repeats by more than20%. | Methods / Repeat and protein-coding gene annotations |
| Sniffles | Called structural variants with Sniffles 2.3.2 on minimap2 alignments of HiFi and CLR accessions, as one of four read-based callers in an SV graph-pangenome workflow. | Methods / SV-based graph pangenome construction and SV genotyping |
| STAR | Splice-aware bulk RNA read alignment and optional raw gene counts. | Methods / RNA-seq, eQTL and TWAS analysis |
| StringTie | Assembled strand-specific RNA-seq alignments into transcripts with StringTie2.2.1 as evidence for protein-coding gene annotation. | Methods / Repeat and protein-coding gene annotations |

XML SHA-256: `6d73b939291dc5f2f13f1da8a89a7835c4195e4b38553c6c08410107d61400e5`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P249: Genotyping sequence-resolved copy number variation using pangenomes reveals paralog-specific global diversity and expression divergence of duplicated genes

Nature Genetics · 2025-10-17 · [DOI](https://doi.org/10.1038/s41588-025-02346-4) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597824/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| DESeq2 | Described correction of raw TPM values across tissues with the default DESeq2 function before pangenome-derived allele expression comparisons. | Methods / Expression analysis of pangenome-derived alleles / Expression correction |
| Locityper | The authors compared ctyper with Locityper on HLA and challenging medically relevant loci and used the alignment method distributed with Locityper for unmasked sequences. Their comparison code reads the released leave-one-out Illumina QV table. | Methods / Benchmarking of genotyping / Comparison of genotyping results to pangenome assemblies |
| PEER | Latent confounder estimation. | Methods / Expression analysis of pangenome-derived alleles / Expression correction |
| PLINK 2 | Computed genetic PCs for GEUVADIS samples using PLINK version 2 with default settings on chromosome-1 genotypes, then used those PCs in expression correction. | Methods / Expression analysis of pangenome-derived alleles / Expression correction |

XML SHA-256: `1a24a8d9791bc802b8b8d4a99d547489493d8a2cf041582c5f8b37a9ebe3ac9f`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).

## P250: Disease prediction with multi-omics and biomarkers empowers case–control genetic discoveries in the UK Biobank

Nature Genetics · 2024-09-11 · [DOI](https://doi.org/10.1038/s41588-024-01898-1) · [Primary full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11390475/)

| Tool | How used | Evidence location |
| --- | --- | --- |
| biomaRt | Annotated the closest gene for GWAS results using Ensembl GRCh37 BioMart through the biomaRt package. | Methods / GWAS analysis on case–control cohorts |
| PLINK 2 | Used for genotype quality control; LD-based variant selection. | Methods / GWAS analysis on case–control cohorts |
| REGENIE | Ran REGENIE 3.1 binary GWAS for 20 phenotypes across baseline and MILTON-defined cohorts, using QCed LD-pruned array markers for step 1 and imputed SNPs with INFO >0.7/MAC >=400 in step 2; approximate Firth controlled imbalance. | Methods / GWAS analysis on case–control cohorts |

XML SHA-256: `82d090d17841f2642bebd8890f39681ec9ce41c4710f53bcd44ada946fc418c9`. Exact evidence paragraph hashes and locators are in [papers.json](papers.json).
