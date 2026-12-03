# Omics toolbox handover, 2026-12-03

The catalog covers **250 papers** from Nature (71), Nature Genetics (104) and
AJHG (75). Of 2,786 paper–tool records, 2,399 have individually reviewed sources
and 387 await review. There are **225 tool families with validated operations**,
including 42 native Java implementations and 183 upstream integrations.
The inventory lists 468 named tool labels, including 223 missing labels.
[Catalog and counts](omics-2023-2026/README.md) · [Effective registry](majiq/REGISTRY.json)

MAJIQ and VOILA are installed privately on the authorized Linux host using Python 3.12 and the academic revision labeled 3.0.24. The packaged workflow builds splice graphs, quantifies PSI and extracts retained-intron matrices in Java. All 51,703 cells in the 19-sample comparison agreed with direct MAJIQ under matching settings. The 60 retained-intron rows agreed with the Geuvadis authors’ Python extractor. [Commands and warnings](../majiq.md) · [Qualification](majiq/QUALIFICATION.json) · [Source roles](majiq/SOURCE-ROLES.json) · [Public reference recovery](majiq/REFERENCE-GCS.json)

**Preserve sample order and PSI coverage batching.** Two-thread upstream PSI runs lost entire sample columns despite successful exits. PSI coverage and PSI quantification now run with one thread, and the command checks every sample before publishing results. Changing the coverage batch layout preserved raw PSI in this comparison but changed bootstrap uncertainties.

After publication, cleanup recovered 761,479,168 bytes on Windows and 872,022,016 bytes on Linux. MAJIQ and VOILA both passed version checks after cleanup, and pip reported no broken requirements. The registered license remains private. [Cleanup receipt](majiq/CLEANUP.json)

MAJIQTL (P190) and the MAJIQ-CAT portal (P223) now have separate pending entries. MAJIQTL needs a downstream association and effect-estimation comparison. The portal lists grouped exports, but its downloads returned HTML challenge pages on the authorized host. To reproduce P223, recover the historical gene list and the tissue export for its 2,484 expressed neurological genes. [MAJIQTL study](https://doi.org/10.1016/j.ajhg.2025.10.012) · [MAJIQ-CAT study](https://doi.org/10.1016/j.ajhg.2024.06.018) · [Public portal](https://tools.biociphers.org/majiq-cat/)

A next open three-paper target is Jalview. P028, P029 and P235 report uses in protein or mucin sequence analysis. Check their exact operations and editions before selecting a reference alignment. Retain the documented nf-core host limitation and the user-directed MaxQuant and Cell Ranger decisions.

Locityper now supports paired-read genotyping with 0.10.9, indexed-BAM genotyping and panel alignment with 0.18.0, and native Java trio concordance. Both original runtimes called the published TNNT1 haplotype pair for HG00096. All 1,806 transmitted-haplotype and genotype rows across 602 trios matched the authors’ deposit. The 0.10.9 validation used a reconstructed GRCh38 TNNT1 panel. The AJHG study’s original CHM13 mucin panel and the full ctyper benchmark remain open. [Commands and warnings](../locityper.md) · [Qualification](locityper/QUALIFICATION.json) · [Source roles](locityper/SOURCE-ROLES.json) · [Reference recovery](locityper/REFERENCE-GCS.json)

Locityper cleanup recovered 762,388,480 bytes on Windows and 8,777,834,496 bytes on Linux. The two reusable genotyper runtimes remain installed. The reference manifest records 12 verified GCS generations. [Cleanup receipt](locityper/CLEANUP.json)

Three papers used ilastik for microscopy. The packaged classifier matched direct ilastik on all 4,320,000 16-bit probability values for a human IMC reference image. Against the archived 16-bit map, 30 values differed and one pixel changed its winning class. Refitting on all 14 restored training crops produced a saved forest whose 1,440,000 class labels matched an independent ilastik run. The authors' patient-specific classifier and the human limb atlas RNA-ISH masks remain unavailable in the checked deposits. [Commands and warnings](../ilastik.md) · [Qualification](ilastik/QUALIFICATION.json) · [Sources](ilastik/STUDY-SOURCES.json) · [Reference recovery](ilastik/REFERENCE-GCS.json)

Cleanup recovered 761,270,272 bytes on Windows and 4,084,699,136 bytes on Linux. All eight public references were read back in full from their pinned GCS generations before removal. The installed pixel classifier remains on the authorized Linux host. [Cleanup and recovery](ilastik/CLEANUP.json)

Sixteen papers name featureCounts and five explicitly identify the Subread distribution. Seven historical releases were checked alongside existing Subread 2.1.1 support. A native Java merge of eight Smith–Magenis study hit tables matched all 464,408 values in the authors' combined matrix. Their input tables also contain 92 ERCC controls. The study's exact original counting unit and strand settings remain unresolved. [Counting and merge instructions](../subread-counts.md) · [Qualification](subread/QUALIFICATION.json) · [Reference recovery](subread/REFERENCE-GCS.json)

Subread cleanup recovered 989,966,336 bytes on Windows and 1,300,426,752 bytes on Linux. The seven original Linux executables remain available. All four public reference files were read back from their pinned GCS generations before removal. [Cleanup receipt and recovery](subread/CLEANUP.json)

FINEMAP covers three human genetics papers. The BBJ profile retains both released cap searches. The UKB profile uses the ten-variant cap. The QTL profile uses 1.3.1 defaults and Java computes the lower FINEMAP/SuSiE PIP. The original study comparison covers 7,129 publicly displayed ALDH2 and ABO eQTL/pQTL records. Each minimum PIP and threshold call agreed with R. Original cohort LD, complete locus selection and historical SuSiE fits remain open. [Command and actions](../finemap.md) · [Qualification](finemap/QUALIFICATION.json) · [Source scripts](finemap/STUDY-SOURCES.json) · [Reference recovery](finemap/REFERENCE-GCS.json)

FINEMAP cleanup recovered 761,880,576 bytes on Windows and 298,479,616 bytes on Linux. Both original licensed releases remain installed privately on the authorized Linux host. The published QTL reference tables can be restored from their recorded GCS generations. [Cleanup and runtime locations](finemap/CLEANUP.json)

The higher-frequency FACSDiva and bcl2fastq records have documented instrument or runtime dependencies. The nf-core Hi-C container workflow still needs permitted UID mapping. MaxQuant runtime analyses are skipped pending a licensed archive. Cell Ranger is excluded by request.

The bin2cell command reconstructs cells from Visium HD bins. P051 sums destriped counts after H&E and expression-image segmentation. P117 uses expanded H&E labels to sum raw counts and average coordinates per sample. On patches of the two original adrenal slides, the Java output agreed with the released R operations across 32,285 features and 953 cell groups. One bin absent after segmentation filtering became a literal missing-label group in the archived R workflow. The command retains it and issues a warning.
[Usage and required actions](../bin2cell.md) · [Direct comparisons](bin2cell/QUALIFICATION.json) · [Study sources](bin2cell/STUDY-SOURCES.json) · [Reference generations](bin2cell/REFERENCE-GCS.json)

After publication, cleanup increased free space by 22,090,833,920 bytes on Linux and 761,561,088 bytes on Windows. The nine newly mirrored GEO objects and eight reused StarDist reference files were checked against their recorded GCS generations before local removal. [Cleanup receipt and restore instructions](bin2cell/CLEANUP.json)

For the original TMA9 lung slide, the whole-slide gene detection counts matched for all 17,252 genes, and all 238,906,984 RGB pixels in the published H&E render matched. The cell assignment comparisons used a registered tumor patch.

StarDist supports H&E and expression-image segmentation through the original study-specific bin2cell wrappers, plus 3D training and inference. On two 1024 × 1024 patches from the deposited adrenal slides, the command detected 3,719 and 2,902 nuclei. For the lung profiles, validation used public microscopy controls. A low-range 16-bit fluorescence TIFF decoded to all zeros in the upstream wrapper. Storing the identical intensities in an 8-bit image yielded 120 detected objects. Confirm the decoded image range before interpreting an empty mask.
[Command and input requirements](../stardist.md) · [Model and paper sources](stardist/STUDY-SOURCES.json) · [Qualification](stardist/QUALIFICATION.json) · [Reference recovery](stardist/REFERENCE-GCS.json)

After publication, removal of the StarDist test environments, restored reference copies, compiled JAR and Gradle outputs increased free space by 6,170,394,624 bytes on Linux and 760,872,960 bytes on Windows. All 13 reusable references have checksum-verified GCS generations. [Cleanup receipt](stardist/CLEANUP.json)

The separate P051 ImageJ DAPI workflow, P010 study-trained weights and P158 dentate gyrus classifier remain open. The underlying Python StarDist release was unspecified in all four studies.

BayesSpace now supports the two joint clustering layouts, temporal-cortex subspot expression, and sample-weighted module means. The three archived analyses differ. P021 reused domain labels and averaged within samples first. P085 used separate human and mouse slide grids and selected q by anatomy. P096's methods report 100,000 iterations with 10,000 burn-in, while both released scripts use 10,000 with 1,000 burn-in for all four specimens. Script 29 also assigns marker names in a different order from its flattened expression matrix. Use the matrix-labelled gene predictions for marker interpretation.
[Commands, profiles and required actions](../bayesspace.md) · [Archived study scripts](bayesspace/STUDY-SOURCES.json) · [Direct comparisons](bayesspace/QUALIFICATION.json) · [Study reference recovery](bayesspace/REFERENCE-GCS.json)

The two iteration settings changed whether 661 of 5,184 gene predictions exceeded zero on the DH1a test patch. Across nine candidate cluster counts in the joint analysis, all 3,456 spot labels matched direct R fits. Cleanup increased free space by 12,698,927,104 bytes on Linux and 760,811,520 bytes on Windows. The recoverable GEO reference, source, environment lock and installer are retained. [Cleanup receipt](bayesspace/CLEANUP.json)

The native Visium command reproduced a published filtered matrix from raw counts and recorded tissue calls. All 13,970,575 nonzero entries agreed. On a second study sample, it matched 17,278,793 deposited counts and retained 3,678 of 3,698 spots at the paper's thresholds. All ten Space Ranger records have paper-specific roles. Six additional tools accounted for 16 uses. Loupe Browser, LoupeR and VisiumStitcher remain pending.
[Command and warnings](../visium-matrix.md) · [Numerical comparisons](visium-matrix/QUALIFICATION.json) · [Reference recovery](visium-matrix/REFERENCE-GCS.json)

**Original Space Ranger count was skipped.** The Linux host needs a licensed executable for FASTQ and image processing. P094's linked mapping script invokes Cell Ranger although the paper names Space Ranger. P165 and its GEO description report 3.0.1, while all 32 deposited matrices report 2.1.0. Keep both versions when reusing those outputs. [Runtime check and required action](visium-matrix/ORIGINAL-RUNTIME.json) · [Ten paper roles](visium-matrix/SPACERANGER-SOURCE-ROLES.json) · [Deposited matrix headers](visium-matrix/P165-MATRIX-HEADERS.json)

Removing the eight Visium build, validation and download entries increased available disk space by 1,254,965,248 bytes. Each of the 13 public reference files has a verified GCS generation and a recorded SHA-256 for recovery. [Cleanup receipt](visium-matrix/CLEANUP.json)

SoftImpute supports the depression study’s archived ALS wrapper, fivefold and tenfold penalty selection and fixed-penalty fits. The original tenfold fit across 100 penalties matched the study wrapper on 160 simulated participants. The native Java SVD matched direct CRAN predictions on a second panel of 5,000 participants and 15 traits. The family counts once among upstream integrations because the study’s ALS workflow uses R. For GWAS, check the output scale and read the rank and convergence warnings. The private study matrices and the original participant-level associations remain outstanding.
[Command and required actions](../softimpute.md) · [Comparisons](softimpute/QUALIFICATION.json) · [Three study roles](softimpute/SOURCE-ROLES.json)

Removing the 18 SoftImpute build, library and validation entries increased available disk space by 816,795,648 bytes. The public phenotype matrix was read back in full from its pinned GCS generation before its local copy was removed. [Cleanup receipt](softimpute/CLEANUP.json) · [Reference recovery](softimpute/REFERENCE-GCS.json)

For spatial imaging, four papers identify StarDist and two use bin2cell with specific releases and image inputs. The updated roles identify where nuclear segmentation ends and bin assignment begins. The 17 FACSDiva and 12 bcl2fastq records already have documented instrument or runtime dependencies. [StarDist study roles](stardist/SOURCE-ROLES.json) · [bin2cell study roles](stardist/BIN2CELL-SOURCE-ROLES.json)

AutoComplete 1.0.0 can fit phenotype imputations, retain separate bootstrap draws and export numeric models for reuse in Java. The direct comparison used 200,000 simulated participants for fitting and 100,000 for prediction. Across the 15 target traits, 467,400 cells needed imputation. Two studies ran AutoComplete. The LTPI paper discussed it and ran SoftImpute. Permission to use the Pageant SSH key provides access to the reference bucket. The four AutoComplete source references have generation-specific full readbacks.
[Command and warnings](../autocomplete.md) · [Comparisons](autocomplete/QUALIFICATION.json) · [Reference restore](autocomplete/REFERENCE-GCS.json)

Removing the AutoComplete build, private validation runtime, generated fits and verified local reference copies increased free space by 2,442,104,832 bytes. The installer, numeric model reader, comparison scripts and generation-specific recovery instructions are on GitHub. [Cleanup receipt](autocomplete/CLEANUP.json)

The HaploReg v4.2 command supports live and offline GWAS annotation, gene distance and LD lookup. All 262 returned variant records matched separate Broad HTML views. The P073 splicing variants have different chromatin annotations across blood epigenomes. The P192 pair was absent from the EUR output at the tested threshold, so its numeric LD remains missing. The historical v4.1 gene-distance lookup in P169 is still open. Two additional papers using the Bcl2fastq2 spelling bring that converter to 12 reviewed papers. The Illumina runtime remains skipped pending eligible inputs and infrastructure.
[HaploReg guide and required actions](../haploreg.md) · [Validation](haploreg/QUALIFICATION.json) · [Reference recovery](haploreg/REFERENCE-GCS.json) · [Illumina converter status](BCL2FASTQ_RUNTIME_STATUS.md)

Cleanup recovered 774,037,504 bytes after removing the HaploReg build, comparison runs and local copies of the 26 verified GCS references. [Cleanup receipt](haploreg/CLEANUP.json)

The 35 Picard records now have paper-specific roles. A previously missed brain-QTL paper names PicardTools for both DNA duplicate removal and RNA quality metrics. P216 ran DownsampleSam through GATK. P218 describes an aggregated BAM without naming a standalone Picard command.

**Variant liftover.** P045 and P107 named Picard LiftoverVcf 3.1.1 in opposite genome-build directions. P170 and P192 described Picard coordinate conversion without specifying the edition. The new command uses the original 3.1.1 release and provides optional filters for chromosome changes and missing rsIDs. Ten controls matched direct Picard for both accepted and rejected VCFs. Three human chromosome 22 variants, including a multiallelic SNP, matched the dbSNP target positions and alleles in both directions. Read `WARNINGS.md` and `rejected.vcf` before using converted variants. P073’s barcode-aware deduplication, P176’s CollectHsMetrics and P187’s ReorderSam remain open.
[Command and required actions](../picard-liftover.md) · [35 paper roles](picard-liftover/SOURCE-ROLES.json) · [Validation](picard-liftover/QUALIFICATION.json) · [Human reference recovery](picard-liftover/CHR22-GCS.json)

Cleanup recovered 1,081,446,400 bytes on Windows after the build and comparisons. Both Picard JARs and local copies of the 28 generation-verified references were removed from the validation directory. [Cleanup receipt](picard-liftover/CLEANUP.json)

The Harmony review identified 31 papers using software to integrate cell embeddings, three using Revvity microscope software, and one using Harmony-PyTorch in an optional popV classifier. Two cell-integration records were newly identified. The Linux Python adapter now runs harmonypy 2.1.0 with one or more batch covariates. Across three profiles, all 315,000 coordinates matched direct harmonypy. On the default profile, the minimum correlation across 30 components with the upstream R reference was 0.9984.
[Command and required actions](../harmony-embeddings.md) · [Paper roles](harmony-embeddings/SOURCE-ROLES.json) · [Comparison results](harmony-embeddings/QUALIFICATION.json) · [GCS reference recovery](harmony-embeddings/REFERENCE-GCS.json)

**If Harmony cannot run**, check the run’s `WARNINGS.md`. For a missing interpreter or incompatible package, use the documented private Linux installer or skip the analysis. Historical releases and the Seurat, Pegasus and Scanpy wrappers still require separate comparisons. The imaging and PyTorch tools remain pending.

Cleanup recovered 760,598,528 bytes on Windows and 510,017,536 bytes on Linux. The three PBMC reference files can be restored from their verified GCS generations. [Cleanup receipt](harmony-embeddings/CLEANUP.json)

All 42 papers naming BWA have paper-specific alignment roles. Searching the expanded software name recovered five papers. P174 used BWA-meth for bisulfite data and now has its own pending tool entry. The BWA adapter supports the original 0.7.17-r1188 and 0.7.19-r1273 releases, including the paired insert distribution and split-read flag reported in P187’s liver caQTL study. All 16 direct comparisons matched the alignment records and tags. WASP remapping and the caQTL analysis remain separate work.
[Command and warnings](../bwa-pairing.md) · [Paper roles](bwa-pairing/SOURCE-ROLES.json) · [Comparison results](bwa-pairing/QUALIFICATION.json)

Cleanup recovered 760,369,152 bytes on Windows and 251,129,856 bytes on the Linux host. The pinned releases and generated controls can be rebuilt from the published source. [Cleanup receipt](bwa-pairing/CLEANUP.json)

The native LDstore command extracts a signed regional matrix and its ordered allele list from BCOR v1.1. All 1,306,674 full-matrix values matched two published AGES protein GWAS loci. The catalog identifies the LD reference samples for all three LDstore papers, including the quantitative-traits study’s archived BDOSE/BCOR workflow.
[Command and warnings](../ldstore.md) · [Paper roles](ldstore/SOURCE-ROLES.json) · [Matrix comparisons](ldstore/QUALIFICATION.json)

**Pending LDstore work.** Qualify dosage-to-BCOR generation on public or synthetic BGEN with explicit variant and sample selection. The current Java command starts from an existing BCOR. Private execution of the original binary is pending the LDstore-specific license decision. All four AGES reference files can be restored from verified GCS generations using the authorized SSH host. [Reference recovery commands](ldstore/REFERENCE-GCS.json)

Cleanup removed the isolated LDstore build, comparison outputs and local reference copies. Free space increased by 772,079,616 bytes (772 MB). [Cleanup receipt](ldstore/CLEANUP.json)

All 44 BEDTools papers now have paper-specific methods and scope. P124 used the spelling `bedtools2 intersect` and was newly added. Seven papers explicitly used genomecov or genomeCoverageBed. P111 reports per-base BEDTools depth without naming the command. The Java genomecov implementation matched the original 2.31.1 outputs on all 18 release tests and 16 further comparisons. One control had depth one million at each of 100 positions. The native command takes ordinary BED, SAM, BAM and reference-backed CRAM.
[Command and warnings](../bedtools-genomecov.md) · [Paper roles](bedtools-genomecov/SOURCE-ROLES.json) · [Comparison evidence](bedtools-genomecov/QUALIFICATION.json)

Removing the nine BEDTools build and comparison entries recovered 830,042,112 bytes of free space (830 MB). All 15 regression source files have pinned, fully verified GCS generations. The Linux comparison left no temporary regression directory. [Cleanup receipt](bedtools-genomecov/CLEANUP.json) · [Fixture recovery](bedtools-genomecov/REFERENCE-GCS.json)

All 52 papers naming SAMtools have paper-specific roles. Of the 46 new reviews, one is a previously uncataloged software declaration in P082. It names version 1.3.1 and provides no subcommand. Eight papers pooled alignments. The new coordinate merge command passed the original SAMtools 1.24 regression on both SAM and BAM inputs. All 40 records, nine read-group headers and expected tag changes matched in each format. Check the donor, replicate and cell-type grouping before pooling. The command reports orphan read-group and program tags removed upstream.
[Command and warnings](../samtools-merge.md) · [Paper methods](samtools-merge/SOURCE-ROLES.json) · [Official comparisons](samtools-merge/QUALIFICATION.json)

Cleanup removed the 17 SAMtools build and validation entries and increased free space by 1,015,902,208 bytes (1.02 GB). All seven official regression files have versioned, fully verified GCS copies. The pinned private runtime can be reinstalled from the project package lock. [Cleanup receipt](samtools-merge/CLEANUP.json) · [Fixture recovery](samtools-merge/REFERENCE-GCS.json)

The native `column-normality` command implements four normality tests used in Prism. Its statistics and reported probabilities matched all 12 comparisons in the Babraham Institute’s published Prism worked examples. Each of the 47 papers that used Prism now has a description of its specific use and the available operation. Forty-four reviews were added. Seven papers explicitly attributed a named normality test to Prism and two described normality testing alongside other software. Graphing, model fitting and outlier detection have separate entries in the paper crosswalk.
[Command and reporting limits](../column-normality.md) · [Paper crosswalk](prism-columns/SOURCE-ROLES.json) · [Worked comparisons](prism-columns/QUALIFICATION.json) · [Reference recovery](prism-columns/REFERENCE-GCS.json)

Removing the seven Prism build and validation entries increased free space by 760,283,136 bytes (760 MB). Both versioned reference workbooks were read back in full through the authorized Linux host. [Cleanup receipt](prism-columns/CLEANUP.json)

The preceding native command, `scarches-transfer`, computes cell labels and Euclidean uncertainty from shared latent coordinates. On a public PBMC control it matched all 9,100 neighbor identities and 840 label calls from the paper-cited scArches source. P083 used these uncertainty scores. P085 and P093 used scArches for model mapping and have separate classifier requirements.
[Command, warnings and three reviewed paper roles](../scarches-transfer.md) · [PBMC comparison](scarches-transfer/QUALIFICATION.json)

The scArches build and validation cleanup recovered 1,398,935,552 bytes (1.40 GB). The complete PBMC reference generation was read back before removal. [Cleanup receipt](scarches-transfer/CLEANUP.json) · [Reference restore](scarches-transfer/REFERENCE-GCS.json)

DEPICT v1 rel194 added one upstream family. P074 used gene-set enrichment,
P162 used tissue and cell-type enrichment, and P035 reused DEPICT-derived
annotations. The original and packaged software controls covered 10,968
gene sets and 209 tissue or cell-type terms on 49 public LDL loci. The
unseeded random sampling produces measurable differences in P values and
FDR bands. The private Linux runtime is available through Pageant SSH.
The 510 reference files for the LDL example and 249,225 additional reference files have fully verified GCS generations. Of 509 released background directories, two are empty and six more have fewer than the required 450 tables. Workflows that use the optional GTEx pilot profile need three files from outside the release.
[Additional reference recovery](depict-rel194/ADDITIONAL-REFERENCE-GCS.json)
[Commands and warnings](../depict-tools.md) · [Observed comparisons](depict-rel194/QUALIFICATION.json) ·
[Reference recovery](depict-rel194/REFERENCE-GCS.json)

DEPICT cleanup recovered 21,018,750,976 bytes (21.02 GB) across Windows and Linux. The private Linux installation retains the provider, source, example and release manifest. Restore the pinned data generation before running the LDL example again. [Windows cleanup](depict-rel194/WINDOWS-CLEANUP.json) · [Linux cleanup](depict-rel194/LINUX-CLEANUP.json) · [Earlier upload-cache cleanup](depict-rel194/REFERENCE-CLEANUP.json)

Run `python -B tools/literature/bedtools_genomecov_catalog.py` to verify the current
catalog and all 1,022 checksum entries. The preceding 2,199 primary reviews
survive byte for byte.

The preceding addition was one GCTB polygenic scoring family with three reviewed
uses. P140 reports version 2.05beta for educational-field weights. P141 uses
annotated SBayesRC for common-variant weights and P240 uses SBayesR for the
major-depression score. The latter papers leave their editions unspecified.
The paper browser displays the reported edition and the available runtime for
each. All 2,100 reviews preceding the GCTB checkpoint were preserved.
[Paper-level records and warnings](omics-2023-2026/gctb-scoring-coverage.json)

**Where to resume.** Bowtie 2 (28), Leiden (26), BCFtools (26), GATK (24), FastQC (22) and Louvain (16) account for 142 of the 410 remaining reviews. Among reviewed BEDTools uses, whole-feature exclusion recurs in P013, P046, P113, P124, P133 and P187. P047, P065 and P067 need genome window generation. P053 and P223 use multicov alignment counts. These are distinct from the delivered genome-wide depth operation. Within SAMtools, P146 needs on-target depth with explicit base- and mapping-quality criteria, P036 needs template-coordinate sorting, P108 needs paired FASTQ export and P159 needs reference-aware CRAM conversion and indexing. For LDstore, the remaining GWAS operation is generation of regional dosage LD with study-matched variant and sample selection. P136 supplies an archived BGEN-to-BCOR command.

For Prism, P038 reports ROUT outlier screening at Q = 1% and P145 names ROUT alongside other rules. Qualify the robust fit and multiple-testing procedure before using ROUT. P133’s two-phase binding fit also remains open. The [paper crosswalk](prism-columns/SOURCE-ROLES.json) records the available method and the missing inputs or operations for each paper. For P083, the scPoli atlas mapping and Mahalanobis uncertainty remain open. Verify the saved-reference model provenance for the three Alzheimer’s queries and the historical popV model ensemble before claiming study-specific results.
For DEPICT, the P035 annotation files, study-specific locus construction and
P074's downstream clustering remain open. P105's GCTB 2.0 SBayesS
genetic-architecture analysis needs separate qualification. The nf-core
workflows that need container UID mapping still require a Linux host where
that mapping is permitted. Pageant SSH provided working access to the approved
GCS prefix. On December 2 all five pinned nf-core Hi-C control objects were
read in full again. Each matched its generation, byte count, SHA-256, MD5 and
stored CRC32C. [Object generations and restore notes](../../tools/literature/nfcore_hic210/REFERENCE-GCS.json)
Keep WSL disabled. Skip Cell Ranger, keep
MaxQuant runtime analyses skipped and pending. The user approved FINEMAP 1.3.1 and 1.4 for private academic use.

## GCTB sparse SBayesR and annotated SBayesRC

P140’s Zenodo code archive and the pinned GitHub script contain the same sparse
SBayesR command. The authors fit ten educational fields by chromosome using
GCTB 2.05beta, the UKB 10k HapMap3 banded reference, four mixture components
and 10,000 iterations. The archived code identifies the command and reference
that the primary-text extraction left unspecified. Use
`org.jlinalg.cli.GctbSparseToolsCli` for the sparse fit with a prepared summary.
[Source manifest](gctb205-sparse-validation/P140-SOURCES.json) ·
[Commands, required inputs and scoring limits](../gctb-sparse-tools.md)

**Warning.** On the complete public chromosome 22 LD reference and simulated
summary, five trace rows have a mixture-count total one below the 16,734 fitted
SNPs. The full-fit check fails. The explicit weights-only mode retains the
original trace, lists each deficit, and verifies all SNP estimates against the
posterior samples. The archived paper code omits its summary-preparation and
weight-concatenation helpers. The software controls do not use Lifelines data.

Both chromosome 22 reference files have verified GCS generations. The native
LD product read all 31,103,176 entries and agreed with an independent
calculation on every one of the 16,734 output values (maximum absolute
difference 1.802 × 10⁻¹³).
[Restore receipt](gctb205-sparse-validation/CHR22-GCS.json) ·
[Operator check](gctb205-sparse-validation/LD-PRODUCT.json)

Independent original fits, packaged runs and fresh replays had identical
scientific files on the public chromosome 22 control and all 22 synthetic
chromosomes. The latter retained 5,588 SNPs including 1,870 reversed allele
pairs. Windows verified both saved runs and rejected altered weights and
suppressed warnings. [Linux qualification](gctb205-sparse-validation/QUALIFICATION.json) ·
[Windows checks](gctb205-sparse-validation/WINDOWS-CHECKS.json)

After sparse workflow commit `8b504c60` reached GitHub main, cleanup removed
50 temporary build and software-test targets. Measured free space increased
by 2,989,641,728 bytes. The exact Linux runtime and reusable binding remain
available. Restore LD using the two verified generations in the reference
receipt. [Linux cleanup](gctb205-sparse-validation/LINUX-CLEANUP.json) ·
[Windows cleanup](gctb205-sparse-validation/WINDOWS-CLEANUP.json)

P141 used annotated SBayesRC to obtain common-variant weights. Its reported
GCTB edition is unknown. OmicsMatic offers GCTB 2.5.5 for this scoring operation
with `org.jlinalg.cli.GctbRcToolsCli --fit-weights`. The matched chromosome 22
control covers 15,878 GWAS SNPs, 26 LD blocks and 378 people. Of those SNPs,
8,480 have a printed zero effect and positive posterior inclusion probability.
[Command guide](../gctb-rc-tools.md) · [Independent tutorial check](gctb255-validation/TUTORIAL-CHECKS.json)

The upstream command, packaged scoring run and fresh replay produced identical
bytes for all five scientific outputs. Windows verified the saved run with the
same JAR and rejected changes to the last SNP, its PIP, the recorded result
scope and the undefined-SD warning. All three focused Java regression tests
passed. [Linux qualification](gctb255-validation/QUALIFICATION.json) ·
[Windows checks](gctb255-validation/WINDOWS-CHECKS.json)

**Warning.** The original provider returned an undefined SD for
`AnnoCondProb_p4 / Intercept`. The strict full-fit command returns exit 2.
The weights-only mode reports the affected estimate and checks the entire SNP
output. Exclude the undefined estimate from annotation inference. For a
missing or disallowed runtime, skip the dependent analysis (exit 3).

The reusable matched LD bundle has a verified generation in the approved GCS
prefix. Restore the exact generation and check the archive before extraction.
The Linux Pageant connection has working GCS access. The installed 2.5.5
executable is retained in the private Linux workspace under
`~/.cache/omicsmatic/gctb255-rc-20261202/provider/gctb`.
[Reference and restore record](gctb255-validation/LD-GCS.json)

After implementation commit `735d2dd3` reached GitHub main, cleanup removed
23 Linux and seven Windows targets. The deleted files totaled 1,386,852,376
bytes and measured free space increased by 1,402,675,200 bytes. The cleanup
checks preserved the required runtime, 45 unrelated outer files, seven
worktrees and four protected older files. [Linux receipt](gctb255-validation/LINUX-CLEANUP.json) ·
[Windows receipt](gctb255-validation/WINDOWS-CLEANUP.json)

The three scoring roles above now contribute one upstream family to the
canonical inventory. Historical author-cohort reproduction remains open.

## Earlier SBayesR and Azimuth checkpoint

At the preceding checkpoint, `tools/literature/azimuth_workflow_catalog.py`
recorded 209 scoped families (38native,
171upstream),2100 reviewed uses/651 pending,228 missing labels. All250 frozen
papers,456 labels/495 providers/2751 observations and all2100 existing review
bytes remain unchanged. Azimuth adds one upstream family and zero new reviews.
See [commands and warnings](../azimuth-tools.md), [catalog scope](../azimuth-catalog.md)
and [complete observed qualification](azimuth051-runtime-validation/QUALIFICATION.json).

All six original whole-query jobs passed: PBMC counts31021cells, liver counts
272867cells and PBMC trusted Seurat-object31021cells, each with fresh original
replay. All exported numeric values/axes/labels match; serialized opaque RDS
pointers/timestamps remain separate. Native audits scan29251468 score entries,
1463720 label/maxima and1696295886 other numeric entries. Three entire production
bundles pass the identical245765615-byte JAR on Windows,
SHA256e69258ad76f7914b88ca8921037ca97ebd396016d35bf86c945b8e5f770b72e6.
Five native JUnit tests,132 Matrix operator cases/4576 score cells plus12 which.max
edges,15 packaged marker/setup/refusal commands per OS, six actual prerequisite/
capacity/preservation refusals and six final-population corruption refusals pass.
Operator fixtures match Matrix1.7.5 and1.7.6; they do not execute whole TransferData.

The exact permitted private native Linux runtime remains at
`/home/joehanesr/.cache/omicsmatic/azimuth051-20261202`:
R4.6.2,Azimuth0.5.1,Seurat6.0.1,SeuratObject5.4.0,GSL2.8;44330 bound provider files,
13 links,5060967031bytes. Keep required runtime and shared libraries unchanged.
Use the authorized Pageant SSH to joehanesr@35.245.68.177, host key
SHA256:fQeg3EWYkT6vacNsvueGDKkhkVynxDB5rxXAIRu8f5w. Do not reopen local Google
sign-in or enable WSL. No installed private runtime payload was exported.
All15 public reusable reference objects have exact-generation full SHA256/MD5/CRC
GCS readback under `gs://fhs-data/joehanes/omicsmatic/`; restore notes and precise
URIs/generations are in the three REFERENCE-GCS receipts and command guide.

**Warnings and required actions:** Missing/forbidden or unsupported provider,
input profile or homology-network permission:SKIP3/exit3; skip dependent analysis
and supply permitted prerequisites separately. Original RunAzimuth needs explicit
`allow_reference_network:true`; locked pre/post reads do not authenticate the
intervening wire bytes. Analysis never installs software. Invalid data, integrity,
capacity, process or numerical failure:FAIL2/exit2, no admitted prefix. Read outer
WARNINGS.md/FAILURE.json, worker/session original stderr and original warnings;
fix the cause and retry NEW paths with complete populations. Require outer
COMPLETED.json plus identical-producing-JAR verification. Never patch namespaces,
repair identifiers/values, downsample or silently switch editions/providers.

The original explicit constructor records21 liver underscore/pipe-to-dash feature
changes, no collision and every numeric CSC slot/cell unchanged. Trusted Seurat
input bypasses construction. Preserve model L1 classes8(PBMC)/9(liver), distinct
from portal7/8. All1246 marker rows/125classes/fivelevels, short9/9/8 lists, repeated
genes and literal spellings remain; no alias repair/enrichment/background is
supplied. All three author Azimuth/reference/panel editions remain unreported;
adjacent Seurat4.4.0 is not an Azimuth version. Manual labels, decontamination,
Harmony, merging/exclusions, proportions and overlap/enrichment remain separate.
Native checks do not independently fit anchors/SCT/homology/UMAP or invent the
unavailable anchor-to-reference binding. Hashes are integrity, not execution
authentication. Whole upstream package/author recipes/biological validation and
full goal are not complete. First-attempt source-constructor refusal remains
historical, with zero credit for that successful PBMC prefix.

Catalog admission, all14 preservation tests, full250-source replay, all1015
checksums and desktop/mobile rendered warnings passed. The exact selected source
was published nonforce to robbyjo/OmicsMatic main at
`b3cc6f1269e5eb9c29d07c640d6b8eca85708ade` (authenticated robbyjo).
Development literature reports remain excluded by pages.yml; no release/tag.

**Per-feature cleanup is complete.** Linux removed24 explicitly bounded targets,
59617042486 logical bytes, with59620179968 measured free-space gain. Windows
removed34 targets,23425361205 logical bytes, with23454728192 measured gain.
Combined measured gain for final cleanup:83074908160bytes (83.1GB decimal), in
addition to the earlier intermediate cleanup. Read
[Linux receipt](azimuth051-runtime-validation/LINUX-FEATURE-CLEANUP.json) and
[Windows receipt](azimuth051-runtime-validation/WINDOWS-FEATURE-CLEANUP.json).
All obsolete Azimuth compiler outputs, portable control copies, complete original
software-control runs, test/browser outputs, download caches, extracted query
stages and inactive reference copies named in those receipts were removed.
There are no active Azimuth mapping jobs. No process was stopped. All15 GCS
reference generations were rechecked against prior complete readback before
retirement; every local selected reference byte matched. Required private
R/GSL and shared libraries remain unchanged, with full bound44330-file inventory
verified before/after. Retain runtime/locks, small unique setup/SSH source helpers,
frozen primary XML cache, all45 outer tracked edits, seven worktrees and four
protected older files. No software outputs were archived as study evidence.
Rebuild published source and restore exact generation-pinned references to NEW
paths to rerun; actual user-study producing JARs/results remain distinct.

**Active family: GCTB/SBayesR/RC implementation, still unadmitted.** Read
[exact remaining work and warnings](../gctb205-pending.md). The complete250-XML
census verifies three current R/RC memberships and a separate missed SBayesS
use in P105; no reviews, observations or family are admitted. P140 reports
GCTB v2.05beta_Linux; raw near-name null stays unchanged. P105 reports2.0;
R/RC/S operations and author editions must remain distinct.

Native `GctbPosteriorSamples` is implemented and component-qualified:170
unchanged C++ sparse-operator cases,57570 cells,22138 records,11925 statistics,
three passing JUnit tests and actual-JAR documented example. Read
[NATIVE-SAMPLES-QUALIFICATION.json](gctb205-source-audit/NATIVE-SAMPLES-QUALIFICATION.json)
and [API/limits](../gctb205-native-samples.md). Three dense negative-zero signs
are absent from the sparse stream; NaN payloads are not compared. Whole-record
tail deletion/chain completion and SNP-column/LD binding cannot be proved by
that stream. RC's separate original PIP is not empirical nonzero probability.
The native helper alone grants no model, family or review credit.

Private original2.05beta provider:
`/home/joehanesr/.cache/omicsmatic/gctb205-20261202`, executable SHA256
feab142dccf914a992ad832c8111bc74980ee15d8b8861ae17c86023cff2fe7d.
Its MIT source archive/33 files are locked. Invalid `--help` returns0 plus a
normal finished footer while emitting an error: require semantic/error and
complete-output gates. Shared libraries and WSL remain unchanged.
All eight original tutorial references and60 complete derived reference files
have exact GCS generations/full SHA256/MD5/CRC32C readback under the approved
prefix; see TUTORIAL-REFERENCE and TUTORIAL-DERIVED-REFERENCE LOCK/GCS receipts
in gctb205-source-audit. Derived files total79259681bytes. Restore exact
`URI#GENERATION` objects to NEW paths and verify every SHA256/size. Source URLs
on derived entries identify derivation code, not direct payload downloads.
No installed runtime/library or model-fit traces were exported.

The unchanged tutorial chunks ran on all378 subjects; original MAF>=0.01
selection retained15878/excluded60 of15938 SNPs. Separate private control-only
BEDMatrix2.0.4/crochet2.3.0 setup preserved R/Azimuth/system providers. Original
sparse/block/eigen LD and explicit summary imputation completed. No manual
subsampling/repair occurred. See TUTORIAL-PREPARED-INPUTS/TUTORIAL-LD-PREPARED.
Six independent model attempts include five failures: negative-variance sparse
R/robust R, incomplete-summary eigen R/RC memory-corruption aborts, and imputed
RC zero-SNP-effect failure including original restart. Only imputed R-eigen
completed; crashes' root cause is not established. Retain ORIGINAL-CONTROL-ATTEMPTS.

Standalone `org.jlinalg.cli.GctbToolsCli` now runs/binds/verifies/replays the
qualified one-thread/single-chain/default-prior/scaled R-eigen profile only.
Read [commands and prominent recovery actions](../gctb-tools.md) and
[qualification](gctb205-source-audit/R-EIGEN-WORKFLOW-QUALIFICATION.json).
Final245832639-byte JAR SHA256
6ab6a2794f8a2cc183e0db6eefd0fed464f32350ddff06f6d4cb246b40aedd12:
complete original production plus fresh replay, all7 scientific files and3
native files byte-identical; all7 scientific files also match the independent
original baseline. Per job:15938SNPs/26blocks/4781400 sampled cells/1696155
sparse records/186000 full-iteration parameter cells/79690 final numeric values.
Windows identical-JAR portable verification,7 JUnit tests,5 actual Linux
prerequisite/profile/input/capacity/owned-timeout refusals and6 native corruption
refusals after test-only hash resealing pass. One dense omitted negative-zero
sign remains unrecoverable; raw tokens remain captured. Parameter summaries,
LD decomposition, convergence and biology are not independently validated.

The RC scoring workflow and its remaining numerical limitation are documented
above. Qualify sparse R/source exclusions and review three existing paper
memberships before guarded family/catalog admission. SBayesS2.0 recovery is
separate. Keep current209-family authority and all prior reviews/raw fields.
The R component is published at36d7c41cd9a1486c8d75846e89c966ac14962bdd;
**per-component cleanup is complete**, with receipts published next. Linux
removed25 bounded targets/1653722325 logical bytes/1655590912 measured free
gain; Windows removed21 targets/1002518333 logical/1031540736 measured gain.
Combined measured recovery2687131648bytes (2.69GB decimal). Read
[Linux receipt](gctb205-source-audit/R-EIGEN-LINUX-CLEANUP.json) and
[Windows receipt](gctb205-source-audit/R-EIGEN-WINDOWS-CLEANUP.json).
All compiler/JAR/test/control copies and inactive local references are removed;
do not expect `build/tool-audit-974/project-build` or previous remote control
paths to exist. Rebuild source and restore exact GCS generations to NEW paths
for further work. Required GCTB executable/libraries, source/fixtures/metadata,
small unique local helpers,45 outer edits, seven worktrees and four older
protected files remain unchanged. No process stopped; no user study data were
involved. Whole GCTB/250-paper work remains active and incomplete.

The previous minfi feature cleanup below is complete and must not be repeated.
Old PID snapshots in historical checkpoints never authorize process actions.

**Current nf-core host warning (2026-12-02):** the authorized native Linux host
has no existing Apptainer/Singularity/container engine or Nextflow, and its
unmodified `unshare --user --map-root-user true` probe fails with
`write failed /proc/self/uid_map: Operation not permitted`. Runtime installation
and dependent analyses are SKIP3 on this host; no software was installed or
security policy changed. Use a permitted host such as the validated Ubuntu22.04
runner profile, retaining exact runtime/source/image contracts. Keep WSL disabled.
See [actual capability report](nfcore-container-setup-validation/HOST-PROBE-20261202.json).
This adds no family/review credit and does not invalidate earlier passing controls.

The FINEMAP license decision recorded at this earlier checkpoint was superseded by approval for private academic use of 1.3.1 and 1.4.
Cell Ranger/ARC remain excluded; MaxQuant runtime stays skipped/pending. No new
license or sign-in question is pending. No release/tag or development literature
Pages publication is part of this work. Prior minfi cleanup below is complete
and must not be repeated. Earlier checkpoints below are historical.

---

# Current checkpoint: qualified minfi preprocessing and catalog admission (2026-12-02)

The full250-paper goal remains active and incomplete:208 scoped families
(38native,170upstream),2100 reviewed uses,651 pending and229 missing labels.
Authority is now `tools/literature/minfi_workflow_catalog.py`, extending the
intact207-family BOLT predecessor. The transition appends three minfi reviews,
preserves every2097 earlier review, leaves456 labels/495 providers/2751
observations unchanged and verifies all1012 checksum entries. The original
cohort/window remains frozen; do not refresh it. Native helper components earn
no additional family credit.

**Complete scoped original minfi preprocessing is qualified.**
[Trial46816450796](https://github.com/robbyjo/OmicsMatic/actions/runs/46816450796)
finished successfully at source0fdebb906880f1ccc4a70fccea593cb7bfd49d30.
All six profiles passed production and fresh replay on every original array:
raw, Noob, Illumina-control, quantile, functional and Noob-then-quantile;
24 original jobs,12 replay pairs,628503570 scanned assay cells and132308334
native accessor comparisons, maximum absolute difference3.56e-15. All12 actual
producing-JAR portable verifications passed. Every six-array450K/three-arrayEPIC
cohort is complete. Original EPIC genomic profiles output865859 probes after
source mapping from866836 raw probes; output populations are explicit.
[Qualification](minfi140-runtime-validation/QUALIFICATION.json) binds actual
R4.1.3/minfi1.40, runtime/dependency identities, every original/native result,
source warnings and the actual producing JAR/classes/resources.

Use standalone `org.jlinalg.cli.MinfiToolsCli`; the shared root dispatcher does
not expose minfi-tools. The245707616-byte producing JAR has identical observed
Windows/Linux SHA256bb803103b13965660e0c9e6e1c6fecbd70a52c580b85af9041607f29681d82bb.
All9 local selected JUnit tests,12 full-matrix contracts and14 catalog
preservation/refusal tests pass. The six complete original profiles use unchanged
source with the explicitly supported serial preprocessCore1.56 build. Keep local
WSL disabled; no host shared R library is modified. Read
[commands/actions](../minfi-preprocessing.md), [catalog roles](../minfi-catalog.md)
and the [full frozen250-XML census](minfi140-source-audit/SOURCE-REVIEW.json).
No release or development-literature Pages publication was requested or made.

**Warnings and remaining scope:** source embedded-NUL IDAT and inferred-sex
warnings and all NA/NaN/Inf values remain unchanged. Upstream warns that
preprocessQuantile has only been tested with preprocessRaw. Passing the explicit
Noob-to-quantile chain qualifies literal execution/replay, not its statistical
suitability or the unreported P086 quantile function. Review method choice.
P086 reports1.40.0/Noob; P173/P185 editions/options remain unreported. Preserve
P185's literal low-detection-P removal p<0.001. All author QC recipes, historical
build flags and biological/whole-paper reproduction remain open. P092's minfi
citation supports separately named bumphunter1.36 matchGenes and earns no minfi use.
Missing/forbidden prerequisites: SKIP3/exit3 and skip dependent analysis.
Data/integrity/process/capacity/numerical errors: FAIL2/exit2, no completed prefix.
Read outer WARNINGS.md/FAILURE.json and original stderr; correct the cause using
NEW paths, whole-cohort resources and an exact permitted provider. Analysis
never installs or downloads. Actual study outputs must retain their producing JAR.

[Threaded trial4](minfi140-runtime-validation/FAILED-ATTEMPT-4.json) passed12
raw/Noob/Illumina jobs but failed all six other cohort/profile pairs with
pthread_create error22. It earned no family/review credit. The supported serial
build is an explicit new-analysis choice, not silent fallback or inferred author
flags. Earlier trials stopped at DESCRIPTION reading, setup tmpfs execution and
original package-link inventory. All original failure semantics remain recorded.
No runtime payload was exported to GitHub: automatic approval review rejected
that export, so validation used fresh isolated setup and metadata-only artifacts.

All seven complete reusable reference archives remain generation pinned in
`gs://fhs-data/joehanes/omicsmatic/references/minfi-1.40.0/bioconductor-3.14/`,
with full SHA256/MD5/CRC readback in the maintained REFERENCE-GCS.json. The
redundant SSH reference stage was removed after verification, recovering551718912
measured bytes. Prior intermediate cleanups recovered1888256+6598656 measured
Windows bytes and retired the four superseded metadata artifacts. Their exact
paths/recovery/preservation are in the reference and intermediate cleanup receipts.
After publishing the implementation/catalog at92ec08372f7ff1708427a8dbb90fa09a68c1f19c,
feature cleanup removed57 explicit targets/14815 files,
1019435168 logical bytes and1050218496 measured D-drive
free-space gain. This includes obsolete compiler/test/dependency copies, the private
browser runtime, extracted artifact, ZIP, logs, draft copies and cleanup controls.
The successful metadata artifact15576232935 was retired (1390223 compressed bytes)
with204/fresh404 verification after its canonical results were published. Read the
[feature cleanup receipt](minfi140-runtime-validation/FEATURE-CLEANUP.json).
Only ten small unique source/restore helpers remain in tool-audit-972 (60592 bytes).
All protected older runtimes/JARs, actual paper XML inputs, original scientific
inputs, seven worktrees,45 outer tracked changes and unrelated jobs remain intact.
No local validation job remains active. The next feature may now start.

Continue the full goal after feature cleanup. Prioritize high-impact eligible
missing workflows and source reviews; the broader nf-core family remains open
despite its qualified Hi-C graphs. FINEMAP/LDstore, Azimuth and DEPICT each have
three frozen-paper uses; check their complete source roles and runtime terms
before choosing the next integration. Implement straightforward Java methods
where source compatibility can be established. Cell Ranger/ARC remain excluded;
MaxQuant runtime analyses stay skipped/pending. Keep prominent warnings/remedies
for every unavailable, failed or restricted analysis.

## Previously qualified native prepared-value component

Source commit `a25b040eddce7afdb19cc0cf00837595f5319634` adds the public Java
`org.jlinalg.omics.methylation.MinfiValues` API and a runnable Java example.
It implements prepared-intensity beta/M/CN arithmetic, stored RatioSet assay
precedence, source logit/inverse-logit and detection probabilities from already
computed channel medians/MADs. It preserves NA versus NaN, signed zeros,
infinities, raw-M versus beta-derived-M differences and original overflow.
See [the API guide](../minfi-native-values.md), [qualification](minfi-values-validation/QUALIFICATION.json)
and [warnings/actions](minfi-values-validation/WARNINGS.md).

All3747 original minfi1.58 reference cases pass14298 numeric/marker comparisons:
3456 intensity cases,15 transforms,168 assay-presence cases and108 detection
cases. All5 Java tests pass on Windows, compiled for Java17 under JDK21. All5
native class files match the assembled245658696-byte JAR, SHA256
bcb03d27001caf94bb2f75567271498cbb62a63b7f1d1ddfff227127f6a32ed6.
The actual packaged Java example also passes. The original reference ran on the
user-authorized SSH host with unchanged shared minfi1.58.0/R4.6.2; nine selected
method/helper ASTs match the archived1.40.0 source exactly. Original method NaN
warnings and reference-preparation coercion warnings remain explicit. The initial
native CDF missing-marker mismatch was caught and corrected without changing
any numeric fixture. This is no IDAT, normalization, manifest, whole-package or
biological reproduction claim. No compiled development JAR is a release.

**Historical modern-R runtime failures:** both actual minfi1.40 installs failed before analysis
because GenomeInfoDb no longer exports the required Seqinfo class. Windows
used R4.6.1/GenomeInfoDb1.50.0; the SSH host used R4.6.2/GenomeInfoDb1.48.0.
Do not repeat those combinations, silently substitute1.58, patch namespaces,
or update shared R libraries. Existing shared1.58 remains intact. The exact legacy R4.1.3/Bioconductor3.14 supported-serial profile is now
qualified above. These modern-R combinations remain unsupported; do not infer
modern-edition or shared-host deployment qualification. The remote host has no
Docker, Podman or Apptainer on PATH; do not infer availability. It has96 logical
CPUs with other live work; reference checks used nice15 and single-threaded BLAS.
Keep unrelated jobs intact. The private reference stage
`/home/joehanesr/.cache/omicsmatic/minfi-reference-20261201` is now removed after
publication and verification of all four frozen tables and both maintained R
reference scripts. Only four small unique private source helpers remain under
`build/tool-audit-971`; its compiler outputs, JAR, failed R installation, download
cache, duplicate reference tables, extracted upstream copies and logs are gone.

## Next work toward the full goal

1. Finish a real minfi preprocessing adapter using complete IDAT/cohort and
   manifest inputs, with original Noob, control/background, quantile and
   functional-normalization choices. Reuse the native value API for appropriate
   full-output checks; it does not independently refit normalization. Store
   reusable array manifests, annotations and software-control references in the
   approved GCS prefix, with full exact-generation readback before local removal.
   P086
   reports1.40.0/Noob. P173 has separate450K background/control and EPIC quantile
   roles with no reported edition. P185 selects functional normalization over
   quantile and literally says to remove detection P<0.001; preserve that
   contradiction pending the author recipe. No source reviews were admitted yet.
2. Continue consolidated nf-core branch admission. Current source checks mostly
   match historical ChIP/ATAC and RNA scientific components; differences include
   CLI wiring and the shared container-set extension. Historical source pins
   must not be refreshed indiscriminately. EAGER's maintained capture controller
   still lacks a positive qualified execution; its historical SIF pins refer to
   the removed Linux environment. Qualify exact restoration or a distinct
   explicit provider without recreating local WSL. Its screening/ancestry roles
   and complete FASTQ/BAM contracts remain open. Both full current-source Hi-C
   controls are already complete; do not repeat or re-credit them.
3. Keep the full456-label/495-provider/2751-observation cohort in scope; prioritize
   high-impact missing tools and remaining654 semantic reviews. Cell Ranger/ARC
   remain excluded, MaxQuant/Andromeda/MaxDIA pending with runtime analyses
   skipped, and FINEMAP's additional terms unanswered. GATK3.8 acceptance does
   not establish GATK3.5 permission. No release/tag or development Pages rollout.

Preserve the outer45 tracked edits, all7 worktrees, four protected files,
GenomicDeepSHAP/Cluster-Buster/GWAMA runtimes and credentials. Use
`build/tool-audit-955/publication.py preserve`. Mandatory minfi component cleanup
is complete:35 local generated targets/33340 files,1476294191 logical bytes,
and1529741312 measured D: bytes recovered. The own remote stage contained19
files/713132 logical bytes; measured remote recovery was778240 bytes. Volume
measurements include unrelated concurrent activity. See [local cleanup/recovery](minfi-values-validation/CLEANUP-20261201.json)
and [remote cleanup](minfi-values-validation/REMOTE-CLEANUP-20261201.json).
Source, committed fixtures, scoped qualifications and failure summaries remain.
No build-output archive or release was created; the development JAR was removed
as disposable software output after its packaged checks and publication.

The preceding checkpoint below is retained history.

---

# Current checkpoint: GCS-backed complete Hi-C controls (2026-12-01)

The full 250-paper implementation goal remains incomplete. Catalog totals are
unchanged: 207 scoped families (38 native, 169 upstream), 2097 reviewed uses,
654 pending source uses and 230 missing labels. No nf-core family credit has
been added by reference preparation or a running validation job.

The user authorized Pageant SSH to `joehanesr@35.245.68.177` and the reference
prefix `gs://fhs-data/joehanes/omicsmatic/` (literal `joehanes`). The trusted host
key was verified. Existing host GCS authentication was used privately; no keys,
tokens or GCS credentials were exported to GitHub. All five complete upstream
Hi-C control files were uploaded create-only, independently read back in full at
their exact generations and checked against the immutable source lock. See
[the complete control scope and restore notes](../nfcore-hic210-current-controls.md)
and `tools/literature/nfcore_hic210/REFERENCE-GCS.json`.

**Both complete current-source Hi-C controls passed.**
Producing source commit: `9ddb16ceee79678435d17f9f2a1c6db8a4c54539`.
[Run46757425156](https://github.com/robbyjo/OmicsMatic/actions/runs/46757425156)
succeeded on both isolated Ubuntu22 jobs: HindIII/both TAD callers (79 tasks),
and Arima/HiCExplorer/MAPQ10 (77 tasks). Each processed the complete 236-contig,
11375394-base reference and full1.5-million-pair declared control cohort.
Native checks covered269530 raw pixels/69272 bins across both controls. All26
native Java tests passed per job. Both sessions passed native verification after
original engine/source/runtime/reference paths were moved away. Producing JAR:
245650724 bytes, SHA256b23e33e804c5824fd2ec5c64dd0986461e79788474e2aed16f400fc90cc5684d;
100 relevant freshly compiled classes matched it exactly.

[Qualification](nfcore-hic210-current-validation/QUALIFICATION.json) pins54
source/fixture files and retains the complete scoped audit summaries. Run
`python -B tools/literature/nfcore_hic210/verify_qualification.py` for a fast
saved-claim/source consistency check; it does not rerun original fits.
The complete original graphs include balancing, multiresolution, compartments,
distance decay, selected TAD calls and QC, while native numerical coverage is
limited to complete inputs, classification/pair projections and selected raw
Cooler maps. Missing weights remain explicit. This is yeast software control,
not P228 GRCh38 replication, independent biological samples, independent
balancing/TAD/compartment refits or whole-family admission.

[The first attempt](nfcore-hic210-current-validation/FAILED-ATTEMPT-1.json)
(run46756277897, sourcebc41b1e7) failed before original graph execution because
the harness repeated one FASTQ path within a sample. The unchanged typed adapter
correctly rejected it. The corrected harness supplied a distinct full verified
copy for the duplicate technical library, preserving every original byte and
science field. Do not erase or recast that failed attempt as successful.

The obsolete local Google sign-in attempt had no saved account. Its unused SDK,
archive and verified local reference copies were removed after publication;
647352320 bytes of measured local free space were recovered. Only the exact
private SSH reference-staging directory was removed, recovering 63856640 measured
bytes there. GCS generations were rechecked before removal. See
[cleanup and exact restoration commands](nfcore-hic210-current-validation/REFERENCE-CLEANUP-20261201.json).
Outer45 tracked edits, all7 worktrees, four protected files, required runtimes,
credentials and unrelated jobs remain intact. Volume measurements include
unrelated concurrent activity. Mandatory cleanup is complete. After scoped qualification publication, the four
own terminal CI metadata artifacts (183130 bytes) were deleted and freshly
confirmed404. Local cleanup removed27 generated targets/227 files (711480
logical bytes), with a1036288-byte measured D: gain. Combined with the earlier
reference/auth cleanup, measured local recovery was648388608 bytes; remote
reference staging recovery was63856640 bytes. See [development cleanup/recovery](nfcore-hic210-current-validation/CLEANUP-20261201.json)
and [artifact retirement](nfcore-hic210-current-validation/ARTIFACT-RETIREMENT.json).
Only four small private source helpers remain under `build/tool-audit-970`;
ZIPs, test/validation outputs, logs and observation metadata were removed. No
build-output archive was created. Required runtimes and protected existing
producer/dependency files remain at their original paths.

Next, continue source-compatible nf-core branch
qualification toward a consolidated family admission and the wider 250-paper
goal. Existing wrappers and prior source-role reviews must not be re-credited.
No release/tag or development literature Pages publication is requested.

The preceding checkpoint below is retained history.

---

# Current checkpoint: reproducible nf-core container provider (2026-12-01)

The full 250-paper implementation goal remains active. The current catalog is
250 frozen papers,456 named labels,495 provider definitions and2751 observations:
2097 reviewed uses,654 pending,207 scoped families (38 native,169 upstream),
230 missing labels and6 remaining method overlaps. The current authority is
`tools/literature/bolt_lmm_workflow_catalog.py`, with1009 checksum entries. Earlier
counts and instructions below are retained history.

The qualified BOLT-LMM workflow and its three source-role reviews are admitted.
Its complete9-job original control covers37385 rows; the three raw near-name
editions remain null, with supporting2.1/2.3.4 provenance kept separately. See
[the catalog scope](../bolt-lmm-catalog.md). Do not re-credit its native audit
helpers or repeat its already completed catalog transition.

A new Java-exported kit reconstructs the exact private Apptainer1.5.5-1 provider
already required by the nf-core adapters. Producing source commit:
`80bb31ab7151d013bb312cb48df8abd8e519a333`. See
[setup and required actions](../nfcore-container-setup.md),
[qualification](nfcore-container-setup-validation/QUALIFICATION.json), and
`python -B tools/literature/nfcore_container/verify_qualification.py`.

The observed Ubuntu22.04 runner reproduced all350 entries, including281 regular
files/163798052 bytes. Independent GNU SHA256 checked every original file. All11
packaged controls passed (6 positive,2 SKIP3,3 FAIL2);12 Python tests and2 Java
export/no-overwrite tests passed on both Linux jobs. Windows also passed actual
JAR export and standalone read-only planning. The kit uses the unchanged upstream
installer, an exact RPM,22 fixed dependency RPMs and9 captured repository
responses; it never resolves newer packages from a live directory listing.

**Ubuntu24.04 observed restriction:** unprivileged mapping failed with
`unshare: write failed /proc/self/uid_map: Operation not permitted`. Preparation
correctly returned SKIP3 before runtime installation; that job and the overall
CI run remain recorded as failures. Use an approved namespace-capable host,
such as the validated Ubuntu22 runner profile, or keep dependent analysis
skipped. No local WSL, host-security change or version substitution is allowed.
This is prerequisite qualification only: no source-image execution, omics
analysis, whole nf-core family or additional catalog/review credit is admitted.

## Next work toward the full goal

1. Continue higher-impact nf-core execution qualification on an allowed Linux
   host. The new setup kit removes the old runtime-reconstruction gap. Prepare
   the exact source/Nextflow engine and every image separately, then exercise the
   current typed workflows. For Hi-C2.1.0, the14 locked images total2150473852
   bytes; image namespace health and the full graph still need their own checks.
   The existing Hi-C control used the complete500000-pair yeast reference,
   HindIII, both TAD callers and `hicpro_maps=false`. A control using the reported
   Arima/HiCExplorer/MAPQ10 choices is useful next; it would not reproduce P228's
   GRCh38 cohort or resolve its separate HiC-Pro attribution. Preserve all source
   NaNs, failed attempts, empty calls and complete input populations.
2. Review the existing typed ChIP/ATAC, RNA-splicing, Hi-C and eager qualifications
   before implementing duplicate wrappers. The six-paper source review already
   covers ten distinct branches and earns no new review credit. A consolidated
   catalog admission needs current source/producer compatibility and explicit
   per-branch coverage; a generic runner or setup receipt alone is insufficient.
   rnasplice's paired-order control, its STAR2.7.10a versus reported2.7.9a conflict,
   unreported pipeline editions and author recipes remain distinct gaps.
3. Keep the other230 missing labels and654 pending source-use reviews in scope.
   Prioritize usable high-impact tools, native Java where practical and tested
   original adapters where appropriate. Cell Ranger/ARC stay excluded;
   MaxQuant/Andromeda/MaxDIA runtime analyses stay skipped/pending. FINEMAP's
   additional terms remain unanswered. GATK3.8 permission does not cover GATK3.5.

Do not execute the historical nf-core private helpers or
`validate_nfcore_engine.py` on this Windows workstation: they can invoke the
removed `JLinAlg-Omics-SAIGE-20261026` WSL distribution. Use the new Linux-only
setup and an allowed remote Linux execution path. The original six-paper audit,
old engine/source/runtime records and older qualifications remain reference
material with their original scope.

## Publication, cleanup and preservation

Source, scoped qualification and artifact retirement are published to GitHub
main. No release/tag or development literature Pages publication is included.
Mandatory local cleanup removed20 exact generated targets/13726 files:
718362162 logical bytes, with a747061248-byte measured D: free-space increase.
The volume measurement includes unrelated concurrent activity. Two own terminal
CI metadata artifacts totaling63613 bytes were also retired. See
[local cleanup/recovery](nfcore-container-setup-validation/CLEANUP-20261201.json)
and [artifact retirement](nfcore-container-setup-validation/ARTIFACT-RETIREMENT.json).
Only two small private source helpers remain under `build/tool-audit-969`;
compiler outputs, development JARs, duplicate exports, logs, local ZIPs and CI
metadata copies were deleted. The12 qualified source/fixture identities remain
unchanged. Rebuild software validation artifacts from retained source when needed.

Work in `D:/projects/JLinAlg/build/fu-1`. Preserve the outer checkout's45 existing
tracked edits, all7 worktrees, protected producer/dependency files and required
runtimes. The preserved outer checkout is detached at
`653afaa99f6a64b59206791aea20592a89e90729`; do not reset or sweep its changes.
`build/tool-audit-955/publication.py preserve` checks this baseline. Existing
GenomicDeepSHAP, Cluster-Buster and GWAMA runtimes and bindings remain required.
The old source/RPM intake under
`D:/projects/JLinAlg/build/literature-review/nfcore-runtime` was inspected read only
and remains intact. Actual user study inputs/results, credentials and GCS restore
notes were untouched. Current catalog HTML stays excluded from hosted Pages.

Earlier checkpoints below are historical.

---

# Current checkpoint: native HiC-Pro restriction classifier (2026-11-28)

Published to GitHub main as `5591853aa9f86114f4c6e53fff59e7d2f8673ff6` through robbyjo; all seven feature files matched immutable readback. Required cleanup removed four exact compiler/cache/resource-copy directories (128,473,590 logical bytes; measured D: free-space gain 149,340,160 bytes). All 76 producing JARs, 57 actual driver classes, original/generated scientific evidence, failed attempts and required runtimes remain retained. The original packaged native classifier still passes after cleanup. See [the cleanup/recovery receipt](hicpro-restriction-classifier-validation/PUBLICATION-CLEANUP.json). No new GitHub workflow was triggered; site/workflow paths were unchanged.

A native Java library now implements original HiC-Pro 3.1.0 restriction-fragment
interaction classification. It has 19 new tests within 32 passing contact tests.
Every original CT tag, canonical read record, class-table row and class/orientation
statistic matched for the entire 345,136-pair BAM and 4,521-row BED under two source
settings on Windows and Linux. Both hosts also matched both complete 32-pair
generated edge profiles, including four coordinate-equal trans-chromosome pairs.
All 21,674 pre-existing packaged classes retain identical bytes; nine new class
files implement the component.

**This adds zero family and zero source-review credit.** Catalog totals remain
250 papers, 2,037 reviewed uses, 706 pending uses, 189 scoped families (37 native,
152 upstream) and 243 missing labels. The current catalog checker remains
`tools/literature/finemap_review_catalog.py` with all 951 checksum entries.
The full 250-paper objective and the standalone typed HiC-Pro workflow remain open.

Read [the API guide](../hicpro-restriction-classifier.md),
[qualification](hicpro-restriction-classifier-validation/QUALIFICATION.json),
[source profile](hicpro-restriction-classifier-validation/SOURCE-PROFILE.json) and
[handover](hicpro-restriction-classifier-validation/HANDOVER.md).
The original coordinate-only interval equality is preserved even across chromosomes;
inspect the explicit diagnostic before interpreting categories. Ambiguous/missing
fragments and malformed BED warning lines stay visible; no silent repair occurs.
Callers must translate invalid/capacity exceptions to prominent FAIL2/no partial
result, and unavailable/forbidden dependencies to SKIP3 with the dependent analysis
skipped. This is a library component, without a new CLI or full FASTQ pipeline.

Protect all 76 producing JARs and 57 actual driver class files listed in
`build/tool-audit-925/final-qualification-1/PROTECTED-PRODUCERS.json`, complete
original/generated inputs and outputs, runtime homes, source caches and every
failed attempt. FINEMAP's additional license decision remains pending; do not
download or run it until answered. Cell Ranger stays excluded and MaxQuant runtime
stays skipped/pending. No release/tag or development literature Pages is included.
Feature publication and verified compiler cleanup are complete;
PUBLICATION-CLEANUP.json records exact paths, recovery and space.

Earlier checkpoints below are historical.

---

# Current checkpoint: three FINEMAP source reviews (2026-11-28)

Published to GitHub main as `1052e0dad7d0a771301fb928c8dc414fba9c8d39` through
robbyjo; all 28 files matched immutable readback. Required cleanup removed one
private preview directory containing three exact published duplicates: 65,982
logical bytes, with a measured D: free-space increase of 73,728 bytes. Original
paper intake, unique plans, original failed publication bytes, license requests,
scientific evidence, producers and runtimes remain retained. The first cleanup
receipt's null aggregate was corrected in a separate retained receipt by summing
its three already-recorded file sizes; no deletion was repeated. See
[publication/cleanup/recovery details](finemap-source-review-admission/PUBLICATION-CLEANUP.json).

The catalog contains 250 frozen paper identities, 453 named labels, 492 provider
definitions and 2,743 tool-use observations. **2,037 uses are reviewed and 706
remain pending.** Implementation remains at **189 scoped families: 37 native,
152 upstream; 243 labels remain missing.** The full 250-paper goal is active.

Three FINEMAP reviews cover all nine named primary-source body contexts across
P136, P157 and P220. Reported editions are 1.4, 1.3.1 and 1.4 respectively.
Paper-specific LD cohorts, causal-count settings, consensus-PIP and downstream
enrichment uses are recorded separately. This adds three reviewed uses and
**zero tool-family credit**. FINEMAP remains missing for implementation;
no archive has been downloaded and no FINEMAP program installed or executed.
The additional license decision is pending; preserve that question and continue
independent work. Do not treat elapsed time or a queued question as approval.

Read [the source-review guide](../finemap-source-review.md),
[reviewed roles](finemap-reviewed-source-audit/ROLES.json) and
[current registry](finemap-source-review-admission/REGISTRY.json).
The current portable catalog checker is `tools/literature/finemap_review_catalog.py`;
it validates all 951 checksum entries and the exact predecessor chain.
Five catalog/refusal tests pass on each host; all 250 XML identities and nine
named contexts also pass the source audit on Windows and Linux. The frozen
source-audit profile records its pre-admission readiness; the separate catalog
admission supplies the three reviewed-use credits. No runtime or whole-paper
completion follows from either source review.

**Warnings and action:** FINEMAP's additional indemnification and copying/transfer
terms require the pending user decision before archive download or runtime use.
If setup is unavailable or forbidden, report SKIP3 and skip the dependent analysis;
invalid data, integrity, process, numerical or capacity failures require FAIL2
and no complete result. Preserve exact versions, original input/result bytes,
producer identities, omissions and every failed attempt. Ordinary omitted PIPs
must not silently become zero. Cell Ranger remains excluded; MaxQuant runtime
remains skipped/pending. No release, tag or development literature Pages is made.

The previous SAIGE-GENE feature and cleanup are published through GitHub main
`bc54ec5210ecd573e51ff410b94bc711007c74c6`. Its 75 producing JARs, 56 actual
scientific driver classes, complete models, source runtimes and all failed or
unreportable scientific evidence remain protected. The gene cleanup recovered
406,462,464 measured bytes. Read the [gene/BWA/STARsolo handover](starsolo-workflow-validation/HANDOVER.md)
for scoped validation and unresolved scientific limits. New cleanup applies only
to verified redundant source-review preview copies after publication.

Earlier checkpoints below are historical.

---

# Current checkpoint: typed RNA-splicing execution adapter (2026-11-27)

181 scoped families (36 native, 145 upstream), 1,864 reviewed uses and 870 pending
uses remain current. A complete original rnasplice1.0.4 FASTQ adapter now accepts
new explicit cohorts, with selected native source-output contracts. The full
unpaired control, independent source-table checks, saved Windows/Linux replay,
56 tests and failure controls pass. A paired source-order mismatch is correctly
refused; no paired result is readmitted. This adds zero whole-family credit.
See [handover](nfcore-rnasplice104-validation/HANDOVER.md),
[qualification](nfcore-rnasplice104-validation/QUALIFICATION.json) and
[guide](../nfcore-rnasplice104.md). Other RNA numerical contracts, a positive
new-wrapper paired control and the full 250-paper goal remain pending/active.
Publication, preservation and mandatory cleanup closure are recorded in this
checkpoint's COMPLETED.json when present. Earlier checkpoints are historical.

---

# Historical checkpoint: native rMATS result selection (2026-11-27)

181 scoped families (36 native, 145 upstream), 1,864 reviewed uses and 870
pending uses remain current. Native Java positional table import and exact
raw-P/absolute-PSI selection now retain both ID columns, NA masks and declared
JC/JCEC mode. This post-fit component adds zero whole-tool/family credit.
13 tests, all 20 original tables on each host, 40 separate saved verifications
and 20 synthetic/refusal cases pass. See [current handover](rmats-results-validation/HANDOVER.md),
[qualification](rmats-results-validation/QUALIFICATION.json), and
[guide](../rmats-results.md). The complete RNA adapter, remaining scientific
contracts and full 250-paper implementation goal remain pending/active.
Publication, preservation and mandatory cleanup closure are recorded in this
checkpoint's COMPLETED.json when present. Earlier checkpoints are historical.

---

# Historical checkpoint: full original rnasplice reference graph (2026-11-27)

181 scoped families (36 native, 145 upstream), 1,864 reviewed uses and 870
pending uses remain current. All 128 original rnasplice test tasks completed;
the complete declared capture passed saved verification on Windows and Linux.
This component adds zero family credit. Scientific method contracts and a
usable typed RNA adapter remain pending; the full 250-paper goal is active.
See [current handover](nfcore-rnasplice-validation/HANDOVER.md),
[execution evidence](nfcore-rnasplice-validation/EXECUTION-1.json), and
[current registry](nfcore-source-review-admission/REGISTRY.json). Preserve all
source runs, results and original warnings. Publication/preservation/cleanup
closure is recorded in this checkpoint's COMPLETED.json when present.
Earlier checkpoints below are historical.

---

# Historical checkpoint: six nf-core source reviews (2026-11-27)

181 scoped families (36 native, 145 upstream), 1,864 reviewed uses and 870
pending uses are current. Six source reviews add zero implementation-family
credit. See [current handover](nfcore-reviewed-source-audit/HANDOVER.md),
[qualification](nfcore-reviewed-source-audit/QUALIFICATION.json), and
[current registry](nfcore-source-review-admission/REGISTRY.json). The full
250-paper implementation goal remains active. The complete original
rnasplice execution and its scientific-output audit remain separate work;
follow the saved session and preserve active jobs. Publication, preservation
and mandatory cleanup closure are recorded in this checkpoint's COMPLETED.json
when present. Earlier checkpoints below are historical.

---

# Historical checkpoint: original nf-validation execution component (2026-11-27)

181 scoped families (36 native, 145 upstream), 1,858 reviewed uses and 876 pending uses remain current. This adds a qualified offline Nextflow/plugin component and zero family credit. See [current handover](nfcore-validation/HANDOVER.md), [qualification](nfcore-validation/QUALIFICATION.json) and [guide](NFCORE_VALIDATION_BRIDGE.md). The separate full original rnasplice test remains unqualified until its complete task and scientific-output audit finishes. Follow its current state; preserve active jobs and do not restart RUNNING sessions. Publication/cleanup closure is recorded in nfcore-validation/COMPLETED.json when present. The full 250-paper goal remains active. Earlier checkpoints below are historical.

---

# Current checkpoint: original tensorQTL (2026-11-27)

181 scoped families (36 native, 145 upstream); 1,858 reviewed uses and 876 pending uses. The full 250-paper implementation goal remains active. See [current handover](tensorqtl-validation/HANDOVER.md), [qualification](tensorqtl-validation/QUALIFICATION.json), [tool guide](../tensorqtl-tools.md) and [current registry](tensorqtl-admission/REGISTRY.json). Publication/hosted checks and mandatory cleanup are closed in tensorqtl-validation/COMPLETED.json. Earlier checkpoints below are historical.

---

# Current checkpoint: original SVA factor workflows (2026-11-27)

The full 250-paper goal remains active. **180 scoped families (36 native,
144 upstream), 1,854 reviewed uses, 880 pending uses and 247 missing labels**
are current; 453 labels, 492 definitions and 2,734 observations remain.

Read [the current handover](sva346-validation/HANDOVER.md),
[qualification](sva346-validation/QUALIFICATION.json), and
[current command](../sva-tools.md). One original SVA factor-workflow family
is added; P108 receives no extra ComBat credit. Ten tests, 17 complete direct
original comparisons (8,938 numeric and 1,000 logical values), two original
errors refused, Linux execution/verification and Windows R-free verification
pass. P176 author edition/full design and P185 exact entry point/settings
remain unresolved. The original author script is not licensed for execution.

**Warnings/actions:** original execution requires the declared Linux R4.2.3
profile/source; no Windows original-R profile is qualified. Require admitted
status, read WARNINGS.md and original diagnostics, and freshly --verify.
SKIP3 skips named missing/forbidden prerequisites; restore the exact permitted
file/runtime/package or retain the skip. FAIL2 admits no partial result;
preserve original evidence, correct the named cause and retry NEW paths.
Counts/longitudinal ComBat remain separate. Generic native Java SVA stays
method overlap. No paper replication, release or literature Pages publication
is qualified. Retain all worktrees, refs, runtimes and scientific evidence.

Earlier entries below describe historical checkpoints.

---

# Current checkpoint: native ComBat revision2 (2026-11-27)

The full 250-paper goal remains active. **179 scoped families (36 native,143
upstream),1,854 reviewed uses,880 pending uses and247 missing labels** remain
the current totals. There are453 labels,492 definitions and2,734 observations.

Read [the current handover](combat346-revision2-validation/HANDOVER.md) and
[qualification](combat346-revision2-validation/QUALIFICATION.json). Native
`combat-native` needs no R runtime. It contributes one total family; revision2
and the sva provider label receive no extra credit.21 regressions,16 complete
finite R cases per host and both full source undefined masks pass on
Windows/Linux, with32 captures,33 fresh native checks and26 expected refusals.

**Warnings/actions:** require admitted status,WARNINGS.md and fresh --verify.
SKIP3 skips named missing/forbidden prerequisites or unsupported models; FAIL2
admits no partial result. Correct the named cause and retry NEW paths. Derived
R NA/NaN export as Java NaN; original input NA remains NA. Count-based,
longitudinal and SVA factor procedures remain separate/pending. P086 actual
inputs/command and P185 exact entry point are unresolved. No release,literature
Pages deployment or paper reproduction is qualified. Keep earlier version1
contexts/producers and all original evidence,runtimes,worktrees and refs.

Earlier entries below describe historical checkpoints.

---

# Current checkpoint: native continuous ComBat (2026-11-27)

The full 250-paper goal remains active. Current totals: **179 scoped families
(36 native, 143 upstream), 1,854 reviewed uses, 880 pending uses and 247 missing
labels**; 453 labels, 492 provider definitions and 2,734 observations.

Read [the current native ComBat handover](combat346-validation/HANDOVER.md) and
[qualification](combat346-validation/QUALIFICATION.json). `combat-native` adds
one source-bound continuous-ComBat family, with no extra credit for its sva
provider label. It needs no R runtime. Twenty-one tests, 14 complete original-R
cases on each of Windows/Linux and fresh native recomputation pass.

**Warnings/actions:** require admitted status, WARNINGS.md and fresh verification.
SKIP3 skips missing/forbidden prerequisites or unsupported models; FAIL2 admits
no partial result. Correct the named cause and retry NEW paths. ComBat_seq,
longitudinal ComBat and original SVA factor procedures remain separate/pending.
P086 actual inputs/command and P185 exact SVA entry point remain unresolved.
No author study, released binary or literature Pages deployment is qualified.
Keep all original inputs, evidence, producers, runtimes, worktrees and refs.

Earlier entries below describe their historical checkpoints.

---

# Current toolbox handover

**Current Popcorn checkpoint:** [qualification, warnings and next work](popcorn-validation/HANDOVER.md).
The full 250 primary-text audit identifies five Popcorn paper roles and 25 contexts,
including one recovered uppercase observation. Original two-population score/fit
workflows and the native Java regression stage are qualified with 31 tests per OS,
nine captures/fresh replays and 13 packaged refusal controls. Current totals are
**174 scoped families (34 native/140 upstream), 1,832 reviewed/902 pending uses,
2,734 observations, 453 named labels and 492 providers**; 249 labels remain missing.
The effective registry is `popcorn-catalog-admission/REGISTRY.json`. Publication
and mandatory cleanup receipts are tracked separately in the Popcorn checkpoint.
The full goal remains active. Entries below are historical checkpoints.

**Current cytometry catalog admission:** [44 roles, bounded native coverage, warnings and next work](CYTOMETRY_CATALOG_CHECKPOINT_2026-11-24.md).
One native FlowJo family and 41 new reviews are admitted; three prior reviews are enriched. Totals are **158 scoped families (30 native/128 upstream), 1,755 reviewed/969 pending uses, 2,724 observations and 250 papers**. FACSDiva stays missing. Raw source captures, unrelated observations and prior review identities are preserved; both hosts pass source/transaction checks, and all 44 roles pass preview/installed desktop/mobile checks.

**Remaining:** vendor-binned/off-scale statistics, FlowJo 9, cell-cycle models, clustering plugins, image-event import, acquisition and vendor plots remain explicit gaps. Keep missing original cohort inputs and unresolved settings as SKIP3. Preserve R underflow/sign-boundary discrepancies, exact producers, permitted runtimes, failed scientific evidence, other worktrees/indexes and restricted refs. The same 33 existing citation-panel failures keep the website gate red; literature Pages remain withheld. Continue higher-impact families and all pending uses. The full goal remains active; earlier entries below describe historical checkpoints.

**Current native intensity component:** [Qualification, numerical discrepancies and next work](CYTOMETRY_INTENSITY_CHECKPOINT_2026-11-23.md); [command guide](../CYTOMETRY_INTENSITY.md).
`flowjo-tools SUMMARIZE` adds explicit complete unbinned measurement summaries after fresh parent membership verification. Both hosts pass 23 packaged run/verify/replay cases; all 16,312,934 selected values and statistics agree across hosts. R checks 855 summary rows; the two raw R underflow differences and compensation sign-boundary differences remain documented with original evidence. Forty-four FlowJo/FACSDiva source roles are prepared, with no canonical admission yet.

**Next:** perform guarded source-role/catalog admission and rendered-report checks; preserve vendor-binning, cell-cycle, plugin, acquisition and missing-cohort gaps. Totals stay **157 scoped families (29 native/128 upstream), 1,714 reviewed/1,010 pending uses, 2,724 observations and 250 papers**. Keep Pages on hold, exact producers, private/failed evidence, required runtimes, all other worktrees and restricted refs. The full goal remains active; entries below describe historical checkpoints.

**Current native FlowJo workspace component:** [Scope, validation, saved-count disagreements and next work](FLOWJO_WORKSPACE_CHECKPOINT_2026-11-23.md); [copyable command guide](../FLOWJO_WORKSPACES.md).
`flowjo-tools` supplies complete saved-gate memberships/counts with explicit policies, captured inputs, verification and replay. All 23 comparable sample runs per host pass on Windows/Linux; 53,019,143 event–gate decisions per host/pass match the independent reference exactly. The initial build passes 1,900 selected tests and the corrected final producer passes 66 targeted regressions; 18 actual checks per host pass. The original case-only Windows replay failure and differing LF/CRLF calibration encodings remain retained.

**Warnings and next work:** Saved vendor counts can disagree: default strict policy refuses the result, and explicit report-differences mode does not establish vendor agreement. Biex needs an exact explicit table; missing/unavailable prerequisites stay prominent SKIP3. Saved intensity statistics are NOT COMPUTED; counts do not replace MFI or FACSDiva acquisition. Review the 27 FlowJo papers' editions and roles, perform guarded catalog admission and rendered-report checks, and continue higher-impact/full-cohort gaps. This component adds **zero family/review credit**: totals remain **157 scoped families (29 native/128 upstream), 1,714 reviewed/1,010 pending uses, 2,724 observations and 250 papers**. Preserve exact JARs, physical historical source contexts, original/failed scientific evidence, required runtimes, other owners/worktrees and restricted refs. Keep the existing literature Pages hold. The full goal remains active; earlier entries below describe their historical checkpoints.

**Current IMPUTE catalog admission:** [Seven source roles, the P116 declaration correction, warnings and remaining editions](IMPUTE_CATALOG_CHECKPOINT_2026-11-23.md).
One bounded IMPUTE2 v2.3.2 upstream profile and seven new source reviews are admitted. Totals are **157 scoped families (29 native/128 upstream), 1,714 reviewed/1,010 pending uses, 2,724 observations and 250 papers**. All 1,707 prior reviews and 2,717 unrelated observations are preserved. Two-host source/transaction checks and actual plan/inspect/verify, ten refusals, guarded apply and desktop/mobile checks pass.

**Remaining work:** IMPUTE2 v2.3.1 for P116/P149, whose local operations remain unresolved; IMPUTE4.1.2_r300.3 for P140; IMPUTE5 for P180; unknown exact editions for P076/P084; and the other high-impact/full-cohort gaps. The matching v2.3.2 engine supports prepared P136 operation types, without asserting its unknown historical flags or reproducing its cohort. Keep skipped analyses explicit and use no version substitution. Probability bounds remain conditional; preserve original GP/INFO and failed/undefined/superseded evidence.

The website gate retains the same 33 existing citation-panel failures with no new failures; the literature reports remain withheld from Pages. Keep accepted original runtimes/traces private, exact JARs, all 19 worktrees and restricted refs. The full goal remains active. Earlier entries below describe their historical checkpoints.

**Current SCENIC+ catalog admission:** [Six roles, the P153 correction, warnings and next work](SCENICPLUS_CATALOG_CHECKPOINT_2026-11-23.md).
One bounded upstream family, five new reviews and one expanded P061 review are
admitted. Totals are **156 scoped families (29 native/127 upstream), 1,707
reviewed/1,016 pending uses, 2,723 observations and 250 papers**. Two-host
source/transaction checks, actual guarded commands/refusals and desktop/mobile
checks pass. ClusterBuster scanning and unavailable exact author reproduction
remain SKIP3; original failures/undefined values remain visible. Keep licensed
material private and preserve exact JARs, all 19 worktrees and restricted refs.
Continue high-impact gaps and full-cohort review. The full goal remains active;
earlier entries below describe their historical checkpoints.

**Latest main command:** [SCENIC+ four-profile dispatch, evidence and next work](SCENICPLUS_GLOBAL_CHECKPOINT_2026-11-23.md).
All four profiles pass actual packaged-main RUN/VERIFY/REPLAY; 54 scientific exports
match prior independently qualified original results, and 2,069 regression tests
pass. Exact source-extension proof preserves unchanged historical readers and
their pre-extension contexts. **SKIP3 prerequisites and FAIL2 source failures keep
their warnings and required actions.** Guarded catalog admission/P153 correction
remain next: zero new family/review credit. Totals stay 155 scoped families
(29 native/126 upstream), 1,702 reviewed/1,020 pending uses and 250 papers.
Keep licensed runtimes/traces private, exact producers and all 19 worktrees,
other owners/indexes and restricted refs. The full goal remains active.
Earlier entries below describe their historical checkpoints.

**Latest motif and pipeline component:** [SCENIC+ cisTarget/DEM, cistromes, exact network handoff and remaining work](SCENICPLUS_MOTIF_CHECKPOINT_2026-11-23.md).
Original motif tables/maps and merged cistromes match; the genuinely fitted unpaired
preparation feeds the network with zero changed values. Five network exports match
independent original execution; fresh verification and 2,069 regression tests pass.
Saved HDF5 membership and numerical forgeries fail fresh verification after metadata
inspection. **Original empty-category merges stay FAIL2; ClusterBuster scanning stays
SKIP3 pending permission.** Read the linked remedies and private-runtime restrictions.
Global dispatch, paired preparation and guarded admission remain unfinished. Counts
stay **155 scoped families (29 native, 126 upstream), 1,702 reviewed / 1,020 pending
uses and 250 papers**; zero new family/review credit. Preserve exact producers, all
existing worktrees/owners and restricted histories. The full goal remains active.

**Latest preparation component:** [SCENIC+ unpaired metacells, validation and exact next work](SCENICPLUS_PREPARE_CHECKPOINT_2026-11-23.md).
Original genuinely fitted topic-model fixture and five original preparation settings pass;
10 complete numerical matrices match, fresh VERIFY/REPLAY pass, and 2,069 regression
tests pass. Source mapping/separator failures, raw-input choice, skipped prerequisites
and required remedies are explicit. Motif/resources, paired preparation, global dispatch
and guarded SCENIC+ catalog admission remain unfinished: zero new family/review credit.
Totals remain **155 scoped families (29 native, 126 upstream), 1,702 reviewed / 1,020
pending uses and 250 papers**. Keep licensed runtime/objects/traces private and preserve
all 19 worktrees, other owners and restricted refs. The full goal remains active.

**Latest prepared core:** [SCENIC+ TF2G/R2G/eGRN/activity workflow and exact next work](SCENICPLUS_NETWORK_CHECKPOINT_2026-11-23.md).
Both explicit source interfaces pass RUN/VERIFY/REPLAY and independent original
comparisons; the producer passed 2,069 normal tests. CSV and array-layout effects,
unknown merged GSEA statistics, masked failures and ID conversions stay visible.
Unpaired/metacell and motif/resource preparation, global dispatch and guarded
admission remain unfinished: **zero new family/review credit**. Totals remain
**155 scoped families (29 native, 126 upstream), 1,702 reviewed/1,020 pending uses
and 250 papers**. Follow the checkpoint's resume order, warning remedies and
private license/transfer restrictions. Preserve exact producers, raw failures,
all 19 worktrees and restricted refs. The full goal remains unfinished; lower
entries are historical where superseded.

**Latest component:** [SCENIC+ Java R2G, tested outcomes and remaining full-family work](SCENICPLUS_R2G_CHECKPOINT_2026-11-23.md).
Actual RUN/VERIFY/REPLAY and two independent original comparisons pass; the final
producer passed 2,069 normal tests. **Masked Pearson reproduces an upstream
shape error and remains FAIL2; no qualified masked analysis.** Full eGRN,
metacells/resources, global dispatch and catalog admission remain unfinished:
zero new family/review credit. Counts stay **155 scoped families (29 native and
126 upstream), 1,702 reviewed/1,020 pending uses and 250 papers**. Preserve private
licensed runtimes/traces, exact producers, failures, all 19 worktrees and restricted
refs. Read the new checkpoint's warnings and resume steps. The full goal remains
unfinished; lower entries are historical where superseded.

**Read first:** [SCENIC+ private-runtime development, exact next tasks and transfer restrictions](HANDOVER_SCENICPLUS_2026-11-23.md).
The user accepted the unmodified private academic runtime. Its full dependency
check and original region-to-gene API/CLI artificial comparison pass; **the Java
SCENIC+ adapter and full eGRN qualification remain unfinished, with zero new
family/review credit**. Current totals remain **155 scoped families (29 native,
126 upstream), 1,702 reviewed/1,020 pending uses and 250 papers**. Six source-role
drafts include missed P153 direct-call evidence, not yet admitted. Preserve NaN
warnings and all local evidence. **Older blanket WSL-transfer advice is subject
to the new runtime's accepted copying/transfer restrictions.** Keep licensed
source/runtimes and restricted histories out of GitHub. All 19 worktrees remain
retained. The full objective remains unfinished; lower entries are historical
where superseded.

**Current:** [SCENIC catalog admission and full-goal next steps](SCENIC_CATALOG_CHECKPOINT_2026-11-23.md).
One upstream family and five source-role reviews are admitted: **155 scoped
families (29 native and 126 upstream), 1,702 reviewed/1,020 pending uses**.
P070's reported 0.10.3 analysis stays SKIP3 under the qualified 0.12.1 profile.
Two-host source/transaction checks, actual CLI refusals and preview/installed
desktop/mobile checks pass. The same 33 website citation failures remain;
literature reports stay withheld from Pages. Continue P153 SCENIC+ review,
higher-impact missing capabilities and the full cohort. Preserve all 19 worktrees,
private runtimes/JARs and restricted histories. The full goal is unfinished;
lower entries are historical where superseded.

**Handover now:** [SCENIC workflow, exact resume steps and private transfer](HANDOVER_SCENIC_WORKFLOW_2026-11-23.md).
The global RUN/VERIFY/REPLAY workflow and artificial example pass; the final
producer passed 2,069 normal tests and four independent original comparisons
with zero observed activity error. **Catalog admission remains pending: zero
new family/review credit.** Counts stay 154 scoped families, 1,697 reviewed and
1,025 pending uses across 250 papers. Read the remaining-task order and prominent
SKIP3/FAIL2, private machine-transfer and restricted-history instructions first.
All 19 worktrees remain retained. The full goal is unfinished; lower entries
describe earlier states where superseded.

**Handover now:** [SCENIC network probe, exact next tasks and private transfer](HANDOVER_SCENIC_NETWORK_2026-11-23.md).
The original synthetic GRN/CTX/AUCell probe completed (412 adjacency rows,
96-by-4 activity); its first import failure and successful successor are saved.
The native AUCell component is already on main. **The full Java SCENIC adapter,
RUN/VERIFY/REPLAY and catalog admission remain unfinished; zero new credit.**
Current totals stay 154 scoped families, 1,697 reviewed/1,025 pending uses and
250 papers. Read the next-step checklist, prominent warning remedies, private
WSL/JAR transfer requirements and restricted historical-export explanation.
All 19 worktrees are retained. The full objective remains unfinished; lower
entries are historical where superseded.

**Latest component:** [native pySCENIC AUCell and exact remaining work](PYSCENIC_COMPONENT_CHECKPOINT_2026-11-23.md).
Seeded/weighted cell activity is qualified in Java:2,059 selected normal tests,
22,995 prior JAR payloads unchanged, and original comparisons/example/resource
checks on Windows21/Windows25/Linux21. Full SCENIC GRN/ctx capture/recomputation/
replay and catalog admission remain pending; **zero new family/review credit**.
Counts stay154 scoped families,1,697 reviewed/1,025 pending uses and250 papers.
P153 SCENIC+ benchmarking is a retained missed-provider candidate, not silently
counted. Follow the checkpoint's high-impact/full-cohort next steps, prominent
warnings and private WSL/JAR transfer instructions. Preserve all19 worktrees and
restricted histories. The full goal is unfinished; lower entries are historical.

**Current:** [smartpca admitted roles, validation and remaining full-goal work](SMARTPCA_CATALOG_CHECKPOINT_2026-11-23.md).
One scoped native family and six source reviews are admitted: **154 scoped
families (29 native+125 upstream), 1,697 reviewed/1,025 pending uses, 250 papers
and 2,722 positive observations**. Prior reviews and unrelated records remain.
Twenty-one model/transaction tests per host, ten actual CLI refusals, fresh
all250 primary checks, the861-entry manifest and styled preview/installed UI pass.
Per-context editions/program IDs remain distinct. The33 existing website citation
errors remain open; both reports remain withheld from Pages. Continue remaining
high-impact gaps and all pending/missed-provider reviews. Preserve private
evidence/runtimes/JARs, all19 worktrees and restricted historical exports. The
full objective is unfinished; lower entries are historical where superseded.

**Latest handover:** [native smartpca FST/global command and exact remaining work](HANDOVER_SMARTPCA_FST_2026-11-23.md).
PCA and FST RUN/VERIFY/REPLAY are qualified through global `smartpca-tools`.
The final producer passed 1,906 normal tests and 362 packaged protocol commands.
**Guarded six-role catalog admission remains pending; zero new family/review
credit.** Current totals stay 153 scoped families (28 native+125 upstream),
1,691 reviewed/1,031 pending uses and 250 papers. The handover records exact
resume steps, retained failures, prominent SKIP3/FAIL2 remedies, private machine
transfer and restricted historical exports. Preserve all 19 worktrees. The full
objective remains unfinished; lower entries are historical where superseded.

**Latest: [prepared smartpca workflows and remaining work](SMARTPCA_WORKFLOW_CHECKPOINT_2026-11-23.md).**
The native class entry point implements source-specific PCA/outliers/shrinkage
RUN, full recomputation VERIFY and actual REPLAY. Read the saved checkpoint for
exact normal/package checks, original comparisons and retained failed attempts.
FST, global dispatch integration and guarded six-role catalog admission remain.
Counts stay **153 scoped families (28 native +125 upstream), 1,691 reviewed/
1,031 pending uses and 250 papers**. Continue high-impact gaps and the full-cohort
review. Preserve private runtimes/JARs/evidence, all 19 worktrees and restricted
historical exports. The full objective is unfinished; lower entries are historical.

**Latest: [smartpca analysis development and exact next steps](SMARTPCA_ANALYSIS_HANDOVER_2026-11-23.md).**
Native outlier, perturbation-shrinkage and iterative PCA components have passing
original-source comparisons on Windows Java 21/25 and Linux Java 21. Six
package-private file-workflow classes are saved as unfinished development;
sealed RUN/VERIFY/REPLAY, FST, workflow qualification and catalog admission remain.
Read the saved status for normal-build results and retained failed references.
Counts stay **153 scoped families (28 native +125 upstream), 1,691 reviewed/
1,031 pending uses and 250 papers**. Prioritize the remaining high-impact gaps
and full-cohort reviews. Preserve local/WSL runtimes, exact JARs, failed evidence,
all 19 worktrees and restricted historical exports. GitHub is not a full machine
backup. Read the prominent warnings and transfer instructions. The full goal is
unfinished; lower entries are historical where superseded.

**Current: [Squidpy admitted roles, validation and remaining full-goal work](SQUIDPY_CATALOG_CHECKPOINT_2026-11-22.md).**
One scoped original-workflow upstream family and six source reviews are admitted:
**152 scoped families (27 native+125 upstream),1,685 reviewed/1,037 pending uses,
250 papers and2,722 positive observations**. All prior reviews and unrelated
records remain preserved. Sixteen model/transaction tests per host,ten actual
CLI refusals, fresh all250 source checks,857-entry manifest and styled preview/
installed desktop/mobile checks pass. P009 broader versions stay separate from
its unknown near-name field;P161 historical reader remains unknown. The33
existing website citation-panel failures remain open. Next prioritize high-impact
gaps and all remaining semantic/missed-provider reviews. Preserve private D:/WSL
runtimes/JARs/full evidence,19 worktrees and restricted historical exports. Read
the checkpoint's prominent SKIP3/FAIL2 and process/transfer remedies. The full
objective is unfinished; lower entries are historical where superseded.

**Start here: [qualified Squidpy workflows and exact remaining admission work](SQUIDPY_QUALIFIED_HANDOVER_2026-11-22.md).**
The global `squidpy-tools` RUN/VERIFY/REPLAY source is qualified for its declared
original1.1.2/1.2.2/1.8.4 scope:763 tests per JVM,73 packaged scenarios and66
independent original-API comparisons. The preserved packet includes old failures
and16 invalidated NUL-padded MatrixMarket exports; use the corrected producer.
The six-paper catalog model remains a saved draft: **zero new credit/reviews**.
Current counts stay **151 scoped families (27native+124upstream),1,679 reviewed/
1,043 pending uses and250 papers**. Finish guarded Squidpy admission, then
high-impact gaps and all remaining source reviews. The handover records exact
commands, draft pitfalls, private D:/WSL transfer, SKIP3/FAIL2 remedies,33 existing
website citation failures and restricted historical exports. All19 worktrees are
preserved. The full goal remains unfinished; lower entries are historical where
superseded. A GitHub clone alone is insufficient for machine transfer.

**Handover: [saved full Squidpy draft, known failure and exact resume steps](SQUIDPY_WORKFLOW_HANDOVER_2026-11-22.md).**
All14 current draft files and13 helpers are saved outside compiled source paths,
with synthetic/prototype receipts in a content-addressed packet.
The draft compiles and13 contract tests pass; full qualification remains pending.
The final42-case follow-up records40 expected outcomes and two unexpected
Nanostring3D-image admission failures. All three batches ended; failed batches
stopped before their later cases. Read the final receipts before resuming.
The qualified native component remains unchanged. **Zero new family credit or
reviews**:151 scoped families (27 native+124 upstream),1,679 reviewed/1,043 pending
uses and250 papers. Finish the image fix, independent originals/VERIFY/REPLAY,
normal/package qualification and guarded six-paper admission, then other high-impact
gaps and pending/missed-provider reviews. **Transfer the new WSL-only runtime root
as well as D: evidence** before machine retirement. Other worktrees and historical
export restrictions remain preserved. Read the prominent SKIP3/FAIL2 remedies and
33 existing website-citation failures. The full goal is unfinished; lower entries
are historical where superseded.

**Current: [qualified native Squidpy component and exact remaining work](SQUIDPY_NATIVE_CHECKPOINT_2026-11-22.md).**
Native Java weighted-CSR Moran/Geary now passes **740 normal-build tests** and
**728 packaged component tests per Windows21/Windows25/Linux21 JVM**. All22,863
prior JAR payloads stay byte-identical; eight new payloads contain the component
and original notices. All three original Squidpy1.1.2/1.2.2/1.8.4 runtimes work;
240 original public calls retain finite, undefined and failed outcomes. Six actual
copyable examples verify regular and FAIL2 paths. Read the guide's edition and
64-ulp variance-admission diagnostics. **Full upstream adapter and catalog
admission remain pending; zero new family credit/reviews.** Counts stay151 scoped
families (27 native+124 upstream),1,679 reviewed/1,043 pending uses and250 papers.
Next finish source-bound spatial/ligand-receptor/reader RUN/VERIFY/REPLAY, then
high-impact gaps and all pending/missed-provider reviews. Transfer complete private
runtimes, JARs and failed evidence; preserve19 worktrees and withheld historical
exports. The full goal is unfinished. Lower entries are historical where superseded.

**Handover: [saved Squidpy work, exact next steps and private transfer](HANDOVER_2026-11-22_SQUIDPY.md).**
The collection remains **250 papers**, with **151 scoped families (27 native +124
upstream), 1,679 reviewed/1,043 pending uses**. The unfinished Squidpy Java kernel,
eight helpers, dependency locks and selected original/failed synthetic receipts
are saved outside compiled sources with exact restore mappings. Preliminary
comparison matches 64 original1.8.4 finite rows; 32 undefined rows are explicit.
Squidpy1.8.4 and1.2.2 import;1.1.2 fails under the attempted Python3.10 interpreter.
**Zero new family credit/reviews; full Squidpy qualification and adapter remain
pending.** Next finish that high-impact spatial work, then re-rank missing tools
and complete all1,043 reviews/missed-provider screening. Transfer full ignored
runtimes/JARs, original primary text and complete failed evidence privately before
retiring this machine. Preserve all19 worktrees and withheld historical exports.
Read the handover's prominent SKIP3/FAIL2, process-safety and33 existing website
citation-panel remedies. The full goal is unfinished; lower entries are historical.

**Current: [FUSION admitted roles, validation and next work](FUSION_CATALOG_CHECKPOINT_2026-11-22.md).**
One original-workflow upstream family and six source reviews are admitted:
**151 scoped families (27 native +124 upstream), 1,679 reviewed/1,043 pending
uses, 250 papers and 2,722 positive observations**. P212 is removed as a cohort
homonym with its extraction retained. P108 stays a method baseline: archived
manuscript scripts use isoTWAS univariate functions; original FUSION execution
is unestablished. The 855-entry manifest, 12 tests per host, current original
workflow qualification and styled preview/installed report checks pass.
**Full checkWebsite still fails at the same 33 existing missing citation
panels**; the checkpoint names every file and remedy. Next prioritize remaining
implementable families by actual paper coverage and complete all 1,043 pending
reviews/missed-provider screening. Preserve private runtimes/JARs/full evidence,
other worktrees and withheld historical exports. Read the prominent SKIP3/FAIL2
and process-safety notices. The full goal remains unfinished. Lower entries
are historical where superseded.

**Current: [original FUSION workflow qualification and remaining catalog work](FUSION_QUALIFICATION_CHECKPOINT_2026-11-22.md).**
The global fusion-tools TRAIN/ASSOCIATE/POSTPROCESS RUN/VERIFY/REPLAY command now
has **75 passing focused tests, 30 current-producer packaged cases, 17 offline
controls and six prerequisite/resource/timeout controls**. An independent Python
reader passes on Windows/Linux; four resealed scientific contradictions are
refused. Original association and multi-panel exports match, and 22,839 prior
JAR payloads stay exact (only the dispatcher changes). The recorded all-model
CV/replay/examples and compatible plots completed; explicit scope limits remain.
**Zero new catalog credit/reviews**: totals remain 150 scoped families,
1,673 reviewed/1,050 pending uses and 250 papers. Next finish guarded FUSION
P108/P212 source corrections/admission, then prioritize remaining families by
paper coverage and complete all pending/missed-provider reviews. Read the
prominent warnings, private-transfer and historical-export/process notices.
The full objective remains unfinished. Lower entries are historical.


**Latest handover: [current FUSION development, completed checks and exact remaining work](FUSION_WORKFLOW_CHECKPOINT_2026-11-22.md).**
All 39 latest draft files, examples, generators, 55 helpers and 87 selected receipts
are saved in a second restorable development snapshot. Latest build: **75 tests
pass** plus the actual COLOC rounding/NA regression. The preceding producer's
**29 packaged cases all matched expectations**; its full suite has not yet been
repeated on the latest producer. Production remains at the qualified baseline;
the draft global command is not enabled. Counts remain **150 scoped families,
1,673 reviewed/1,050 pending uses, 250 papers**. Finish qualification, guarded
FUSION P108/P212 source/catalog corrections, high-impact tools and pending reviews.
Transfer full ignored runtimes/JARs/original and failed evidence privately. Fresh
inventory: **18 current worktrees**; older counts below are historical. Read the
prominent warnings/remedies and historical export restrictions. The full goal
remains unfinished. Lower entries are historical where superseded.


**Handover: [current status, unfinished FUSION draft, exact next work and private transfer](FUSION_WORKFLOW_HANDOVER_2026-11-22.md).**
All 16 unfinished adapter source/resource files are preserved byte-for-byte in a
non-packaged development snapshot with a restorable patch, helper scripts and
selected synthetic receipts. Production source remains at qualified `833864a1`;
no global `fusion-tools` command or extra catalog credit is enabled. The latest
Linux training probes have ended: all-models FAIL2 (missing GEMMA output in
`weights.bslmm`); estimated-h2/top1 returned 0 with explicit modern-GCTA startup
compatibility. The draft has documented verifier/resource/qualification gaps.
**150 scoped families (27 native +123 upstream), 1,673 reviewed/1,050 pending uses;
250 papers.** Resume the FUSION checks and P212/P108 correction, then other
higher-impact tools and pending reviews. Transfer ignored runtimes/JARs and
complete original/failed evidence privately before retiring the machine. Preserve
all 74 worktrees and read the prominent process-safety, SKIP3/FAIL2 and blocked
historical-export notices. The full goal remains unfinished. Lower entries are
historical where superseded.

**Latest implementation: [native FUSION component and exact next work](FUSION_NATIVE_COMPONENT_2026-11-22.md).**
Native Java now implements original allele flags and prepared-model association,
including fixed-ridge missing-Z imputation, quality filters and explicit no-result
states. All 45 focused tests pass; 6,561 original allele cases and 136 original
association cases match on packaged Windows21/25 and Linux21 JVMs. All 22,832
preceding JAR payloads stay exact. Five direct original-R association/COLOC intake
cases also ran on artificial data. **The full FUSION RUN/VERIFY/REPLAY/training
adapter is pending; zero new family credit or canonical reviews.** Counts stay
150 scoped families (27 native +123 upstream), 1,673 reviewed/1,050 pending uses.
Resume the full adapter and guarded P212/P108 correction, then other high-impact
tools and remaining use reviews. Preserve all 74 worktrees and transfer private
JARs, runtimes and original/failed evidence. Read the checkpoint's warnings and
recovery actions. The full goal is unfinished; lower entries are historical.

**Current: [g:Profiler admission, validation and remaining work](GPROFILER_CATALOG_CHECKPOINT_2026-11-22.md).**
One original-service upstream family and seven source reviews are admitted:
**150 scoped families (27 native +123 upstream), 1,673 reviewed and 1,050 pending
uses** across the same 250 papers. The exact P052 historical build remains SKIP3
before gene submission. New protocol/population checks and 42 fresh offline
public CLI checks pass; 23 protocol/model/transaction tests pass on each host.
All prior reviews and unrelated records are preserved. Continue FUSION and the
remaining high-impact gaps, all 1,050 pending use reviews and missed-tool screening.
Preserve all 74 worktrees and private original/failed evidence. Read the checkpoint
for current commands, raw-cookie privacy, SKIP3/FAIL2 remedies, process-safety and
private transfer. The full goal remains unfinished; the 33 existing website
citation-panel omissions remain open. Lower entries retain historical counts.

**Next source finding: [FUSION homonym audit and implementation work](FUSION_SOURCE_AUDIT_2026-11-22.md).**
The all-250 scan separates six software-analysis/comparator papers and one
additional method-baseline description from study-cohort/instrument homonyms.
P212's pending FUSION-tool observation names the cohort; P108's missing baseline
description needs author-code inspection before claiming upstream execution.
No new credit or canonical correction is applied by this source-only checkpoint.

**Start here: [g:Profiler workflow handover and exact remaining work](GPROFILER_WORKFLOW_HANDOVER_2026-11-22.md).**
The new global RUN/VERIFY/REPLAY source, 28-test normal-build evidence, eight
original-service enrichment cases plus metadata discovery, Linux saved-protocol
checks and declared cookie-redacted publication copies are saved. The catalog
model is still a draft: **zero new family credit or canonical reviews**. Current
totals stay **149 scoped families (27 native +122 upstream), 1,666 reviewed and
1,057 pending uses** across 250 papers. Finish the independent qualification
reader, guarded admission controller/tests and styled preview/installed checks
before admitting the proposed seven g:Profiler roles. Then prioritize FUSION and
the remaining high-impact gaps. Preserve all **74 worktrees** and transfer ignored
runtime/original/failed evidence privately before machine retirement. Read the
prominent SKIP3/FAIL2, raw-cookie privacy, process-safety and blocked historical
export notices. The 33 existing website citation-panel failures remain open.
The full goal is unfinished. Lower entries preserve historical checkpoints and
are superseded where this handover says so.

**Latest development: [Java g:GOSt API and seven-paper source audit](GPROFILER_API_COMPONENT_CHECKPOINT_2026-11-22.md).**
The API component passes 13 normal-build tests and four packaged live-service
cases. The exact P052 archive-build mismatch is retained as SKIP3 with no result.
The global file workflow, complete saved-bundle VERIFY/REPLAY and catalog
admission remain pending: **zero new family credit or canonical reviews**.
Counts stay 149 scoped families, 1,666 reviewed uses and 1,057 pending.
The checkpoint records private producer/evidence paths and the next steps.

**Start here: [published checkpoint and work to resume](HANDOVER_PUBLICATION_2026-11-22.md).**
The qualified implementation is pushed to GitHub main at `19c4612a90dc`.
That handover records the next implementation priorities, remaining reviews,
website checks, process-safety restrictions and required private transfer.

**Current: [qualified GenomicRanges checkpoint and remaining full-goal work](GENOMICRANGES_CHECKPOINT_2026-11-22.md).**
One upstream family and five new reviews are admitted: **149 scoped families
(27 native + 122 upstream), 1,666 reviewed/1,057 pending uses**. Two existing review
summaries/anchors remain; their scope notes are updated without duplicate credit.
Actual qualification includes 783 Java tests, 168 original cases, 27 replays,
37 workflow refusal/runtime/intake controls and 195 typed birth-time capture
audits; 18 source/transaction/time tests pass on each host. Linux checks cover
source/metadata, not Linux R fits. The full 851-entry manifest and styled installed
desktop/mobile checks pass. Preserve private evidence and pre-fix producers;
old source-bound readers need their historical contexts. Use current STATUS-v2
and the new checkpoint readers. Next: FUSION/g:Profiler and other high-impact
gaps plus 1,057 use reviews. The full 250-paper goal is unfinished. Lower entries
are historical where superseded; do not refresh old hashes.

**Open check:** project-wide `checkWebsite` fails on 33 unchanged existing
Markdown vignettes missing scientific-citation panels. The checkpoint lists
each file and the required repair. This is separate from passing scoped
GenomicRanges/source/catalog/UI checks; no release readiness is claimed.

**Latest validation: [atomic fixture follow-up and current verifier](PROCESS_OWNERSHIP_FIXTURE_CHECKPOINT_2026-11-22.md).**
The original safety packet is preserved at its declared baseline. Use the new
`STATUS-v2.json`/`verify_handover.py` source context after the test-only atomic
ready-file fix. Production JAR bytes and scientific/catalog scope are unchanged.

**Current: [process safety, saved draft and exact remaining work](HANDOVER_2026-11-22_PROCESS_SAFETY.md).**
**An unrelated older process may have been terminated by a superseded test.**
Read the incident and required actions before resuming. Pre-fix external-worker
JARs must not be run; retain them as historical evidence. The source safety fix
uses birth-checked immediate edges and identity-bound cleanup; its actual focused
test receipts do not requalify all upstream tools. GenomicRanges draft source is
saved separately on `codex/genomicranges-runtime-handover-20261122`, unqualified,
with zero new credit. Totals stay 148 scoped families,1661 reviewed/1062 pending
uses. Resume packaged qualification with a corrected NEW producer, curate five
pending GenomicRanges roles, then continue high-impact families and the full
250-paper objective. Private runtimes/evidence and historical blocked exports
remain local. Preserve all existing worktrees and transfer ignored data privately.
Lower entries are historical and superseded where this handover says so.

**Current: [handover, remaining work and private transfer](HANDOVER_2026-11-22_GENOMICRANGES.md).**
The 250-paper collection is complete; the full implementation goal is unfinished.
Current main includes qualified original SKAT2.2.5 and catalog admission: **148
scoped families (27 native +121 upstream),1661 reviewed/1062 pending uses**;
446 labels,485 definitions,2723 observations. The new GenomicRanges Java component
has original1.64.0 scalar promoter/boundary references (17 cases/4096 artificial
ranges); its saved normal-build result gives actual component/regression coverage.
It is not a complete S4 adapter and adds **zero family credit or reviews**.
Exact1.44.0/1.58.0/1.60.0 source archives and private portable R4.1.0 are saved;
historical dependency installs, full adapter, RUN/VERIFY/REPLAY and admission are
pending. Next: finish GenomicRanges, then high-impact FUSION/g:Profiler and other
gaps, plus1062 use reviews and missed-tool screening. Preserve **70 worktrees**,
old qualified JARs, private runtimes, primary text and complete failed evidence;
GitHub alone is insufficient for machine handover. Read SKIP3/FAIL2 remedies and
the blocked historical-export scope in the handover. Cell Ranger stays excluded;
both unfinished reports stay off Pages. No release or full-goal completion.
Lower entries retain historical counts and are superseded where stated.

**Current: [ACAT admitted; source crosswalk and next implementation](ACAT_SKAT_CATALOG_CHECKPOINT_2026-11-22.md).**
One native ACAT 0.91 prepared-column combination family is now credited, with
22 reviewed ACAT/SKAT/SKAT-O roles and the recovered P127 SKATO observation.
Counts are **147 scoped families (27 native + 120 upstream), 1661 reviewed uses
and 1062 pending**; 250 papers, 446 labels, 485 definitions and 2723 observations.
All 1639 prior reviews and 2701 unrelated observations are preserved. Each host
passes 32 model/transaction tests plus four actual source refusals; independent
Windows/Linux source and installed audits agree, with the full 847-member manifest.
Styled preview/installed desktop/mobile checks cover all 22 rows and warnings.
Native scientific source and JAR remain unchanged from actual clean sa-1/f66c8e5e,
with its 500-test-per-JVM qualification rechecked rather than refit. SKAT/SKAT-O
retain method-overlap status. Next: explicit standalone SKAT adapter and P246
supplement recovery, then FUSION/GenomicRanges/g:Profiler and other high-impact
gaps plus 1062 use reviews. Preserve provider, comparator, reused-result and
unknown-edition distinctions. **Transfer ignored runtimes/JARs, primary text and
complete private/failed evidence separately before machine retirement.** All
65 preceding worktrees are preserved (current owner 66). Read SKIP3/FAIL2 remedies
in the checkpoint. Cell Ranger stays excluded; unfinished reports remain off
Pages. The full objective remains unfinished. Lower entries retain historical counts.

**HANDOVER: [native ACAT checkpoint, transfer paths and exact next work](HANDOVER_2026-11-22_ACAT_SKAT.md).**
The new global acat-tools command provides native ACAT0.91 matrix combination
and RUN/VERIFY/REPLAY captures. The final normal build and packaged Windows21,
Windows25 and Linux21 JVMs each pass500 focused tests, including274 original
ACAT cases,192 R column sum/mean pairs and the actual directory-alias replay
regression. All22440 unchanged preceding JAR payloads are exact;the dispatcher
is the sole modified preceding payload,with ten new payloads. The earlier
499-test build and failed alias probe remain labelled historical/unadmitted.
**Catalog totals stay146 scoped families,1639 reviewed/1083 pending;zero new
family credit.** The full 250-paper objective remains unfinished. Finish the
ACAT/SKAT/SKAT-O source review,implement a typed standalone SKAT upstream adapter,
then continue FUSION,GenomicRanges,g:Profiler and other high-impact gaps.
SKAT2.2.5 is privately installed and eight direct synthetic fits completed;
these are probes,not an execution adapter. All64 preceding worktrees are
preserved(current owner65). The23 older shared-root variants are archived
without replacing current main files. **Transfer ignored JARs,runtimes,private
primary text and complete scientific/failed evidence separately before machine
retirement;handle retained test junctions/symlinks explicitly.** Read the
handover's prominent SKIP3/FAIL2 remedies. Cell Ranger stays excluded. No release,
explicit Pages publication,whole-paper or full-goal completion is claimed.
Lower entries preserve historical checkpoints and their then-current counts.

**Current: [QTLtools admitted, exact remaining work and private transfer](QTLTOOLS_CATALOG_CHECKPOINT_2026-11-22.md).**
QTLtools now has one scoped upstream family and nine primary-bound reviews.
Counts are **146 scoped families (26 native +120 upstream),1639 reviewed uses and
1083 pending**;250 papers,446 labels,485 definitions and2722 observations remain
intact. All1630 older reviews,2713 unrelated observations,445 inventory rows and
484 definitions are preserved. Both Windows/Linux source and installed audits pass
with the complete844-member manifest.32 model/transaction tests and4 actual source
refusals pass per host. Styled preview/installed desktop/mobile checks cover all
nine rows,warnings and counts. Scientific code/JAR is unchanged from qualified
qt-3;no model refit or extra native family is claimed. P190 supplement now resolves
the execution use while its edition/adaptive wording stays explicit. Preserve
the other paper-specific grouping,mode,radius,match,quan/mapping and citation27
distinctions. All63 preceding owners are preserved(current owner64). **Transfer
ignored JARs,runtimes,private XML/PDF/renders,reader dependency and complete failed
evidence separately before machine retirement.** Resume high-impact SKAT/SKAT-O
and ACAT gap inspection,then remaining methods and1083 individual use reviews.
Cell Ranger stays excluded;unfinished reports remain off Pages. The full 250-paper
objective remains active and unfinished. Lower entries retain historical counts.

**Current: [qualified QTLtools workflows and exact next work](QTLTOOLS_WORKFLOW_CHECKPOINT_2026-11-21.md).**
The source-built JAR now provides global qtltools-tools RUN/VERIFY/REPLAY for ten
prepared operations,exact original1.1/1.2/1.3.1 builds and native1.3.1 fdensity.
All680 focused tests pass per normal build and Windows21/25/Linux21 packaged JVM.
All243 actual current operation requests match expected outcomes:237 complete,
six retained original signal errors. All138 replays preserve full exports and
parent seals,including13 cross-host replays. All324 complete direct-original
files/15456 lines match. Fourteen actual resealed contradictions are refused;
missing/wrong providers skip and a real timeout closes both owned groups.
All22428 preceding JAR payloads stay exact;only the reviewed dispatcher changes.
All62 preceding owners remain unchanged (current owner63). Eleven synthetic inputs
regenerate byte-identically;all4254 captured inputs/935 BAM-VCF copies are verified
artificial. Failed compiles,old semantics and the initial verifier gap are retained.
**Counts stay145 scoped families,1630 reviewed/1092 pending;catalog admission is
next,with no new family credit here.** Review the nine source roles without
inventing P190's edition,bare-grp grouping or an adaptive permutation scheme,then
continue high-impact GWAS/omics gaps and1092 use reviews. **Transfer ignored
JARs,runtimes,private primary context and complete private/failed evidence separately
before retiring this machine.** Read the checkpoint's prominent SKIP3/FAIL2/null
actions. No release,Pages deployment,whole-tool,paper or goal completion is claimed.
Lower entries retain historical checkpoints and their then-current counts.

**HANDOVER: [QTLtools drafts, exact resume steps and remaining work](HANDOVER_2026-11-21_QTLTOOLS.md).**
Collection is complete at **250 papers**; implementation is unfinished. Canonical
counts remain **145 scoped families (26 native +119 upstream),1630 reviewed and
1092 pending uses**. The qualified P103 native fdensity library API remains the
usable baseline. Six exact workflow drafts are saved outside compiled sources;
three Java classes and the synthetic generator compile, Python syntax/profile
checks pass, but no workflow scientific execution or CLI qualification is claimed.
All **61 preceding worktrees** and Git-visible variants are preserved; publication
owner is62nd. Next: review process supervision, run artificial inputs against all
three exact editions, implement output admission and RUN/VERIFY/REPLAY, qualify
normal-JAR/global commands, then source-bound QTLtools admission and high-impact
GWAS/omics gaps plus1092 use reviews. **Transfer ignored JARs,runtimes,full text,
private author source and complete private/failed evidence separately before
retiring this machine.** The handover explains SKIP3/FAIL2 and exact remedies.
No new family credit, release, Pages deployment or whole-goal completion.
Lower entries preserve historical checkpoints and their then-current counts.

**Current: [native QTLtools fdensity API and exact next work](QTLTOOLS_FDENSITY.md).**
Native Java now implements the selected1.3.1 fdensity counting operation on
declared valid BED intervals. All588 focused tests pass per normal build and
packaged Windows21/25/Linux21 JVM. The576 actual reference cases retain569
completed outputs,seven original errors and2838 complete bins. The original
small-tree input-order guard is preserved;the initial313-failure build is
retained and unadmitted. All22,425 preceding JAR payloads stay byte-identical,
with four new native classes. The public example passes on three JVMs.
This is a library API;the full QTLtools workflow/global CLI is pending. **Counts
stay145 scoped families,1630 reviewed/1092 pending uses;zero new family credit.**
A fresh all 250 source scan finds nine QTLtools-positive papers/19 pointers,
covering reported1.1,1.2 and1.3.1 roles. P190's executable binding remains
unresolved. **Next: exact-edition cis/trans,conditional,MBV andquan adapters,
historical-edition verification,then cumulative source review/admission and
remaining high-impact GWAS/omics gaps.** Preserve59 preceding owners. Native use
needs Java only;upstream controls have separate private dependencies. **Transfer
ignored JARs,runtimes,full text,author source and full private/failed evidence
separately before retiring this machine.** Both reports stay off Pages;no release
or full-goal completion is claimed. Lower entries retain historical checkpoints.

**Current: [applied Monocle admission and next high-impact work](MONOCLE_ADMISSION_CHECKPOINT_2026-11-21.md).**
The catalog now has **145 scoped families (26 native +119 upstream)**. Nine
Monocle scopes and one related py-monocle policy note are corrected; no review
or observation is appended. Counts remain250 papers,2722 observations,1630
reviewed/1092 pending uses, with258 missing and29 method-overlap labels.
Final41 tests/eight source refusals pass on each host;four actual archive,
fixture/transcript corruptions are refused. Installed Windows/Linux verification
with fresh all 250 source audits and desktop/mobile report checks pass. Independent
readback confirms10 scope-only review edits,445/484 unrelated definitions and
all838 prior manifest members,now841. Original proof/inverse records are retained.
Scientific/build code stays at the qualified889-test P99 baseline;29 retained
current-JAR original-R scientific files are verified without refitting models.
Initial filename-collision refusals and the WSL Git-path failure remain preserved.
The packet reader supplies an owned Git launcher when needed. **Next: high-impact
QTLtools/GWAS source and implementation work,plus1092 individual-use reviews.**
Preserve58 preceding owners. **Transfer ignored runtimes,JARs,full text,private
author source and complete private evidence separately before retiring this
machine.** Both reports remain off Pages;no release or goal completion is claimed.
Lower entries retain historical checkpoints and their then-current counts.

**HANDOVER: [unapplied Monocle plan and exact remaining work](HANDOVER_2026-11-21_MONOCLE_CATALOG.md).**
The collection is complete at **250 papers**; implementation remains unfinished.
Canonical counts stay **144 scoped families (26 native +118 upstream), 1,630
reviewed and 1,092 pending uses**. The qualified P99 baseline below remains usable.
The new catalog plan and fresh inspection pass, as do 41 tests/eight refusals on
each host and desktop/mobile preview checks. Four current-JAR original-R actions
match 29 complete retained scientific files. **The 145-family state is unapplied.**
Next: finish guarded nine-role admission and the related py-monocle note, installed
Windows/Linux verification/UI and transition readback, then high-impact GWAS/omics
gaps and 1,092 use reviews. No new reviews or family credit are added here.
Exact drafts and Git-visible variants from **57 existing worktrees** are saved;
the publication owner is58th. All30 canonical files, production science and site
remain unchanged. **Transfer ignored runtimes, JARs, full text, private author
source and complete private evidence separately before retiring this machine.**
The handover gives restoration paths, license decisions and prominent SKIP3/FAIL2
actions. Both unfinished reports stay off Pages. No release or goal completion
is claimed. Lower entries retain historical checkpoints and then-current counts.

**Current: [native responses, global Monocle stages and exact next work](MONOCLE_RESPONSES_CHECKPOINT_2026-11-21.md).**
The source-built JAR supplies explicit native response/metadata/design preparation,
RUN/VERIFY/REPLAY and exact global1.0.0 graph/neighbor/weight routes. All **889
focused tests** pass per Windows Java21/25 and Linux Java21 packaged JVM. Six
actual preparations match984 original values and replay/verify on three hosts;
admitted inference matches54 original tests/378 fields. Three entire degenerate
families are deliberately refused; all66 original R test returns are retained.
Global graph operations and both neighbor engines retain complete model replays,
fresh original comparisons and three-host verification. All22,417 preceding
scientific payloads remain exact; only the reviewed dispatcher changes,with7
native class additions. The R serialization-state cause is reproduced; old
failed runs/hashes and original/native numerical differences remain preserved.
All **55 preceding owners** and30 canonical files are preserved (56 worktrees).
Counts stay **144 scoped families,1630 reviewed/1092 pending**; no helper credit.
**Next: guarded nine-role Monocle admission/stale-note correction without duplicate
reviews,then highest-impact GWAS/omics gaps and1092 individual-use reviews.**
Preparation admits no gene test,root,UMAT/UMAP recipe or whole-paper result.
**Transfer ignored runtimes,JARs,full text,private author source and complete
private evidence separately before retiring this machine.** The checkpoint gives
exact recovery paths and prominent SKIP3/FAIL2 actions. Both unfinished reports
stay off Pages; no release or full-goal completion is claimed. Lower entries
retain historical checkpoints and their then-current counts.

**HANDOVER: [response draft, remaining work and exact resume steps](HANDOVER_2026-11-21_RESPONSES.md).**
The collection is complete at250 papers; implementation remains unfinished.
Counts stay **144 scoped families (26 native +118 upstream),1630 reviewed and
1092 pending uses**. The qualified824-test graph checkpoint below remains the
usable baseline. Latest response-preparation/dispatch drafts and the seven-test
draft are preserved outside compiled sources; the original fixture is missing.
The six-case/66-test R attempt failed its final serialized-body hash guard and
is **unadmitted**. Later strict source equality diagnosis preserves the one-byte
discrepancy; it does not repair the run. **Next: guarded source diagnosis, fresh
reference/fixture, API and actual command tests, normal-JAR qualification, then
bounded Monocle admission and highest-impact GWAS/omics gaps and1092 reviews.**
All **54 original worktrees** and Git-visible variants are saved; the publication
owner is55th. Canonical catalog, production science and site remain unchanged.
**Transfer ignored runtimes,JARs,full text,private author source and complete
private evidence separately before retiring this machine.** The handover gives
prominent warning/error recovery, license decisions and exact restoration paths.
Both unfinished reports stay off Pages. No new family credit or goal completion
is claimed. Lower entries retain historical checkpoints and then-current counts.

**Current: [qualified original1.0.0 graph stage and exact next work](MONOCLE100_GRAPH_CHECKPOINT_2026-11-21.md).**
The normal JAR supplies prepared-CDS LEARN/ORDER/RUN and VERIFY/REPLAY. All824
focused tests pass per Windows Java21/25 and Linux Java21 packaged JVM; a second
normal build produces identical bytes. All23 actual expectations pass (18 graphs,
five retained failures/refusals). Original-reference comparisons, including fresh
public-example calls, match19 learned CDS,21 output CDS,16 orderings and26 RNG
records; three original errors and two declared convergence refusals are retained.
All three public operations pass complete replays and three-host verification.
Five real no-result controls and two actual namespace-change refusals pass. Both
neighbor engines retain their74 weights,21 inference fields and complete replays.
All22,403 preceding JAR payloads remain exact; only two reviewed shared-runtime
classes change,with13 new graph payloads. Preserve **53 worktrees** and30 unchanged
canonical files. Counts stay **144 scoped families,1630 reviewed/1092 pending**.
**Next: P021 preparation/modified-test scope, global/bounded Monocle admission
without duplicate reviews, then remaining high-impact omics/GWAS gaps/reviews.**
P021 UMAT is not renamed UMAP. Graph/pseudotime is not a gene test or verified
biological direction. **Transfer ignored runtimes,JARs,full text,author source
and complete private evidence separately before retiring the machine.** The
linked checkpoint gives exact paths and prominent SKIP3/FAIL2 recovery. Both
reports stay off Pages; no release or whole-goal completion is claimed. Lower
entries retain historical checkpoints and their then-current counts.

**HANDOVER: [unfinished graph draft and exact next actions](HANDOVER_2026-11-21_GRAPH.md).**
The corpus is complete at250 papers; the full implementation goal is unfinished.
Counts stay **144 scoped families,1630 reviewed/1092 pending**. The new original
Monocle3 package1.0.0 graph draft passes strict quick compilation and earlier
small pilots, but the final18-package/error-RNG edits are not live-qualified.
Its21 direct-original reference cases define16 successes,three original errors
and two convergence refusals; the adapter has not passed that matrix. Four new
classes,one shared-runtime extension and graph resources are saved outside the
compiled tree. The last qualified716-test neighbor baseline remains unchanged.
All **52 worktrees** and their Git-visible dirty variants are preserved. **Next:
fresh final-source captures, complete original-object comparisons, contracts,
normal-JAR/three-host/failure/replay validation, then bounded Monocle admission
and remaining high-impact gaps/reviews.** Nine Monocle summaries are already
reviewed: do not duplicate them. **Transfer ignored runtimes,JARs,full text,
author source and complete private evidence separately before retiring this
machine.** The linked handover gives exact paths and prominent SKIP3/FAIL2
recovery. Both reports remain off Pages; no release or goal completion is claimed.
Lower entries retain historical checkpoints and their then-current counts.

**Current: [qualified original1.0.0 neighbors and exact next work](MONOCLE100_NEIGHBORS_CHECKPOINT_2026-11-21.md).**
The normal JAR now supplies complete prepared-CDS original RANN,explicit original/
Java weight engines and RUN/VERIFY/REPLAY. All716 focused tests pass per normal
build and Windows Java21/25/Linux Java21 packaged JVM. All66 execution expectations
pass (50 complete graphs,16 retained failures); independent original calls match
66 nearest returns,25 listw objects,eight errors and66 RNG records. Both public
examples match21 original-spdep fields,perform complete-object replays and verify
on three hosts. Five real Java/R no-result controls and eight process-only controls
pass. All22,383 preceding JAR payloads,30 canonical files and **50 worktrees** remain
preserved. The locale-sensitive guard is fixed; old failed attempts/hashes remain.
Counts stay **144 scoped families,1630 reviewed/1092 pending**,with zero duplicate
helper credit. **Next: original1.0.0 graph/preparation and P021's modified-test
scope,then bounded Monocle admission and remaining high-impact work/reviews.**
Monocle source summaries already exist; do not add duplicate reviews. **Transfer
ignored runtimes,JARs,full text,author source and complete private evidence
separately before retiring the machine.** Read the linked checkpoint's exact
paths and prominent SKIP3/FAIL2 recovery. Both reports stay off Pages; no release
or full-goal completion is claimed. Lower entries retain historical checkpoints.

**HANDOVER: [21 November 2026 unfinished neighbor adapter and exact next actions](HANDOVER_2026-11-21_NEIGHBORS.md).**
The corpus is complete at250 papers; totals remain **144 scoped families,1630
reviewed uses and1092 pending**. The latest Monocle1.0.0 neighbor adapter failed
its SLAM function guard and admitted no graph or statistical result. Five Java
drafts and 11 resources are preserved byte-exact outside compiled sources. The
preceding native weight component remains qualified; its636 tests per JVM are
recorded prior results. This handover adds no scientific qualification or credit.
All **49 worktrees** are preserved and all Git-visible dirty variants are saved
in the new checksummed packet. **Next: diagnose the canonical guard, complete
admission/resource/process controls, qualify the normal JAR and audit P021/Monocle
roles**, then continue high-impact gaps and1092 reviews. **Transfer ignored
runtimes, JARs, full text, author source and complete private evidence separately
before retiring this machine.** The linked handover gives exact paths, commands,
priorities and prominent SKIP3/FAIL2 recovery. Both reports remain off Pages;
the overall goal is unfinished. Lower entries retain historical checkpoints.

**Current: [Monocle1.0.0 native weights and exact next work](MONOCLE100_CHECKPOINT_2026-11-21.md).**
The source-built JAR now includes a Java weight-selection API and standalone
command, with25 successful original graph comparisons and eight retained original
failures across33 controls. All636 focused tests pass in the normal build and
per Windows Java21/25 and Linux Java21 packaged JVM. Three actual public examples
preserve74 exact weights and match21 original-spdep inference fields. All22,378
preceding JAR payloads remain exact. Fresh250-paper/nine-role and cumulative
catalog checks pass on both hosts. Counts stay **144 scoped families,1630 reviewed
and1092 pending**, with zero new family credit. **Next: original1.0.0 nearest-
neighbor/graph integration and P021 preparation**, then bounded Monocle admission
and the remaining high-impact gaps/reviews. Preserve all **48 worktrees** and
separately transfer ignored runtimes, JARs, full text, author source and complete
private evidence with checksums. The linked checkpoint gives exact paths and
SKIP3/FAIL2 recovery. Both reports stay off Pages; the full goal remains unfinished.
Lower entries retain historical checkpoints and their then-current counts.

**Start here: [21 November 2026 catalog handover and exact remaining work](HANDOVER_2026-11-21_CATALOG.md).**
The collection is complete at 250 papers. TwoSampleMR is now admitted as one
upstream family with fourteen reviewed source roles, preserving all 1,616 earlier
reviews. Current totals are **144 scoped integrations (26 native +118 upstream),
1,630 reviewed uses and 1,092 pending**, with 259 missing and 29 method-overlap
labels. The 838-member manifest, thirty model/transaction tests and sixteen source
controls per host, fresh Windows/Linux verification, six CLI refusals, independent
readback and desktop/mobile reports pass. Scientific sources and the prior
858-test producer remain unchanged. **Next: remaining individual reviews and
high-impact scoped gaps**, beginning with existing Monocle development evidence
and omics/GWAS candidates in the linked priority list. Preserve all **47 worktrees**.
**Transfer ignored runtimes, JARs, full text, author source and complete private
evidence separately with checksums; GitHub is not a machine backup.** The linked
handover gives exact paths, recovery commands and prominent skip/error actions.
Both reports remain off Pages. The full goal is unfinished; lower entries retain
historical checkpoints and their then-current, superseded counts.

**Current: [global TwoSampleMR command and catalog admission next](TWOSAMPLEMR_GLOBAL_CHECKPOINT_2026-11-21.md).**
The source-built JAR exposes **twosamplemr-tools** for all seven exact profiles.
All858 tests pass per Windows Java21/25 and Linux Java21; seven global examples,
seven real replays and seven Linux R-free verifications pass. Fresh original
calls match50 complete returns/RNG. Ten CLI refusals admit no results; six
neighbor help outputs remain exact. Only the reviewed root dispatcher changes
among22,375 preceding JAR payloads; all original scientific classes/resources
remain exact. Fresh all 250/14-role audits and16 source refusals pass per host;
the unchanged preceding PEER catalog owner verifies independently. All46
worktrees,27 canonical files and private runtimes remain preserved. **Next:
guarded TwoSampleMR catalog admission**, then remaining high-impact scopes and
individual reviews. The linked plan's proposed counts are unapplied: current
totals stay143 scoped families,1,616 reviewed/1,104 pending with zero new credit.
Both reports stay off Pages; transfer ignored runtimes/JARs/full text/private
evidence separately with checksums. The full goal is unfinished; lower entries
retain prior checkpoints.

**Current: [original0.6.8 local clumping and ordered remaining work](TWOSAMPLEMR_HISTORICAL_CLUMP_CHECKPOINT_2026-11-21.md).**
The normal JAR passes **812 tests** per Windows Java21/25 and Linux Java21,
25 actual expectations (21 completed selections),14 missing/failed/source/lifetime
controls, three real replays, three examples and five Linux R-free verifications.
Fresh original calls match **81 complete returns/RNG**; three error comparisons
match class/static header/RNG while retaining volatile logs. All149 tagged
TwoSampleMR functions and seven ieugwasr functions are guarded; the two observed
provider bindings are restored. All22,357 preceding JAR payloads, private runtimes,
27 canonical files and45 worktrees remain preserved. New static P157/P177 code
attribution is a proposal: archived bidirectional MR for P157; explicit separate
IVW provider and inferred median/mode provider for P177. **Next: remaining
provider/API/source gaps, global registration and guarded admission.** Counts
stay143 scoped families,1,616 reviewed/1,104 pending with zero new credit. Both
reports stay off Pages. Transfer ignored runtimes/JARs/full text/private evidence
separately with checksums. The full goal is unfinished; lower entries retain history.

**Current: [historical TwoSampleMR normal-JAR execution and remaining work](TWOSAMPLEMR_HISTORICAL_CHECKPOINT_2026-11-21.md).**
All49 normal-JAR cases match expected outcomes (45 successful, four original rank
errors); fresh tagged namespaces match121 complete returns and four errors/RNG.
Four real replays preserve parent files/exports, four public examples pass,16
missing/failed/source/lifetime controls reject result admission and seven Linux
R-free verifications pass. Direct replay/example comparisons bring the total to
**147 complete original returns**. The unchanged producer retains769 packaged
tests per Windows Java21/25 and Linux Java21. All44 worktrees,27 canonical files
and the preceding private runtimes remain preserved. **Next: original0.6.8 local
clumping, provider/dependency profiles, P157/P177 attribution, global registration
and guarded admission.** Counts stay143 scoped families,1,616 reviewed/1,104
pending, with zero new credit. Transfer ignored runtimes/JARs/full text/private
evidence separately with checksums. Both reports stay off Pages; the full goal
remains unfinished. Lower entries retain prior checkpoints.

**Current handover: [historical TwoSampleMR and exact next actions](HANDOVER_2026-11-21_HISTORICAL_TWOSAMPLEMR.md).**
Four source-tagged editions now have compiled development adapters for formatting,
harmonization, MR/sensitivity/modes and multivariable preparation. All **769 focused
tests** pass in the normal build and per Windows Java21/25 and Linux Java21 packaged
JVM; all **22,335 prior JAR payloads** remain exact. An earlier quick-compiled pilot
matches 120 full original returns and four raised errors, including RNG endpoints;
that comparison is **not normal-JAR live execution qualification**. Actual normal-JAR
analyses/replays/timeout controls, historical clumping, provider/source attribution,
global registration and guarded catalog admission remain open. **0.4.9 uses a
documented documentation-only build; dependency-era reproduction is not established.**
Counts stay **143 scoped families, 1,616 reviewed uses and 1,104 pending**, with zero
new credit. Preserve all **43 worktrees**. Ignored exact runtimes, JARs, full text
and complete private evidence need a separate checksummed transfer. Both literature
reports stay off Pages; the full goal is unfinished. Use this linked handover first;
lower entries retain earlier checkpoints.

**Current: [original local-clumping qualification and ordered remaining work](TWOSAMPLEMR_CLUMP_CHECKPOINT_2026-11-21.md).**
The normal JAR now supplies standalone original local clumping RUN/VERIFY/REPLAY.
All **707 focused tests** pass per Windows Java21/25 and Linux Java21. Twenty-one
normal selections, four original/path failures, eleven missing/failed/lifetime
controls, three real replays, three public examples and five Linux R-free checks
pass. **81 complete direct-original return/RNG comparisons** match; all 22,320
preceding JAR payloads and 5,765 private-runtime files remain exact. Original R
execution remains Windows-only. **Next: reported historical editions, provider/
dependency profiles, P157/P177 attribution, global registration and guarded catalog
admission.** Counts stay **143 scoped families, 1,616 reviewed uses and 1,104
pending**, with zero new credit. Preserve all **42 worktrees** and separately
transfer ignored runtimes, JARs, full text and complete private evidence with
checksums. Both literature reports stay off Pages; the full goal is unfinished.
Lower entries retain historical checkpoints, including the superseded drafts.

**Start here: [21 November 2026 handover, local-clumping draft and ordered next actions](HANDOVER_2026-11-21_LOCAL_CLUMPING.md).**
The qualified prepared-data workflows are on main; the newest original local
clumping work is **unfinished development**, saved outside the compiled source
tree. The R prototype has 25 controls (21 successful, four expected failures).
An earlier suite has 53 complete direct-original return/RNG identities; that
comparison has not been repeated for the latest suite. Three Java classes,
normal-JAR qualification, historical editions, source attribution, global
registration and catalog admission remain open. Counts stay **250 papers,
143 scoped families, 1,616 reviewed uses and 1,104 pending**, with no new credit.
The linked historical snapshot retains 2,177 Git-visible dirty files from the
40 predecessor worktrees. Preserve all **41 worktrees**. **Transfer ignored runtimes, JARs, full primary
text and complete private evidence separately with checksums; GitHub is not
a machine backup.** The linked handover gives exact paths, recovery instructions
and priorities. Both literature reports stay off Pages. The full goal is
unfinished; lower entries retain historical checkpoints.

**Current: [original TwoSampleMR workflows and ordered remaining work](TWOSAMPLEMR_WORKFLOW_CHECKPOINT_2026-11-21.md).**
The normal JAR now supplies standalone original-package RUN/VERIFY/REPLAY for
MR, harmonization, four sensitivity stages and multivariable preparation. All
667 tests pass per JVM on Windows21/25 and Linux21; 152 source-defined namespace
functions are guarded without rewriting. Seven actual normal-JAR cases, ten
missing/failed controls, three real replays, seven Linux R-free verifications,
three public examples and 28 complete direct-original return/RNG comparisons
pass. All 22,308 preceding JAR payloads remain exact. **Next: local clumping,
historical editions, optional/dependency profiles, author attribution, global
registration and guarded catalog admission.** Counts remain **143 scoped
families, 1,616 reviewed uses and 1,104 pending**, with zero new TwoSampleMR
credit. Preserve all **40 worktrees**. The self-contained private runtime census
pins 5,765 files and 96 package identities, relative to a separate system R4.6.1.
Transfer ignored runtimes, JARs, full primary text and complete evidence separately
with checksums. Both literature reports stay off Pages; the full goal is unfinished.

**Current: [native TwoSampleMR statistics and exact remaining work](TWOSAMPLEMR_NATIVE_CHECKPOINT_2026-11-21.md).**
The normal JAR supplies eight deterministic source-bound methods, median points
and median inference from supplied sampled effects. All 638 tests pass per JVM
on Windows Java 21/25 and Linux Java 21; 630 unchanged-source R calls, actual
examples, fourteen source-role proposals and sixteen source refusals per host
are retained. All 22,297 preceding JAR payloads remain exact. **Full workflows,
historical editions, harmonization/clumping, modes, global registration and
catalog admission remain open.** Counts stay **143 scoped families, 1,616
reviewed uses and 1,104 pending**; there is no new catalog credit. Preserve all
**39 worktrees** and separately transfer ignored JARs, upstream archives, primary
full text and complete private evidence with checksums. The linked checkpoint
gives source/version boundaries, warnings, retained failed attempts and exact
resume paths. Both literature reports stay off Pages; the full goal is unfinished.

**Current: [PEER catalog admission and higher-impact next work](PEER_CATALOG_CHECKPOINT_2026-11-21.md).**
One original dense PEER upstream family and eighteen source-role reviews are
admitted. Only P074/P107/P169 observations are added; all 1,598 earlier reviews
remain exact. Totals are **143 scoped families (26 native +117 upstream), 1,616
reviewed uses and 1,104 pending**, with 2,720 observations and 835 manifest entries.
Guarded plan/inspect/apply/fresh verify, 22 model/transaction plus sixteen source
controls per Windows/Linux host, six CLI refusals and local desktop/mobile
reports pass. Scientific sources/producer are unchanged; legacy native PEER is
unqualified. **Next: TwoSampleMR**, remaining individual reviews and implementation
gaps. Preserve all **38 worktrees** and separately transfer ignored runtimes,
JARs, primary full text and complete private evidence with checksums. The linked
checkpoint records inherited descriptive-field differences and the pre-existing
full website citation-check failure. Both reports remain off Pages; the full
goal remains unfinished. Lower entries retain historical checkpoints.

**Start here: [21 November 2026 PEER handover and exact remaining work](HANDOVER_2026-11-21_PEER.md).**
The normal JAR exposes `peer-tools` RUN/VERIFY/REPLAY against the pinned original
dense FP32 core. All 26 configured tests pass on Windows Java 21/25 and Linux
Java 21; six examples, three cross-host/global replays, original-state comparisons,
18 source-role proposals and both saved evidence readers pass. **PEER catalog
admission remains next**, followed by TwoSampleMR. Official totals remain **142
scoped families, 1,598 reviewed uses and 1,119 pending**. Legacy native PEER is
unchanged and has no stock-output qualification. Preserve all **37 worktrees**.
**Ignored runtimes, producer JARs, primary full text and complete private evidence
need a separate checksummed transfer; GitHub is not a complete machine backup.**
Read the linked warning recovery and exact resume paths. Both literature reports
stay off Pages. The full website gate has a confirmed pre-existing missing-citation
failure in `broad-gsea-tools.md`; the changed PEER page is checked separately.
The full goal remains unfinished; lower entries retain history.

**Current: [limma/voom catalog admission and prioritized next work](LIMMA_CATALOG_CHECKPOINT_2026-11-21.md).**
Limma is one upstream family; voom is a validated alias with zero extra credit.
The guarded transition preserves all 1,575 earlier reviews and appends 23 source
roles. Totals are **142 scoped families (26 native +116 upstream), 1,598 reviewed
uses and 1,119 pending**, with 2,717 observations and 832 clean manifest entries.
Plan/inspect/apply/fresh verify, 18 model/transaction tests plus 15 source controls
per Windows/Linux host, six CLI refusals and preview/installed desktop/mobile
checks pass. Scientific sources and producer remain unchanged. Next: PEER, then
TwoSampleMR, and remaining individual source reviews. Preserve all **36 worktrees**
and separately transfer ignored exact runtimes, JARs, full text, linked author
source and complete private evidence with checksums. Both reports stay off Pages;
the full goal remains active and unfinished. Lower entries retain history.

**Current: [global limma command and 23 source-role proposals](LIMMA_GLOBAL_CHECKPOINT_2026-11-21.md).**
The source-built JAR exposes limma-tools RUN/VERIFY/REPLAY, with unchanged science
payloads. All 78 packaged tests pass per JVM on Windows Java 21/25 and Linux Java 21; six
original-R examples, eight real replays, 18 positive global verifications, exact
neighbor help and 22 prior root/GCTA regressions pass. A fresh all 250 source audit
reviews 18 limma and 5 voom labels across 18 papers, with pinned code attribution
for P183/P203 and explicit provider/version gaps. Canonical admission is next:
voom must add zero second-family credit. Counts remain 141 families, 1,575 reviewed
and 1,140 pending. Preserve all 35 worktrees and separately transfer ignored exact
runtimes, JARs, full text and complete private evidence. Both reports stay off Pages;
the full goal remains active and unfinished. Lower entries retain history.

**Current: [limma normal-JAR execution qualification and remaining work](LIMMA_WORKFLOW_QUALIFICATION_2026-11-21.md).**
The observer now preserves original errors/returns even with incomplete locals
or failed journal writes. Forty-six fresh normal-JAR analyses match 169 complete
stock-original returns exactly; all 72 packaged tests pass per JVM on Windows21/25
and Linux21. Eight actual replays preserve parent files and exports; owned timeout
parent/child cleanup, invalid-original-model failures and six executed examples
pass. Global registration, source-role/catalog admission and older editions remain
open. Totals stay **141 families, 1,575 reviewed uses and 1,140 pending**.
Preserve all **34 worktrees** and separately transfer ignored runtimes, exact
JARs, primary full text and complete private evidence. Both reports stay off Pages.
The full goal remains active and unfinished; lower entries retain history.

**Latest handover: [21 November 2026 limma workflows and exact remaining work](HANDOVER_2026-11-21_LIMMA_WORKFLOWS.md).**
The standalone original-R adapter saves six prepared-data operations and 45
synthetic execution captures with exact independent complete-object comparisons.
The corrected normal build passes all 69 focused tests; the first failed harness
attempt remains retained. Full live normal-JAR/cross-host qualification, observer
error-path review, a tiny positive probability control, global CLI registration,
historical editions and source-role/catalog admission remain open. Totals stay
**141 families, 1,575 reviewed uses and 1,140 pending**; no new catalog credit.
Preserve all **33 worktrees** and transfer ignored exact runtimes, producer JARs,
primary full text and complete private evidence separately with checksums.
Both literature reports remain off Pages. The full goal remains unfinished.
Use this handover first; the lower entries retain historical checkpoints.

**Current: [native limma variance qualification and remaining work](LIMMA_VARIANCE_CHECKPOINT_2026-11-20.md).**
The normal JAR now contains source-matched limma3.68.5 variance components.
All 379 tests and 23,873 original field comparisons pass per JVM on Windows21/25
and Linux21, with actual examples and all 23,548 old JAR payloads unchanged.
The expanded all 250 source audit classifies 20 candidates, including edgeR-only
P237 and unresolved P228 attribution/spelling. Full models, modern unequal-df,
trend/robust fitting, file workflows and catalog admission remain open. Totals
stay **141 families, 1,575 reviewed uses and 1,140 pending**; no new limma credit.
Preserve all **32 worktrees** and separately transfer ignored exact runtimes,
JARs, full text and complete private evidence. Both reports stay off Pages.
The linked checkpoint is the current resume list; lower entries retain history.

**Start here: [20 November 2026 handover and prioritized remaining work](HANDOVER_2026-11-20_LIMMA.md).**
The verified baseline is main `9b2e159a`: **250 papers, 141 scoped integrations
(26 native +115 upstream), 1,575 reviewed uses and 1,140 pending**. Limma intake
has scanned all 250 source identities and found 19 candidate papers, including
three without a current limma observation. These are candidates awaiting review;
no review or integration credit has been added. Existing limma 3.68.5 and its
dependencies were inspected successfully without installation or analysis.
Next: qualify source-matched limma operations, then PEER and TwoSampleMR.
Preserve all **31 worktrees**. **Ignored runtimes, exact producer JARs, primary
full text and complete private evidence require a separate checksummed transfer;
GitHub is not a complete machine backup.** The linked handover gives exact paths,
warning recovery and resume checks. The full goal remains unfinished. Both
literature HTML reports remain withheld from Pages. All lower entries retain
historical checkpoints; use the link above for the current task list.

**Current: [GCTA/COJO catalog admission and high-impact next work](GCTA_CATALOG_CHECKPOINT_2026-11-20.md).**
One GCTA upstream family is admitted, with COJO as a validated alias adding no
extra credit. The guarded transition adds P112/P169, removes P127's unreviewed
comparison-only COJO and appends 27 reviews while preserving all earlier 1,548.
Totals are now **141 scoped integrations (26 native +115 upstream), 1,575 reviewed
uses and 1,140 pending**, with 2,715 observations and 829 clean manifest entries.
Plan/inspect/apply/fresh verify, 23 controls per Windows/Linux host, five CLI
refusals and preview/installed desktop/mobile checks pass. Preserve all **30
worktrees** and separately transfer ignored runtimes, exact JARs, full text and
complete private evidence. Next priorities include limma, PEER and TwoSampleMR.
Both reports stay off Pages. The full toolbox/semantic-review goal is unfinished.

**Current: [global GCTA command, expanded source review and remaining work](GCTA_GLOBAL_CHECKPOINT_2026-11-20.md).**
The normal JAR exposes `gcta-tools` RUN/VERIFY/REPLAY with unchanged scientific
classes. All 27 packaged tests and 82 prior capture checks pass per JVM on three
JVMs; actual native/original workflows and legacy help compatibility pass.
Expanded source-name review finds P169 and adds a P090 role: 27 positive labels
on 19 executed papers plus four exclusions are reviewed proposals. Guarded
catalog admission remains open, so totals stay **140 integrations, 1,548 reviewed
canonical uses and 1,166 pending**. Preserve all **29 worktrees** and separately
transfer ignored runtimes, exact JARs, full text and complete private evidence.
Both reports remain off Pages. The full goal is unfinished.

**Current: [mtCOJO execution qualification and exact next work](MTCOJO_QUALIFICATION_2026-11-20.md).**
The unchanged normal producer passes 57 additional actual execution requests,
18 cross-host replay/alias requests, 24 complete table comparisons and runnable
native/original examples. Nonfinite zero-exit GSMR results are refused; missing
prerequisites skip explicitly; all four replay parents remain byte-identical.
Global GCTA registration, older editions and source-role/catalog admission remain
open. Totals stay **140 scoped integrations, 1,548 reviewed uses and 1,166 pending**.
Preserve all **28 worktrees** and separately transfer ignored runtimes, exact
producer JARs, full text and complete private evidence. Both reports stay off
Pages. The full 250-paper implementation/review goal remains unfinished.

**Start here: [mtCOJO development handover, warnings and exact remaining work](HANDOVER_2026-11-20_MTCOJO.md).**
The current native conditional component and original-runtime mtCOJO adapter
are saved with 24 packaged tests and 56 earlier complete capture checks per JVM
on Windows21/25 and Linux21. Eight normal-JAR compositions match original tables;
18 additional original controls retain prevalence, option-parsing and failed-GSMR
behavior. Full mtCOJO qualification, older editions, global registration and
catalog admission remain open. Totals stay **140 admitted scoped integrations,
1,548 reviewed uses and 1,166 pending**; the 250-paper cohort is complete.
Preserve all **27 worktrees** and separately transfer ignored runtimes, exact
JARs, full text and complete private evidence before moving machines. Both
reports stay off Pages. This is the current handover; lower checkpoints retain
history and do not replace its task list. The full goal is unfinished.

**Active goal: [GCTA model-export checks and remaining work](GCTA_MODEL_CHECKPOINT_2026-11-20.md).**
The source-correct covariance follow-up and 104 export comparisons pass. REML
summary verification now rejects nine previously admitted invalid controls;
18 packaged tests and all 56 prior complete captures pass on each of three
JVMs. Actual process/dependency controls retain failures and verify owned-worker
termination. GCTA/COJO catalog admission, mtCOJO, older editions and global
registration remain open. Counts stay **140 integrations, 1,548 reviewed uses
and 1,166 pending**. Preserve all **26 worktrees** and separately transfer
private runtimes, exact JARs and complete evidence. Both reports stay off Pages.
The user resumed the goal after the historical paused handover below.

**Latest handover: [GCTA file workflows, warnings and exact remaining tasks](HANDOVER_2026-11-20_GCTA_WORKFLOWS.md).**
The normal JAR now contains development native/original RUN/VERIFY/REPLAY for
ten typed prepared-data model names. Sixteen packaged tests pass on three JVMs;
28 complete cases per Windows/Linux host pass separate-JVM verification.
Full GCTA qualification, mtCOJO, older editions, global registration and catalog
admission remain open. Counts stay **140 scoped integrations, 1,548 reviewed
uses and 1,166 pending**. Preserve all **25 worktrees** and separately transfer
private runtimes, exact producer JARs and complete evidence before moving
machines. Both literature reports remain off Pages. No release or full-goal
completion is claimed. The linked document is the current resume task list;
lower checkpoints remain retained history. The user paused the implementation
goal for handover; resume it only when instructed.

**Current: [qualified native GCTA GRM component and remaining work](GCTA_NATIVE_CHECKPOINT_2026-11-20.md).**
The prepared-hard-call API is now in the normal JAR. Original edge controls,
independent rational checks, cancellation correction, 190,428 exact fields and
nine focused tests pass per JVM on Windows21/25 and Linux21; the actual example
also runs. All 23,522 old JAR payloads remain byte-identical. GCTA/COJO file
workflows, other model qualification and catalog admission remain unfinished;
totals stay **140 integrations, 1,548 reviewed and 1,166 pending**. Preserve all
**24 worktrees**, exact historical owners and separate private runtime/evidence
transfers. Both reports remain off Pages. Older prototype-only/build-open
statements below describe historical checkpoints.

**Start here: [GCTA prototype, warnings, remaining work and exact resume paths](HANDOVER_2026-11-20_GCTA.md).**
The 250-paper cohort and GSEA admission are complete; the full implementation
and source-review goal remains unfinished. Totals stay **140 scoped integrations
(26 native +114 upstream), 1,548 reviewed uses and 1,166 pending**. The GCTA
addition is a development GRM prototype with five initial source-comparison
cases; no GCTA/COJO credit, file workflow or global command is added. The
handover prominently records the failed fastGWA tuning prerequisite, valid
unconstrained estimates, remaining qualification and high-impact priorities.
Preserve all **23 worktrees** and separately transfer ignored runtimes/producer
JARs/complete private evidence before moving machines. Both reports remain
withheld from Pages. Lower checkpoints are retained history.

**Current: [GSEA admitted, remaining work and exact resume paths](GSEA_CATALOG_CHECKPOINT_2026-11-20.md).**
Native Broad GSEA and 28 provider-distinct ranked-enrichment roles are admitted.
The all-250 audit classifies 56 candidates and adds nine missed observations;
all 1,520 earlier reviews remain exact. Plan/inspect/apply/fresh verify,
28 controls per Windows/Linux host, six CLI refusals and desktop/mobile checks
pass. Totals are **140 scoped integrations (26 native +114 upstream), 1,548
reviewed uses and 1,166 pending**, with 826 clean manifest entries. Preserve
all **22 worktrees** and separately transfer ignored runtimes/producer JARs/
complete private evidence. Continue GCTA/COJO source intake and high-impact gaps;
full toolbox/paper-wide completion remains open. Both reports stay off Pages.
Lower GSEA-admission-open statements describe superseded checkpoints.

**Start here: [global GSEA command, unfinished admission and exact handoff actions](HANDOVER_2026-11-20_GSEA_GLOBAL.md).**
The normal JAR now exposes `broad-gsea-tools`; the native scientific classes are
unchanged. The source-role follow-up, author Script 20 findings and exact next
steps are saved. GSEA catalog admission remains open: totals stay **139 scoped
integrations, 1,520 reviewed uses and 1,185 pending**, with 823 manifest entries.
Preserve all **21 current worktrees**. **Separately transfer ignored runtimes,
producer JARs and complete private evidence before moving machines.** Both
literature reports remain off Pages; no release or whole-goal completion is
claimed. Lower standalone-only statements describe prior producers.

**Resume here: [qualified native GSEA file workflow and exact next work](GSEA_WORKFLOW_CHECKPOINT_2026-11-20.md).**
Standalone RUN/VERIFY/REPLAY now pass original-source comparisons, 34 refusal
controls per JVM, actual cross-host replay and exact literal/float32 transport
checks. Each of three JVMs matches 668,739 original fields; eight focused tests
pass. Global registration, source-role review and GSEA catalog admission remain
open. Totals stay **139 integrations, 1,520 reviewed uses and 1,185 pending**,
with 823 manifest entries. A completed concurrent cleanup retired 12 historical
worktrees with verified recovery archives; **20 current worktrees** remain.
**Separately transfer ignored runtimes, producer JARs and complete private
evidence.** Both literature reports remain off Pages; no release is created.
Lower workflow-unfinished and 31/32-worktree statements are retained history.

**Resume here: [native GSEA engine, warnings and exact remaining work](HANDOVER_2026-11-20_GSEA_ENGINE.md).**
The native prepared-data engine is implemented and included in the normal JAR.
Ranking, source randomizers and complete null families pass 668,739 exact field
checks plus 201 strict refusals on each of three JVMs. The source corpus and
build/packaged evidence are committed. The project file workflow,
RUN/VERIFY/REPLAY, global command, source-role review and GSEA catalog admission
remain unfinished. Totals stay **139 scoped integrations, 1,520 reviewed uses
and 1,185 pending**, with 823 manifest entries. Preserve all **31 worktrees**.
**Separately transfer ignored runtimes, producer JARs and complete private
evidence before moving machines; GitHub does not back them up.** Both literature
reports remain off Pages. Lower engine-unimplemented instructions are history.

**Current: [native Broad GSEA component, exact evidence and next work](GSEA_NATIVE_CHECKPOINT_2026-11-20.md).**
The normal JAR now includes native original-source score walks, NES, nominal P,
empirical FDR and FWER. Three original source profiles complete all three
10,000-permutation reference forms. Native comparisons pass on three JVMs,
with source-bound no-result refusals and all 23,485 old JAR payloads unchanged.
The project file workflow, RUN/VERIFY/REPLAY, global command, remaining source
reviews and catalog admission stay open. Totals remain **139 integrations,
1,520 reviewed uses and 1,185 pending**, with 823 manifest entries. No GSEA
family credit is added. Preserve all **30 worktrees** and separately transfer
ignored runtimes/complete evidence. Both literature reports stay off Pages.
The linked checkpoint supersedes older source-build-open instructions below.

**Start here: [current handover, GSEA work and exact remaining tasks](HANDOVER_2026-11-20_GSEA.md).**
The latest admitted scientific checkpoint is edgeR at main `0de612c6`.
Totals remain **139 scoped integrations (25 native +114 upstream), 1,520
reviewed uses and 1,185 pending**, with 823 clean manifest entries. New GSEA
work comprises an all-250 lexical source intake, official source archives and
an unchanged-source 4.4.0 build; statistical execution, the project workflow,
remaining semantic review and catalog admission are unfinished. No GSEA credit
is added. Preserve all **29 worktrees** and separately transfer ignored
runtimes/source caches/complete evidence. The linked handover is the current
task list; lower checkpoints remain history. Both reports stay off Pages.

**Current: [edgeR admitted, remaining work and exact resume paths](EDGER_CATALOG_CHECKPOINT_2026-11-20.md).**
The source-built normal JAR now exposes `edger-tools` and `edger-normalize`.
Seventeen source roles are reviewed, P088 is added with its precise operation
unresolved, and one bounded upstream family is credited. Plan/inspect/apply/fresh
verify, actual original/native workflows, cross-host controls and desktop/mobile
checks pass. Totals are **139 scoped integrations (25 native +114 upstream),
1,520 reviewed uses and 1,185 pending**, with 823 clean manifest entries.
All 1,503 earlier reviews and all 28 worktrees are preserved. The linked
checkpoint supersedes older edgeR registration/admission-open instructions.
Keep the full goal active; separately transfer ignored runtimes/complete
evidence if moving machines. Both literature reports remain withheld from Pages.

**Start here: [current handover, unfinished edgeR admission and exact resume steps](HANDOVER_2026-11-20_EDGER_ADMISSION.md).**
Both existing edgeR components remain qualified. The unfinished global-command
edits are preserved as an explicit patch, with a successful normal build,
three-JVM help smoke checks and strict inverse controls; they are not enabled
on main or admitted to the catalog. The main dispatcher remains the exact
qualified baseline. Totals remain **138 scoped integrations (25 native +113
upstream), 1,503 reviewed uses and 1,201 pending**. Preserve all **28 worktrees**
and separately transfer ignored runtimes/source caches/complete evidence.
The linked handover is the current task list; lower snapshots are history.
The full 250-paper implementation/review goal remains unfinished.

**Latest: [original edgeR models, remaining work and exact resume paths](EDGER_MODELS_CHECKPOINT_2026-11-20.md).**
The prepared-count original-runtime component covers filtering, normalization,
dispersion, exact/LRT and explicit legacy/adjusted QL models. The final normal
producer has 33 stock compositions, 338 exact complete-object comparisons,
55 checks per JVM on three hosts, 33-capture cross-host verification, actual
replay/alias guards and corrected live-file output monitoring. Two genuine
old-edition exhausted null fits are refused despite finite stock tables;
current 4.10.7 converges on that input. All original/history evidence is retained.
Global edgeR registration and cumulative admission remain open; totals stay
**138 admitted integrations, 1,503 reviewed uses and 1,201 pending**.
Preserve all **27 worktrees** and separately transfer ignored runtimes/evidence.
The linked checkpoint supersedes earlier edgeR-model-open task lists below;
full toolbox completion remains unfinished.

**Latest: [native edgeR checkpoint and exact next work](EDGER_NORMALIZATION_CHECKPOINT_2026-11-20.md).**
Prepared-matrix native normalization/CPM/RPKM and the standalone file workflow
pass 5,165 checks on each of three JVMs, independent original comparisons,
actual examples and cross-host replay/verification controls. The source census
audits 17 positive roles and proposes P088. Cumulative edgeR admission,
global command discovery and differential-model workflows remain open; admitted
totals stay **138 integrations, 1,503 reviewed uses and 1,201 pending**.
Preserve all **26 worktrees**. Full old 3.32.1/3.36.0 package analyses remain
SKIP3 despite separately qualified normalization kernels. Read the linked
warnings, exact runtime/evidence paths and next steps before continuing.

**Start here: [final handover, remaining work and exact resume instructions](HANDOVER_2026-11-20_FINAL.md).**
The normal JAR now exposes `susie-tools`, with separately qualified replay-parent
protection. The command metadata is current; the manifest has 820 clean entries.
Totals remain **138 scoped integrations (25 native +113 upstream), 1,503 reviewed
uses and 1,201 pending**. There are 25 preserved worktrees. The full goal is
unfinished. Preserve and separately transfer ignored runtimes/evidence. Earlier
dispatch-open and lower-count task lists below describe historical checkpoints;
the final handover above is the current task list.

**Current: [SuSiE cumulative admission and remaining work, 20 November 2026](SUSIE_CATALOG_CHECKPOINT_2026-11-20.md).**
The three-edition original-runtime workflow and 20 source roles are admitted.
P073/P203 are added; the unreviewed P235 orangutan-name false positive is
removed with exact-before preservation. All 1,483 earlier reviews remain exact.
Totals are **138 scoped integrations, 1,503 reviewed uses and 1,201 pending**
of 2,704 observations. Formal plan/inspect/apply/fresh verify, 25 controls per
host and desktop/mobile checks pass; the manifest has 818 clean entries.
All 24 worktrees and unpublished source/notice/UI revisions are preserved.
Global SuSiE dispatch and the full implementation/review goal remain open.
The checkpoint gives current warnings, exact resume paths and transfer needs;
older admission-open handovers below are superseded.

**Current handover: [20 November 2026: remaining work, warnings and resume paths](HANDOVER_2026-11-20.md).**
The original-SuSiE standalone adapter, three edition profiles, runnable
examples and saved qualification are ready for review. All 73 checks pass
on each of three JVMs; 41 original model comparisons match, including three
expected nonconvergence refusals. Global dispatch, per-paper scope crosswalk
and cumulative SuSiE admission remain open. Admitted totals stay **137 scoped
integrations, 1,483 reviewed uses and 1,220 pending**. Preserve all 23 worktrees
and separately transfer ignored runtimes/evidence. The full goal is unfinished.
The handover above supersedes older open-task statements below.

**Current: [Scanpy cumulative catalog checkpoint](SCANPY_CATALOG_CHECKPOINT_2026-11-19.md).**
The guarded admission adds 21 reviews for 22 existing roles, preserves every
earlier review and credits one bounded upstream family with explicit native
components. Totals are **137 scoped integrations, 1,483 reviewed uses and
1,220 pending**. Plan/inspect/apply/fresh verify, 25 controls on Windows/Linux
and six CLI refusal controls pass; the manifest has 815 clean entries.
The short historical checkout succeeds, bringing the preserved total to 23.
Continue higher-impact missing scopes and individual reviews. Earlier
admission-open handovers below are superseded; full goal completion remains
open. The checkpoint gives exact scope, recovery and private transfer paths.

**Handoff: [remaining work and exact resume instructions](HANDOVER_2026-11-19_SCANPY_ADMISSION.md).**
Start there. Scientific baseline is `d70b229489a7b16206060ca8827539011b6a896a`.
Global Scanpy dispatch, the 22-role crosswalk and native dispersion HVGs are
published. Guarded Scanpy catalog admission has not been implemented; its
first historical-checkout preparation failed on Windows path length and is
retained with recovery instructions. All 22 existing worktrees are preserved.
Current totals remain **136 scoped integrations, 1,462 reviewed uses and
1,241 pending**. The full goal is unfinished. Ignored evidence/runtimes need
separate machine transfer. Earlier snapshots below are retained history;
their superseded dispatch/HVG-open statements are not the current task list.

**Latest: [native dispersion-based Scanpy HVGs](SCANPY_HVG_CHECKPOINT_2026-11-19.md).**
Explicit float64 Seurat/Cell-Ranger-flavor selection now supports dense/CSR,
batching, version-specific missing/tie rules and source export precision.
The normal JAR and isolated Java library each pass 2,574 checks on three JVMs,
including 2,560 original-package cases; the examples pass without Python.
All 20,210 previous class payloads remain unchanged. Earlier wrapper/binding
attempts and the corrected sparse-work guard failure are retained. Broader
branches and cumulative admission remain open; counts stay **136 integrations,
1,462 reviewed uses and 1,241 pending**. Reuse the native API; do not restart it.

**Latest: [global Scanpy command and 22-paper crosswalk](SCANPY_DISPATCH_CHECKPOINT_2026-11-19.md).**
The normal JAR now runs `scanpy-tools` through its main entry point.
RUN/VERIFY/REPLAY, 52 original-reference comparisons and 62 existing tests on
each of three JVMs pass. Only the global dispatcher class changes; all other
20,209 classes and resources remain identical. The explicit inverse reader
preserves historical Enrichr evidence without rewriting old guards. The
source crosswalk is saved; remaining branches and cumulative admission are
open. Totals stay **136 integrations, 1,462 reviewed uses and 1,241 pending**.
The handover below is the preceding snapshot; its dispatch/crosswalk-open
statements are superseded by this checkpoint.

**For the requested handoff, start with the
[final Scanpy handover and remaining-work list](HANDOVER_2026-11-19_SCANPY_FINAL.md).**
The scientific baseline is main commit `a638b0ae3610001332c46022aeeff5f47bdb706d`.
It includes all three recent Scanpy milestones. The new handover records the
exact unfinished work, prominent recovery actions, saved-proof commands and
separate machine-transfer requirements. All 22 worktrees remain preserved;
historical dirty variants are already saved in the public overlay archive.
The whole goal remains unfinished. No Scanpy global-dispatch or catalog-admission
change has been made since that baseline.

**Handover, 19 November 2026. Start here; the older checkpoints below are
retained history.** The latest scientific checkpoint is the native Scanpy
Pearson component; the ordered file workflow is also qualified as linked below.
The latest admitted cumulative catalog is Enrichr. The full
250-paper implementation and individual source-review goal is unfinished.

Current admitted totals are **136 new scoped integrations (25 native Java,
111 upstream), or 139 including three existing adapters**. The 250 collected
papers have 2,703 tool-use observations: **1,462 reviewed and 1,241 pending**.
There are 259 missing definitions and 39 with related methods whose source
equivalence is not established. The new Scanpy component adds no admitted
family credit yet.

**Next owner, in order:**

1. Read the native Pearson and current Scanpy workflow checkpoints; verify/restore their saved library/captures using
   the linked proof instructions. Preserve existing attempts; use NEW outputs.
2. Extend qualification of the remaining useful Scanpy branches/historical
   editions from the 22 actual paper roles, add global CLI dispatch with the
   shared-source compatibility transition, then finish the coverage crosswalk
   and guarded cumulative admission through the Enrichr predecessor. Reuse the
   qualified native Pearson/preprocessing APIs and existing current upstream workflow.
3. Continue high-impact gaps and the 1,241 pending individual reviews. Recheck
   current registry/source scope before choosing among SuSiE, GSEA, GCTA,
   edgeR and other candidates; do not add credit from a family name alone.
4. Preserve all 22 worktrees, previous evidence, failed attempts and exact
   runtimes. The Scanpy checkpoint gives private transfer paths. GitHub holds
   source and compact public proofs; ignored large artifacts and installed
   environments require separate permitted transfer. Historical dirty overlays
   are already retained in the linked earlier handover; do not merge them over
   current main or reset/clean their original worktrees.

**Recovery:** missing/forbidden exact dependencies remain SKIP3; skip their
dependent analysis and restore the named item. Changed evidence, invalid data,
undefined numerics and capacity/process failures remain FAIL2 with no complete
result. Preserve inputs/diagnostics and retry NEW outputs after correction.
Two historical marker-verifier mains still need the exact original 0.3.7 JAR
identified in the Scanpy checkpoint. Cell Ranger remains excluded. Both
literature reports remain withheld from Pages; no release has been created.

**Current: [native Scanpy Pearson component checkpoint](SCANPY_PEARSON_CHECKPOINT_2026-11-19.md).**
The new pure-Java float64 matrix kernel retains explicit 1.10.4/1.13.0 zero
conventions and refuses complete matrices for invalid model arithmetic, even
when clipping looks finite. All 735 checks pass on each of three JVMs,
including 720 original-package cases; all three library examples pass.
Both original reference environments remain unchanged. The small development
library needs no Python or network; its proof/restorer, guide and transfer paths
are saved. It does not fit SCT, select HVGs or replace P062's separate count/
SysVI/marker branches. Broader Scanpy qualification and admission remain open;
catalog totals stay 136 integrations, 1,462 reviews and 1,241 pending.

**Qualified workflow: [Scanpy ordered file-workflow checkpoint](SCANPY_WORKFLOW_CHECKPOINT_2026-11-19.md).**
The normal Gradle JAR passed RUN/VERIFY/REPLAY, a 13-step MatrixMarket program
and a four-step supplied-H5AD program covering 15 distinct operations. All 58
original array/annotation comparisons agree; 20 Java checks pass on each of
three JVMs and 21 worker controls pass. Timeout/output-cap controls prove owned
cleanup; wrong Python skips with recovery. The saved proof restores explicit
derived scientific captures with JIT caches omitted. Broader development
dispatch is not whole-Scanpy qualification; global dispatch, historical gaps,
the 22-role coverage crosswalk and cumulative admission remain unfinished.
Counts remain 136 integrations and 1,241 pending reviews; no release is made.
This supersedes the file-workflow-open statements in earlier snapshots below.

**Earlier component: [Scanpy source census and native preprocessing checkpoint](SCANPY_PREPROCESSING_CHECKPOINT_2026-11-19.md).**
The 250-identity census covers 22 Scanpy roles and 53 named paragraphs. Native
float64 filtering, normalization, log1p and scaling profiles passed 426 checks
on each of three JVMs, including 418 original-reference cases. The corrected
component retains source-specific division, clipping and failure behavior;
the first candidate and its seven range failures remain preserved. General
file/upstream workflows and cumulative admission are next. Totals remain
**136 scoped integrations, 1,462 reviewed uses and 1,241 pending**. The full
goal is unfinished; the checkpoint lists exact scope, recovery and transfer.

**Current: [Enrichr cumulative catalog checkpoint](ENRICHR_CATALOG_CHECKPOINT_2026-11-19.md).**
The normal Gradle workflow passed live/current-service, three-JVM, cross-host
and runnable-example qualification. The 25-role crosswalk adds three observations
and 23 reviews while preserving all earlier reviews. Totals are **136 scoped
integrations (25 native Java +111 upstream), 2,703 observations, 1,462 reviewed
uses and 1,241 pending**. The checkpoint lists exact scope gaps, verifier
transitions, dependency recovery and transfer paths. Continue high-impact gaps
and individual review; the overall goal remains open. No release is created.

**Start with the [Enrichr workflow development handover](HANDOVER_2026-11-19_ENRICHR_WORKFLOW.md).**
RUN/VERIFY/REPLAY are implemented. The strict normal Gradle JAR passed 42 tests
on each of three JVMs; a separate composed reference artifact passed live
standard/custom/library commands and cross-host offline proofs. Fresh live and
example qualification of the normal JAR, source-role crosswalk and cumulative
admission remain open. Counts stay **135 scoped integrations, 1,439 reviewed
uses and 1,261 pending**. The handover records exact artifact identities,
historical verifier refusals, prominent recovery actions and private transfer
paths. The overall goal is unfinished; no release or website change is made.

**Current: [Enrichr source census and Java API component checkpoint](ENRICHR_COMPONENT_CHECKPOINT_2026-11-19.md).**
The 25-role source census passed all 250 XML identities on Windows/Linux.
The current-service Java API component passed 16 tests on three JVMs, isolated
packaged tests and Windows/Linux live probes. The general file workflow and
cumulative admission remain unfinished; totals stay 135 scoped integrations,
1,439 reviewed uses and 1,261 pending. The checkpoint lists ordered next work
and exact warnings/recovery. The prior handover remains the transfer baseline.

**Start with the [final 19 November handover](HANDOVER_2026-11-19_FINAL.md).**
It records completed work, ordered next priorities, exact skip/error recovery,
private transfer requirements and the preserved worktree overlay archive.
The COLOC admission is pushed to main; totals are 135 new scoped integrations
and 1,261 tool uses still awaiting review. The full goal remains unfinished.

**Current: [COLOC cumulative catalog admission is complete](COLOC_CATALOG_CHECKPOINT_2026-11-19.md).**
Fresh post-admission source/predecessor/qualification verification passed.
Totals are **135 new scoped integrations (25 native Java +110 upstream),
2,700 observations, 1,439 reviewed uses and 1,261 pending**. All 1,413 earlier
reviews and immutable evidence are preserved. Native BF source differences,
historical/host/fit gaps and marker-verifier SKIP3 remain explicit. Continue
higher-impact missing scopes and individual reviews; the full goal is open.
Both literature reports remain withheld from Pages; no release is created.
The checkpoint gives exact recovery, transfer and next-predecessor instructions.

<details><summary>Earlier COLOC component checkpoints (historical)</summary>

**Current: [COLOC SuSiE source audit and native boundary fixes](COLOC_SUSIE_AUDIT_CHECKPOINT_2026-11-19.md).**
The existing native stable variant now retains exact IDs and complete-overlap
pairs, accepts the source's larger shared priors, exposes semantic warnings and
refuses undefined conditional CLI results. All 50 source/boundary/regression
tests passed on Windows Java 21/25 and Linux Java 21, with packaged controls and
unchanged ABF verification. The 28 original profiles have explicitly different
coverage outcomes; literal whole-package parity is not claimed. Next finish
the 27-role coverage matrix and cumulative COLOC admission. Counts remain 134
scoped integrations and 1,413 reviewed uses; full goal and source gaps remain open.

**Earlier: [native COLOC ABF file workflow checkpoint](COLOC_ABF_WORKFLOW_CHECKPOINT_2026-11-19.md).**
RUN/VERIFY/REPLAY now accept explicitly mapped ordinary summary-statistics TSVs.
All 62 reference/workflow tests passed on Windows Java 21/25 and Linux Java 21,
with packaged commands, cross-host bundle replay and four existing SuSiE/coloc
regression tests. Warnings, no-result failures, provenance and exact source
behavior are explicit. Next finish remaining SuSiE/source-role coverage and
cumulative COLOC catalog admission. Totals remain 134 scoped integrations and
1,413 reviewed uses; no additional family credit or release is claimed.

**Earlier component handoff: [COLOC ABF implementation and ordered remaining work](HANDOVER_2026-11-19_COLOC_ABF.md).**
The new native library component passed 40 reference/boundary tests on Windows
Java 21/25 and Linux Java 21. Its 27-role source audit passed all 250 frozen
paper identities. Source, tests, synthetic reference fixture, compact evidence,
warnings/recovery and machine-transfer instructions are saved. Ordinary-summary
CLI/workflow and cumulative COLOC catalog admission remain open; no additional
family credit is awarded. Continue higher-impact scopes after those steps.

**Catalog baseline: [PLINK-family cumulative catalog admission is complete](PLINK_CATALOG_CHECKPOINT_2026-11-19.md).**
The fresh post-admission audit passed. Totals are **134 new scoped integrations
(24 native Java + 110 upstream), 2,700 observations, 1,413 reviewed uses and
1,287 pending**. All earlier reviews, immutable evidence and source guards are
preserved. Continue the higher-impact remaining scopes and individual reviews;
the full goal is unfinished. Both literature reports remain withheld from
Pages, and no release is created. The checkpoint lists exact warnings,
recovery, resume/transfer paths and the next cumulative predecessor.

<details><summary>Earlier component and handover checkpoints (historical)</summary>

**Latest: [PLINK component qualification checkpoint](PLINK_COMPONENT_CHECKPOINT_2026-11-19.md).**
Fresh current-candidate checks now cover original GLM/QC/pruning/PCA/CI and
native scoring, with separate unchanged KING audits. Four initial fixture-hash
failures remain retained; unchanged producers passed with explicit exact
frozen fixtures, available through the new restorer/readback. Old source/hash
guards and current working files were preserved. Finish cumulative catalog
admission next; official counts and family credit are unchanged.

**Start with the [19 November PLINK catalog handover](HANDOVER_2026-11-19_PLINK_CATALOG.md).**
It records the ordered remaining work, exact resume commands, private transfer
locations and prominent SKIP3/FAIL2 recovery instructions. The next task is
cumulative admission of the existing PLINK/PLINK 2/KING components and 96-role
source census. Canonical counts remain **131 new scoped integrations, 1,339
reviewed uses and 1,357 pending**. The tested four-document proposal is not an
applied catalog. The wider goal remains unfinished; both literature reports
remain withheld from Pages. No release is created.

## Source-review checkpoint

**Continue from the [PLINK-family source census](PLINK_SOURCE_CENSUS_2026-11-19.md).**
All 250 XML identities, 96 positive roles, seven non-execution contexts, eight
proper-name exclusions and the exact P114 author-code archive were checked.
Twenty source/proposal tests passed. Four missed uses and 74 appended reviews
are represented in a tested in-memory core proposal; **canonical admission is
still unfinished**. Counts remain 2,696 observations, 1,339 reviewed uses and
131 new scoped integrations. Complete cumulative evidence/qualification,
compatibility, full metadata/report writing and plan/apply/verify next.

<details><summary>PLINK workflow checkpoint and prior handovers</summary>

**Continue from the [scoped PLINK-relatedness workflow checkpoint](PLINK_RELATEDNESS_CHECKPOINT_2026-11-19.md).**
The original workflows now have 16 pilot expectations, 54 packaged controls,
four 257-participant original profiles, Windows/Linux JVM checks and actual
owned-process cleanup evidence. Read the [guide](../vignettes/plink-relatedness-workflows.md),
[example](../../examples/plink-relatedness/README.md) and
[proof/readback instructions](plink-relatedness-development/README.md).
Next finish the 92 PLINK/PLINK 2/KING source-role census and cumulative catalog
admission. No new family credit has been awarded; totals remain 131 new scoped
integrations, 1,339 reviewed uses and 1,357 pending. The wider goal is unfinished.

<details><summary>Prior PLINK development handover (historical)</summary>

**For the current handoff, start with the
[PLINK relatedness development handover](HANDOVER_2026-11-19_PLINK_RELATEDNESS.md)
and [pinned synthetic checkpoint](plink-relatedness-handover/README.md).**
Six new Java classes and exact-runtime setup resources are saved as unfinished
development. The exact candidate compiles and passed 16 original-program pilot
expectations (13 successful captures also passed Java VERIFY). Qualification,
Linux/replay/cleanup/corruption controls and source-role admission remain open.
No PLINK-family credit is added. The handover gives ordered next steps,
machine-transfer paths and SKIP3/FAIL2 recovery instructions. The 131-integration
catalog totals below are unchanged; the overall goal remains unfinished.

<details><summary>Completed Seurat catalog milestone and prior context</summary>

**Seurat catalog admission is complete. Start with the
[current checkpoint](SEURAT_CATALOG_CHECKPOINT_2026-11-19.md),
[50-role source crosswalk](SEURAT_CATALOG_INTEGRATION.md),
[admission proof](omics-2023-2026/seurat-catalog-validation.json) and
[checks/evidence](seurat-catalog-checks/README.md).** The qualified RNA workflow
was already on main; its scoped family is now admitted without changes to
production scientific code or old verifier/source hashes.

Current totals: **250 papers, 2,696 observations, 131 new scoped integrations
(24 native Java + 107 upstream), 1,339 reviewed positive uses and 1,357 awaiting
individual review**. There are 446 named families, 485 effective definitions,
259 missing and 44 method-overlap definitions; 134 integrations include three
existing adapters. All 1,290 old reviews and P061 are preserved. The source
census has 50 positive Seurat roles, including one newly supported use; P083
remains background. These are bounded integrations, not whole-tool parity.

Next, inspect the existing PLINK components and its 52 source observations
before implementing the highest-impact missing analysis scope. Other frequent
analytical gaps include coloc (27 papers), PLINK 2 (25), Enrichr/Scanpy (22
each), GSEA/SuSiE (19 each), GCTA (17) and edgeR (16). Check actual implemented
methods and source roles before duplicating work. Continue the wider remaining
reviews alongside implementation. Seurat integration/transfer/WNN, Harmony,
MAST, module scores, spatial/protein assay IO and plotting remain separate gaps.

**Historical verification warning:** two old full marker-verifier mains remain
SKIP3 because their exact historical canonical JAR is missing. Restore the
original bytes/hash listed in the checkpoint to rerun those checks, or leave
them skipped. Current RNA/native audits, retained marker source/archive checks
and all 29 original marker method payloads in the current JAR passed separately.
No fresh historical full-verifier success or R refit is claimed.

The new notices were checked at 1440px and 390px offline viewports. Full old
page layout/interactivity remain unqualified; both literature pages stay
withheld from Pages. The normal main-branch Pages workflow may redeploy the
rest of the site while excluding both reports. No release was created. Private evidence,
source PDFs, runtimes and large builds remain local; GitHub is not a machine
backup. The overall implementation and source-review goal remains unfinished.

<details><summary>Source-review handover before admission (historical)</summary>

**Start with [the current Seurat catalog handover](HANDOVER_2026-11-19_SEURAT_CATALOG.md).**
The original RNA workflow is implemented, qualified and already on main at
`9574a7b1c9e20a99b704c91d9512c7137f7935e3`. Its source review now covers 50
positive roles (48 direct package roles and two adapted-method roles), plus
excluded P083 background. P160 has newly checked supplementary-method evidence.
The [snapshot](seurat-catalog-handover/README.md) preserves compact decisions,
source hashes and tested draft transition code. **Catalog admission remains
unfinished; no new integration credit is awarded by this handover.**

Canonical totals remain **250 papers, 2,695 observations, 130 new scoped
integrations (24 native Java + 106 upstream), 1,290 reviewed positive uses and
1,405 awaiting review**. Seurat remains method-overlap in that catalog.
Finish the source-bound admission driver, predecessor/qualification evidence,
review compatibility delta, source crosswalk and final verification next.
Only then may proposed totals become 2,696 observations, 1,339 reviews and
131 scoped integrations. The full implementation/review goal remains open.

The new handover lists exact resume commands, acceptance criteria, private
machine-transfer requirements and prominent SKIP3/FAIL2 recovery instructions.
Preserve all other worktrees and frozen evidence. Private source text/PDF,
large builds and restricted runtimes remain local; GitHub is not a full machine
backup. Both literature pages stay withheld from Pages. No release is created.

<details><summary>Earlier workflow checkpoint handover (historical)</summary>

Start with [the Seurat RNA workflow checkpoint](SEURAT_WORKFLOW_CHECKPOINT_2026-11-19.md),
[guide](../vignettes/seurat-rna-workflow.md), [example](../../examples/seurat-rna-workflow/README.md)
and [qualification](seurat-workflow-development/README.md). The broader typed
original RNA workflow now has six qualified synthetic profiles, native SNN
auditing, run/verify/replay, Windows/Linux JVM checks and 26 controls.
**Seurat source-role review and catalog admission remain unfinished.**

The retained [19 November handover](HANDOVER_2026-11-19.md) and
[prototype snapshot](seurat-workflow-handover/README.md) describe the earlier
state. Their broader-workflow implementation to-do is superseded by the new
checkpoint. Preserve the old prototypes, failures and source notes.

The completed [native Seurat preprocessing checkpoint](SEURAT_PREPROCESSING_CHECKPOINT_2026-11-19.md),
[API guide](../vignettes/seurat-native-preprocessing.md) and
[qualification](seurat-preprocessing-development-v2/README.md) remain current.
Native LogNormalize/RC/CLR and sparse ScaleData are qualified on Windows and
Linux Java 21. No new family credit is claimed for these workflow components.

The 250-paper cohort is collected. Implementation and individual paper/tool
review remain unfinished: **130 new scoped integrations (24 native Java and
106 upstream)**, 1,290 reviewed positive uses and **1,405 observations awaiting
individual review**. There are 133 integrations including three existing
adapters. Continue high-impact analytical gaps after checking existing
components and source roles. No release or whole-tool/paper completion is claimed.

The [METAL catalog checkpoint](METAL_CATALOG_CHECKPOINT_2026-11-18.md) records
its completed admission and 24 source roles. The
[earlier handover](HANDOVER_2026-11-18_CATALOG.md) retains machine paths,
permissions and the wider backlog. Do not restart completed METAL or native
weighted-Z work. Next, review the 49 Seurat observations individually and admit
supported roles/editions/scopes through the cumulative catalog process. Retain
contextual mentions separately, then continue higher-impact missing/overlap
families. Integration/WNN/transfer/Harmony/module scores remain separate work.
Preserve the documented t-SNE sensitivity to tiny input differences; do not
promise coordinate equality across input or host changes.
Private evidence stores and restricted runtimes remain local. Both literature
pages remain withheld from Pages; the review notice follows long older notices,
and full warnings-page mobile layout remains unqualified.

</details>

</details>

</details>

</details>

</details>

</details>

</details>
