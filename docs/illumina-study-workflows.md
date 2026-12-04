# Illumina sequencing workflows in six studies

**Vendor analyses skipped.** The authorized Linux host has no configured BCL Convert, DRAGEN or BaseSpace CLI. The seven paper–tool uses below have been reviewed against the frozen full texts. Both tool families remain pending implementation and validation. [Source paragraphs and checksums](literature/illumina-studies/SOURCE-ROLES.json)

## BCL Convert

| Study | Reported release | Input and use |
| --- | --- | --- |
| P029, yeast RNA | Unspecified | Demultiplexed paired 59-base reads from a NextSeq 2000. The subsequent RNA alignment was performed in BaseSpace. [Paper](https://doi.org/10.1038/s41586-025-09834-x) |
| P051, mouse neutrophils | 3.6.3 | Produced sample FASTQs from a NextSeq 2000 P2 run with 60- and 42-base reads. The pooled BD Rhapsody transcriptome and sample-tag libraries had separate sequencing indexes. Cellular sample-tag assignment was a later step. [Paper](https://doi.org/10.1038/s41586-025-09807-0) |
| P158, mouse ChIP-seq | 3.9.3 | Reported demultiplexing paired 75-base NextSeq 500 data before Bowtie 2 alignment. The paper describes trimming before demultiplexing and calls the inputs FASTQs. The exact trimming and conversion settings are unresolved. [Paper](https://doi.org/10.1038/s41588-025-02368-y) |

**To run the vendor conversion**, supply the applicable BCL Convert installation, matching instrument run folder and sample sheet. Illumina lists both historical releases. Its published standalone license requires prior acceptance and limits processing to data from an Illumina instrument solely owned and operated by the licensee, under specified internal-use conditions. The project has no identified qualifying run with its original sheet. A public FASTQ contains reads that have already been converted. [Downloads](https://support.illumina.com/sequencing/sequencing_software/bcl-convert/downloads.html) · [Standalone license](https://support.illumina.com/content/dam/illumina-support/documents/downloads/software/BCLConvert/release-notes/200056934_00_BCLConvert_Standalone_EULA.pdf)

OmicsMatic supports the NextSeq 500/550 lane-aggregated layout in Java. A public re-encoded run matched Picard on all passing sequences, qualities and order. The original P158 BCL Convert settings and the P029/P051 NextSeq 2000 runs remain unverified. [Native command and supported formats](bcl-fastq.md)

## DRAGEN

| Study | Reported release | Input and use |
| --- | --- | --- |
| P029, yeast RNA | Unspecified | The BaseSpace DRAGEN RNA app aligned demultiplexed reads to R64-1-1. The authors obtained gene counts separately with Rsubread featureCounts. [Paper](https://doi.org/10.1038/s41586-025-09834-x) |
| P073, human PBMCs | 3.8.4 | The authors jointly attribute initial single-cell preprocessing, doublet identification and demultiplexing to DRAGEN, Cell Ranger and Freemuxlet. The passage does not assign an individual operation to DRAGEN. [Paper](https://doi.org/10.1038/s41588-024-02019-8) |
| P208, cleft-palate trios | 3.7.5 | CPSeq used the BaseSpace germline workflow for alignment, calling and QC. Joint calling combined gVCFs with pedigrees to flag potential de novo variants. GMKF followed a separate workflow. [Paper](https://doi.org/10.1016/j.ajhg.2025.09.009) |
| P222, Van der Woude syndrome | 3.7.5 | BaseSpace germline processing produced single-sample calls. The authors separately combined trio gVCFs with pedigrees for de novo calling, then applied genotype, parental allele-balance and frequency filters. [Paper](https://doi.org/10.1016/j.ajhg.2025.08.008) |

**To run these DRAGEN analyses**, use a licensed compatible DRAGEN platform or an authorized BaseSpace project with the appropriate app and release. For the trio workflow, provide appropriately consented inputs, matched reference and pedigrees. For P073, establish DRAGEN’s specific operation before attempting reproduction. The checked Linux host has no DRAGEN installation, device or configured BaseSpace CLI. No paid job was submitted. [DRAGEN v3.7 platform](https://support.illumina.com/content/dam/illumina-support/help/Illumina_DRAGEN_Bio_IT_Platform_v3_7_1000000141465/Content/SW/Informatics/Dragen/IntroPlatform_fDG.htm) · [BaseSpace germline documentation](https://support.illumina.com/downloads/dragen-germline-pipeline-online-help.html)
