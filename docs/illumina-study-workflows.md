# Illumina sequencing workflows in six studies

OmicsMatic can review BCL Convert demultiplexing reports, inspect the released FASTQs and review the published DRAGEN trio-study tables. The original author runs remain unverified. The three BCL studies and four DRAGEN studies overlap at P029. [Source paragraphs and checksums](literature/illumina-studies/SOURCE-ROLES.json)

## BCL Convert

| Study | Reported release | Input and use |
| --- | --- | --- |
| P029, yeast RNA | Unspecified | Demultiplexed paired 59-base reads from a NextSeq 2000. The subsequent RNA alignment was performed in BaseSpace. [Paper](https://doi.org/10.1038/s41586-025-09834-x) |
| P051, mouse neutrophils | 3.6.3 | Produced sample FASTQs from a NextSeq 2000 P2 run with 60- and 42-base reads. The pooled BD Rhapsody transcriptome and sample-tag libraries had separate sequencing indexes. Cellular sample-tag assignment was a later step. [Paper](https://doi.org/10.1038/s41586-025-09807-0) |
| P158, mouse ChIP-seq | 3.9.3 | Reported demultiplexing paired 75-base NextSeq 500 data before Bowtie 2 alignment. The paper describes trimming before demultiplexing and calls the inputs FASTQs. The exact trimming and conversion settings are unresolved. [Paper](https://doi.org/10.1038/s41588-025-02368-y) |

Use `bcl-convert report` on the original demultiplexing CSV. For the three papers, public FASTQ manifests and mate measurements are available. P051’s deposited mouse transcriptome and sample-tag libraries both give 51/75 bases in the sampled pairs, compared with the published 60/42. [Report reader](literature/bcl-convert/REPORT.md) · [Study evidence](literature/bcl-convert/PAPERS.md)

**Original study conversion skipped.** To run `bcl-convert convert-original`, supply the licensed executable, an eligible instrument run folder and its original sample sheet. Illumina lists both historical releases. Its standalone terms specify internal-use and instrument ownership conditions. [Private conversion workflow](literature/bcl-convert/ORIGINAL.md) · [Illumina downloads](https://support.illumina.com/sequencing/sequencing_software/bcl-convert/downloads.html)

OmicsMatic supports the NextSeq 500/550 lane-aggregated layout in Java. A public re-encoded run matched Picard on all passing sequences, qualities and order. The original P158 BCL Convert settings and the P029/P051 NextSeq 2000 runs remain unverified. [Native command and supported formats](bcl-fastq.md)

## DRAGEN

| Study | Reported release | Input and use |
| --- | --- | --- |
| P029, yeast RNA | Unspecified | The BaseSpace DRAGEN RNA app aligned demultiplexed reads to R64-1-1. The authors obtained gene counts separately with Rsubread featureCounts. [Paper](https://doi.org/10.1038/s41586-025-09834-x) |
| P073, human PBMCs | 3.8.4 | The authors jointly attribute initial single-cell preprocessing, doublet identification and demultiplexing to DRAGEN, Cell Ranger and Freemuxlet. The passage does not assign an individual operation to DRAGEN. [Paper](https://doi.org/10.1038/s41588-024-02019-8) |
| P208, cleft-palate trios | 3.7.5 | CPSeq used the BaseSpace germline workflow for alignment, calling and QC. Joint calling combined gVCFs with pedigrees to flag potential de novo variants. GMKF followed a separate workflow. [Paper](https://doi.org/10.1016/j.ajhg.2025.09.009) |
| P222, Van der Woude syndrome | 3.7.5 | BaseSpace germline processing produced single-sample calls. The authors separately combined trio gVCFs with pedigrees for de novo calling, then applied genotype, parental allele-balance and frequency filters. [Paper](https://doi.org/10.1016/j.ajhg.2025.08.008) |

Review the original P208 and P222 supplementary workbooks with `dragen released-variants`. For an available joint VCF, `dragen trio-candidates` reviews the caller’s de novo evidence and applies the selected paper’s filters. The separate open-source DRAGMAP adapters index a DNA reference and align DNA reads. [Study workbooks](literature/dragen/PAPERS.md) · [Trio workflow](literature/dragen/TRIO.md) · [Open-source alignment](literature/dragen/ORIGINAL.md)

**Original study callers skipped.** For matching licensed DNA workflows, `dragen align-call-original` and `dragen joint-trio-original` require a compatible DRAGEN platform and entitlement, properly consented inputs, an appropriate assembly and, for joint calling, a pedigree. The two BaseSpace studies used a service environment. P029 used the RNA app and P073 left the DRAGEN assignment unresolved. [Private caller setup](literature/dragen/README.md)
