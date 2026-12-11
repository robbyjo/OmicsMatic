# P011 DLP+ sequencing inputs and alignment

Billing et al. used Mondrian within Isabl to process single-cell whole-genome sequencing from four COLO320DM populations. Their Methods identify BWA-MEM for read alignment and DeStruct for the joint structural-variant call. They give neither the Mondrian version nor the original workflow input manifest. END-seq belongs to a different BioProject. The Zenodo archive supplies joint breakpoint predictions, read-to-cell support, regional bins, repeat locations and figure code. The DeStruct study guide documents the authors’ filtering and figures. [Nature Methods and data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645644/) · [DLP+ sequencing project](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1505691) · [Author release](https://doi.org/10.5281/zenodo.21725678) · [Published breakpoint analysis](../destruct/PAPERS.md)

| Run | Population | NCBI paired spots | Submitted BAM bytes | Cells in released support table | Released rows |
|---|---|---:|---:|---:|---:|
| SRR39951680 | 1month_sgFANCM | 652,846,314 | 63,456,410,559 | 888 | 255,908 |
| SRR39951681 | 2month_RP2119 | 687,063,234 | 66,845,408,764 | 869 | 226,832 |
| SRR39951682 | 2month_DMSO | 1,042,668,197 | 100,961,412,403 | 896 | 454,932 |
| SRR39951683 | T0 | 1,035,065,714 | 100,538,980,688 | 905 | 482,630 |
| **All four** | | **3,417,643,459** | **331,802,212,414** | **3,558** | **1,420,302** |

NCBI RunInfo identifies all four runs as public, paired whole-genome libraries sequenced on Illumina NovaSeq X, with 905,309,141,366 sequenced bases. ENA lists one submitted BAM per population, gives zero in its read-count and base-count columns and leaves the generated FASTQ links blank. The crosswalk preserves both source records. The RP2119 BioSample alias spells out the inhibitor, while its submitted library and the authors’ processed files use the shorter RP2119 name. [NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA1505691) · [ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJNA1505691)

## Review the study inputs

Use the exact ENA field list in the linked reference receipt. The authors’ support file is in the archive’s **data** directory. NCBI RunInfo and the support file are optional. [ENA metadata and versioned source files](STUDY-REFERENCES.json) · [Source files and code](https://doi.org/10.5281/zenodo.21725678)

~~~sh
java -jar omicsmatic.jar mondrian study \
  --runs P011-alignment-inputs.tsv --runinfo P011-SRA-runinfo.csv \
  --cell-support COLO320DM-destruct-reads-cells.csv.gz --out p011-inputs
~~~

The four-library table retains the run, experiment, BioSample, names used by both sources, submitted BAM basename, URL, byte size, MD5 and sequencing counts. Supply **--bam-dir** to verify every local BAM against the submitted size and full MD5 before emitting local paths. Without that option, the local verification column stays blank. Each row in the cell-support output keys a cell ID to its run and released library. Counts include repeated support records from the input, as required for a crosswalk to the deposited read assignments. A cell absent from this table may still appear in the sequencing data.

The final packaged command verified all four crosswalk rows against ENA and NCBI, and the supporting-row count for every one of the 3,558 cells matched an independent reading of the original CSV. The retained study archive contains both measured crosswalk tables. [Packaged study comparison](STUDY-VALIDATION.json) · [Scientific archive and restoration](STUDY-ARCHIVE.json)

The first 4 MiB of each submitted BAM contained 290,292 complete alignment records in total. Across the four ranges, 143,066 primary read pairs retained both sequences and qualities plus matching read-group and cell tags. Their original alignments all fall on chromosome 1. The public chromosome-subset workflow reference contains chromosomes 20–22, and the historical per-cell control assignments used by the workflow were unavailable. A P011 cell realignment was therefore skipped. A coordinate-sorted prefix samples early reference positions, so its counts cannot be extrapolated to all study cells. [Bounded paired-read measurements](STUDY-PREFIX-PAIRS.json) · [Source versions](STUDY-REFERENCES.json)

**Original study replay requires additional inputs.** To rerun alignment, supply paired FASTQs grouped by original cell, lane and flowcell, the corresponding cell metadata and compatible references. The archive identifies four population-level BAMs. The original public Mondrian breakpoint WDL exposes a tumour/normal pair, while the paper describes a joint call across four populations. A four-population job needs the appropriate caller inputs and original configuration. This input review does not execute that sequencing job. [Original alignment workflow](https://github.com/mondrian-scwgs/mondrian/blob/v0.0.93/mondrian/alignment.wdl) · [Original breakpoint workflow](https://github.com/mondrian-scwgs/mondrian/blob/v0.0.93/mondrian/breakpoint_calling_destruct.wdl)

## Original alignment control

The original Mondrian v0.0.93 paired-FASTQ benchmark includes two human SA1090 cells. The first supplied 3,731 read pairs and the second 4,788. Its released reference bundle includes human chromosomes 20–22 and the original mouse and salmon screening references. The Java command ran the unchanged WDL in Cromwell 66 and published all 15 declared products. [Upstream input sheet](https://github.com/mondrian-scwgs/mondrian/blob/v0.0.93/tests/alignment.json) · [Original reference comparison](https://github.com/mondrian-scwgs/mondrian/blob/v0.0.93/tests/compare_all.sh) · [Exact input versions](STUDY-REFERENCES.json)

| Cell | Screened reads | Primary alignment records | All alignment records | Mapped records | Median insert size | TSS enrichment |
|---|---:|---:|---:|---:|---:|---:|
| SA1090-A96213A-R22-C43 | 7,462 | 7,420 | 7,717 | 3,041 | 41.5 | 0.145573 |
| SA1090-A96213A-R20-C28 | 9,576 | 9,560 | 9,897 | 4,748 | 37.0 | 0.097442 |

The authors’ original benchmark comparator passed. Independent comparisons matched all 92 shared alignment fields and all 306 GC fields under the comparator’s numerical tolerance. The GC table contains both cells and one reference row. The published benchmark omits TSS enrichment, so the last column reports newly computed values. All 17,614 merged records matched a separately executed original per-cell run on sequence, quality, flags, coordinates and non-header tags. The original metadata marks both cells as controls. All records appear in the control BAM, and the pass and contaminated BAMs contain zero records. [Measured results, hashes and earlier attempts](ALIGNMENT-CONTROL.json)

**Original runtime recovery.** The original image under PRoot aligned reads but its R process failed when Picard generated insert-size plots. The restored image’s original R executable worked directly on the host. Its default certificate path then failed at the NCBI GRCh37 assembly-report lookup. The successful run used the image tools with the host’s trusted PEM CA bundle. To use this route on a compatible Linux host, point the helper at the unpacked original image's root filesystem and supply your trusted CA bundle. It creates launchers in a new directory and prints the configuration path for **mondrian run --backend-config**. [Portable local configuration](../../../tools/literature/mondrian/configure_alignment_host.py) · [Workflow invocation](UPSTREAM.md)

~~~sh
python tools/literature/mondrian/configure_alignment_host.py \
  --rootfs /path/to/unpacked-image/rootfs --out alignment-backend \
  --ca-bundle /etc/ssl/certs/ca-certificates.crt
~~~

**Recovery.** Exit 3 identifies a missing requested input. Restore that file or omit the optional analysis, then retry in a new output directory. Exit 2 identifies malformed or inconsistent inputs. Compare the accession, run labels, field list and checksums against the source records. The output includes WARNINGS.md and analysis-status.json.
