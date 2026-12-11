# BCL Convert across three published sequencing studies

**Original demultiplexing was skipped for all three papers.** The selected GEO deposits and ENA manifests provide downstream files. They list no study instrument run folder, original sample sheet or per-lane demultiplexing statistics. To reproduce a conversion, obtain the original run and sheet and supply an eligible installation matching the paper’s release. The independent public report fixtures exercise the CSV reader. [Supported native conversion](NATIVE.md) · [Original conversion](ORIGINAL.md) · [Demultiplexing report reader](REPORT.md)

| Paper and software | Deposited assay examined | Public sequencing manifest | First 128 read pairs per selected run |
| --- | --- | --- | --- |
| P029, *Nature*, BCL Convert release unspecified | Yeast paired-end RNA sequencing, NextSeq 2000. Authors report two 59-base reads. BaseSpace DRAGEN RNA alignment and featureCounts gene counting followed conversion. | GSE303345 has 15 GEO samples, 15 ENA experiments, 16 runs and 32 FASTQ files. One experiment has two runs. GEO also supplies a gene-count matrix. | SRR34663928. R1 spans 56–59 bases and R2 spans 55–59. [Article](https://doi.org/10.1038/s41586-025-09834-x) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303345) · [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJNA1294875) |
| P051, *Nature*, BCL Convert 3.6.3 | Mouse BD Rhapsody whole-transcriptome and sample-tag libraries had separate sequencing indexes. The paper, GEO series and both sample records report a NextSeq 2000 P2 run with 60- and 42-base reads, Control Software Suite 1.4.1, and BCL Convert 3.6.3. Assigning cells to samples using tags occurs downstream. | GSE266680 includes 12 subseries. We examined the GSE301172 BALB/c and C57BL6 mouse subseries because GEO separately identifies both libraries. It contains two NextSeq 2000 runs and four FASTQs. GEO supplies a downstream R object. | SRR34310014 (tags) and SRR34310015 (transcriptome). Every sampled pair had 51 bases in R1 and 75 in R2. In both runs the archive’s total base count divided by its read count is exactly 126. The archived observations differ from the cycle lengths in the paper. The source of that difference is unresolved. [Article](https://doi.org/10.1038/s41586-025-09807-0) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301172) · [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJNA1284218) |
| P158, *Nature Genetics*, BCL Convert 3.9.3 | Mouse ChIP-seq, NextSeq 500. The paper reports paired 75-base reads. Both the paper and GEO describe adapter trimming, demultiplexing of files described as FASTQ and subsequent Bowtie 2 alignment. Their precise conversion and trimming settings remain unresolved. | GSE256419 is the eight-sample ChIP subseries of GSE299742. Its eight paired ENA runs have 16 FASTQ files. The GEO archive labeled RAW contains eight bigWig files. | SRR28058323 (non-target control input, replicate 1). Both mates span 70–76 bases. Of 128 records per mate, 78 R1 and 86 R2 records have length 76. The archived lengths differ from the nominal 75. [Article](https://doi.org/10.1038/s41588-025-02368-y) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE256419) · [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJNA1079385) |

## Public FASTQ comparison

All 26 runs in the three selected series have paired FASTQ links with file sizes and archive MD5 values. Their ENA submitted-file columns are empty. For each of four selected runs we retained compressed bytes 0–65,535 from each mate. Each HTTP response returned status 206 with the expected byte range and full length. The comparison uses the first 128 complete records from each prefix. These are deterministic leading records, so their quality and length distributions describe only the selected records. The manifest records the full-file metadata separately from the SHA-256 of the bytes actually read. [Source files and ranges](STUDY-INPUTS.json) · [Public archive measurements](STUDY-RESULTS.json)

The independent reader checks FASTQ structure, unique read names, mate order, length and quality. OmicsMatic’s existing `sequence-qc --method fastqc --engine native` command checks both mates and produces length histograms and per-cycle counts. The comparison checks counts, total bases, extrema, every length bin, A/C/G/T/N counts, observations and mean Phred quality by cycle. These measurements characterize the deposited FASTQs. Per-sample assignment accuracy and the fraction of undetermined clusters require original conversion outputs. [Packaged comparison](STUDY-PACKAGED.json) · [Measured tables and restore location](STUDY-ARCHIVE.json)

## Restore and repeat

Restore the 23 named objects into an empty directory using the `restore` arrays in the reference receipt. Each command selects a specific GCS generation. Two source objects reuse the previously verified DRAGEN references. Run the following from the repository root with the restored files in `raw`. The script checks their byte lengths and SHA-256 before calculating any results. Use new output paths. [Generation-pinned restore commands](STUDY-REFERENCES.json) · [Comparison script](../../../tools/literature/bcl-convert/published_reads.py)

```sh
python tools/literature/bcl-convert/published_reads.py raw study-results.json \
  --inputs docs/literature/bcl-convert/STUDY-INPUTS.json

python tools/literature/bcl-convert/published_reads.py raw study-packaged.json \
  --inputs docs/literature/bcl-convert/STUDY-INPUTS.json \
  --jar omicsmatic.jar --work new-qc-reports
```
