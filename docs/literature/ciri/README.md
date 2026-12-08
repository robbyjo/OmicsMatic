# Circular RNA detection and quantification

The human cortex study in the 250-paper catalog used CIRI2 to detect back-splice junctions and CIRIquant to estimate circular RNA abundance. Six commands support its discovery, quantification, and cohort analysis steps. Start with the row matching the data you already have. [Cortex study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824624/) · [Study methods and observed results](PAPERS.md)

| Starting data | OmicsMatic command | Result |
| --- | --- | --- |
| BWA-MEM SAM and matching reference FASTA | `ciri detect-original` | Original CIRI2 2.0.6 calls and read support. |
| CIRI2 call table | `ciri cortex-candidates` | The study's six-column candidate file. The authors' discovery script retains at least two junction reads and a junction-read ratio of at least 0.05. |
| Paired FASTQs and an indexed reference configuration | `ciri quantify-original` | Original CIRIquant 1.1.3 workflow outputs. An existing candidate file and genomic alignment may be supplied. |
| Candidate list plus genome and circular-junction BAMs | `ciri quantify` | Native Java counts, junction ratios, normalized abundance and the fragment IDs supporting each BSJ. |
| Per-library CIRIquant GTF files and a sample list | `ciri matrix` | Library information, circle annotation, BSJ and junction-ratio matrices. |
| Per-library detections, or published exclusive cohort counts | `ciri cohort-overlap` | Per-cohort counts, overlaps and recurrence after a specified prevalence threshold. |

Run `java -jar omicsmatic-0.4.1.jar ciri --help` for input names and options. Each operation needs a new output directory. **Exit 3 (SKIP3)** means a required input, runtime, or reference could not be used. Read `WARNINGS.md`, restore the named prerequisite, and rerun. **Exit 2 (FAIL2)** identifies a malformed input, invalid option, or failed computation. The warning identifies what to correct. [Native alignment counting](NATIVE.md) · [Matrix inputs and outputs](MATRIX.md) · [Original runtime prerequisites](ORIGINAL.md)

## Published cortex comparison

The package reproduces all 29 nonzero intersections in Figure S3D and all five cohort totals in Figure S3A. Of 24,243 distinct circRNAs in the five plotted cohorts, 18,241 appear in two or more. The four cohorts contributing to the eQTL analysis contain 24,215 distinct circRNAs in the figure. The paper reports 23,548 entering that analysis. The released counts do not identify the 667 individual exclusions. [Published figure comparison](STUDY-FIGURE.json) · [Study and data availability](PAPERS.md)
