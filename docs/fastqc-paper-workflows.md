# FastQC for raw reads and alignments

Use `sequence-qc --method fastqc` to run the original FastQC release, keep its HTML and ZIP reports, and check the reported read totals against the inputs. The 24 catalog papers use the program at different stages. P037 checked both raw and trimmed RNA-seq reads, P133 assessed trimming in RNA-seq and ATAC-seq, and P192 checked raw and mapped single-nucleus data. P027 used 0.11.8 for RIP-seq and 0.12.1 for the splicing workflow. The source record links each interpretation to the article DOI and exact methods paragraphs. [Study roles](literature/fastqc/SOURCE-ROLES.json)

### Install the required release

Choose from 0.11.4, 0.11.7, 0.11.8, 0.11.9, 0.12.1 and 0.13.0. An omitted version selects the project's existing 0.13.0 default. Use an explicit environment path for each release. The installer verifies the archive and extracted files. [FastQC upstream](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)

```sh
python tools/literature/install_fastqc.py --version 0.11.8 --allow-download --environment /path/to/fastqc-0.11.8
java -jar omicsmatic.jar sequence-qc --method fastqc --fastqc-version 0.11.8 \
  --fastqc-home /path/to/fastqc-0.11.8/FastQC \
  --reads sample_R1.fastq.gz --reads2 sample_R2.fastq.gz --out qc-raw
```

For a pre/post-trimming comparison, run the command again on the trimmed files with a new output directory. Omit `--reads2` for single-end data. Keep the assay, mate identity, processing stage and release with each report.

### Check an alignment

```sh
java -jar omicsmatic.jar sequence-qc --method fastqc --fastqc-version 0.12.1 \
  --fastqc-home /path/to/fastqc-0.12.1/FastQC \
  --alignment sample.bam --alignment-scope mapped --out qc-mapped
```

Use `--alignment-scope all` for all alignment records, or `mapped` for the upstream mapped-only mode. SAM and BAM are supported. The latter mode skips unmapped records and applies the release’s rules for terminal soft clips. Secondary and supplementary alignment records can contribute. The FastQC report counts alignment records, so multiple alignments of one read can contribute multiple times. P192 leaves the release and mapped-input options unspecified. Record your choices when applying this workflow to another dataset.

### Warnings and required actions

- **Missing runtime or version mismatch (exit 3).** Check the selected release and compiled directory. Install the matching official archive where installation is permitted, then rerun in a new output directory. The skipped analysis records its reason in `WARNINGS.md`.
- **Invalid input or no eligible reads (exit 2).** Inspect the alignment, the selected population or the FASTQ pair. The workflow withholds the results table. Inspect the run’s warning file and logs before retrying.
- **Module WARN or FAIL (analysis completed).** Read the individual module, its HTML plot and the library protocol. The program retains the original module findings. On the same public blood sample, 0.11.4–0.11.9 flagged five modules as FAIL, while 0.12.1 and 0.13.0 flagged four. A change in the number of flags across releases can therefore occur with identical reads. [Validation results](literature/fastqc/QUALIFICATION.json)

### Reproduce the comparison

The validation covers six releases on paired FASTQ, all and mapped SAM, all-record BAM and a public mapped BAM. It compares complete text module output and summaries with direct execution, verifies read counts and checks the effect of clipping. The synthetic SAM includes unmapped, reverse, secondary, supplementary, duplicate and vendor-QC-fail records. It contributes 19 records in all mode and 18 in mapped mode. Its 28-base soft-clipped read contributes 20 bases in mapped mode. Each paper's original sequencing run remains a separate replication task.

The public input contains the first 5,000 records of the archived pooled human blood alignment from SRR5398235. Restore the generation listed below and verify its SHA-256. With samtools 1.19.2, run the following commands on the extracted `panel.bam` to obtain the comparison BAM. [Reference generation and file checksums](literature/popscle/REFERENCE-GCS.json)

```sh
samtools view --no-PG -h panel.bam | awk '/^@/ {print; next} {if (++n <= 5000) print}' | samtools view --no-PG -bo blood-5000.bam -
# Expected SHA-256: 14b3d1815de6f268a4e6708d79e5e8dcfa6929dd05539690bd22841b978e8da1
python tools/literature/qualify_fastqc_releases.py --java /path/to/java --jar /path/to/omicsmatic.jar \
  --runtimes /path/to/fastqc-releases --public-bam blood-5000.bam --out /path/to/new-comparison
```

The comparison expects each compiled distribution at `<runtimes>/<version>/FastQC`. Use the installer with a version-specific environment directory. The study review can be checked with `python -B tools/literature/fastqc_release_catalog.py --xml-cache /path/to/frozen-xml`.
