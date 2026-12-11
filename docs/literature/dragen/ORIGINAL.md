# DRAGMAP DNA alignment and DRAGEN germline calling

## Index and align with DRAGMAP

```sh
omicsmatic dragen dragmap-index --fasta reference.fa --executable /opt/dragmap/dragen-os \
  --threads 8 --out indexed
omicsmatic dragen dragmap-align --reference indexed/index --read1 sample_R1.fastq.gz \
  --read2 sample_R2.fastq.gz --sample SAMPLE --read-group RG1 \
  --executable /opt/dragmap/dragen-os --threads 8 --out mapped
```

Supply Illumina's GPL-licensed DRAGMAP 1.3.0 binary or set `DRAGMAP_EXECUTABLE`. The indexer writes its original compressed hash table and reference files under `index/`. The aligner accepts single-end reads when `--read2` is omitted. Both commands expose `--timeout-seconds`, which defaults to one day. Component setup errors appear on the console and in `WARNINGS.md`. On an upstream error, inspect `original.log` and rerun in a new output directory. [Original installation and usage](https://github.com/Illumina/DRAGMAP/tree/2e0ec6856bf88f869e89283b650ada53bac75d80) · [GPL license](https://github.com/Illumina/DRAGMAP/blob/2e0ec6856bf88f869e89283b650ada53bac75d80/COPYRIGHT)

`alignment.sam` contains the original records. `alignment-summary.tsv` gives the number of input templates, primary reads, mapped primary reads, and secondary or supplementary records. The upstream CSV retains its alignment metrics; paired input also yields the original insert-size statistics. The OmicsMatic command checks paired FASTQ names, primary alignment counts, both mates and the original SAM program header. DRAGMAP 1.3.0 prints `1.3.0` with `--version` and embeds the older `VN:0.2020.08.19` in its SAM program header. Both identifiers are preserved. [Runtime and build evidence](ORIGINAL-ENVIRONMENT.json)

## Public human alignment comparison

The independently executed DRAGMAP binary indexed bases 1–2,000,000 of human reference GRCh37 chromosome 20. SAMtools recovered 619 complete templates and 272 singletons from Broad's public NA12878 CEU-trio HiSeq BAM. In paired mode, the original mapper emitted 1,238 primary records and one supplementary alignment. It mapped 1,216 primary reads. In single-end mode it mapped 265 of 272 singletons. The archived whole-genome BAM and regional DRAGMAP results agreed on chromosome, start coordinate and strand for 1,034 paired reads and 202 singletons. Of those, 883 and 166 also retained the same CIGAR. These comparisons use a regional reference and a different aligner from the historical BAM. Direct and packaged executions produced identical index payloads and all 1,511 SAM alignment records. The original SAM command line stores the invocation path, which differs between runs. All scientific CSV metrics and the paired insert statistics matched. The separate wall-clock mapping rates are retained in the receipt. [Public source and restoration](ORIGINAL-REFERENCES.json) · [Direct and packaged comparison](ORIGINAL-ALIGNMENT.json)

```sh
python3 -B tools/literature/dragen/dragmap_reference.py --mapper /opt/dragmap/dragen-os \
  --archive gatk-trio-references.tar.gz --jar /path/to/omicsmatic.jar \
  --out dragmap-comparison
```

Use Python 3.11 or later, Java and SAMtools. The script checks the source archive and the individual BAM and FASTA hashes, regenerates the index and FASTQs, and compares original and packaged records with a separate SAMtools flag count.

## Historical and licensed workflows

**The two studies' BaseSpace DRAGEN Germline 3.7.5 variant calls and pedigree joint calls remain unexecuted.** P208 and P222 describe a vendor workflow producing per-sample calls and joint trio calls. The four cataloged uses span different products, including BaseSpace RNA alignment and 10x single-cell preprocessing. To run the germline engine, provide an authorized `dragen` installation, matching reference, appropriate hardware or licensed software mode and study inputs. The checked Linux host had no vendor binary, licensing utility, standard installation directory or Xilinx PCI device. The newer CPU-based 4.6 Software Mode requires a private online entitlement and can incur per-sample charges. [BaseSpace 3.7.5 documentation index](https://support.illumina.com/downloads/dragen-germline-pipeline-online-help.html) · [DRAGEN 3.7 joint analysis](https://support.illumina.com/content/dam/illumina-support/help/Illumina_DRAGEN_Bio_IT_Platform_v3_7_1000000141465/Content/SW/Informatics/Dragen/JointAnalysis_fDG.htm) · [Illumina CPU mode licensing and deployment](https://developer.illumina.com/news-updates/dragen-v4-6-your-webinar-questions-answered)

`dragen-os` implements Illumina's published DNA mapper. Its output consists of read alignments. The Broad/Illumina DRAGEN-GATK pipeline combines this mapper with GATK HaplotypeCaller. GATK's DRAGEN-GATK mode targets concordance with selected vendor behavior. Strelka2 is a separately named caller. Results from those programs cannot establish that the licensed historical DRAGEN germline or pedigree workflow was run. [DRAGEN-GATK component definitions](https://gatk.broadinstitute.org/hc/en-us/articles/4410953761563-Introducing-DRAGMAP-the-new-genome-mapper-in-DRAGEN-GATK) · [GATK HaplotypeCaller](https://gatk.broadinstitute.org/hc/en-us/articles/54698694431131-HaplotypeCaller) · [Strelka2](https://github.com/Illumina/strelka)
