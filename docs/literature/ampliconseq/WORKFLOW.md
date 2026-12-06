# CRUK Cambridge Institute ampliconseq

The CRUK-CI workflow calls variants from targeted sequencing alignments and estimates the background substitution noise at each position within an amplicon. OmicsMatic provides the original Nextflow workflow, the original R noise estimator, and Java commands for panel grouping and variant-table processing. [Upstream release 1.0](https://github.com/crukci-bioinformatics/ampliconseq/tree/48e81e68c12eac2e161b5fda80a6fbfed77eb709) · [Native table formats](NATIVE.md) · [Verified mouse study comparisons](PAPERS.md)

## Prepare target groups in Java

```sh
java -jar omicsmatic.jar ampliconseq group-targets \
  --amplicons panel.csv --reference-index mouse.fa.fai --out panel-groups
```

Provide the six original fields `ID`, `Chromosome`, `AmpliconStart`, `AmpliconEnd`, `TargetStart`, and `TargetEnd`. Use one-based, inclusive coordinates for the amplified interval and the enclosed target. Supply the FASTA index for the assembly of those coordinates. Rows are sorted by chromosome in index order, then by amplicon start and end. Duplicate IDs, duplicate input intervals and out-of-reference intervals produce a failure.

The original groups use a cyclic assignment and count each amplicon in its own overlap total. Two amplicons that share an endpoint overlap. An interval that reaches a later row also reaches every intervening start on that chromosome, so assigning groups cyclically with the largest individual overlap count separates every overlapping pair. The assignment continues across chromosome boundaries. See `amplicon_groups.tsv` and the per-group `amplicons.N.bed` and `targets.N.bed`; both BED forms have zero-based starts and exclusive ends. [Original R program](https://github.com/crukci-bioinformatics/ampliconseq/blob/48e81e68c12eac2e161b5fda80a6fbfed77eb709/bin/create_non_overlapping_amplicon_groups.R)

## Call variants and estimate noise

```sh
java -jar omicsmatic.jar ampliconseq run-original \
  --source /software/ampliconseq-1.0 --nextflow /software/nextflow \
  --samples samples.tsv --amplicons panel.csv --reference mouse.fa \
  --bam-dir /data/alignments --variant-caller vardict --min-af 0.01 --out calls

java -jar omicsmatic.jar ampliconseq fit-noise-original \
  --source /software/ampliconseq-1.0 --rscript /software/R/bin/Rscript \
  --pileup-counts pileup-counts.tsv --out background
```

The backend may use locally installed commands, Docker, Singularity, or the verified userspace installation of the upstream image. Select the latter with `--backend userspace --runtime-dir DIR`. The full workflow accepts an original sample sheet with `ID` and `Sample`, indexed BAM alignments, a panel and the matching reference FASTA, index and sequence dictionary. The original extractor needs a readable index for each input BAM. It also creates indexes for the extracted amplicon groups. If a BAM or FASTA is staged under a new filename, keep its matching index beside that filename. Set `--bam-dir` when relative BAM paths are rooted somewhere other than the sample sheet’s directory. A `--settings` JSON object or two-column TSV can set upstream noise, coverage and annotation options. Relative paths in this file resolve from its own directory. The standalone estimator takes the upstream pileup count table and optionally the calls to exclude from fitting. Its two threshold tables index the estimated noise by position and by library. Supply those tables to the Java `apply-noise` command. [Original estimator](https://github.com/crukci-bioinformatics/ampliconseq/blob/48e81e68c12eac2e161b5fda80a6fbfed77eb709/bin/compute_background_noise_thresholds.R)

## Paper settings

The intestinal transformation study used a minimum variant allele fraction of **0.01 (1%)**. It also required at least two overlapping amplicons supporting the variant and at least five mutant reads, and excluded indels and samples with a median below ten reads per amplicon. The colitis study used ampliconseq to check a separate replicate-based caller and specified **0.01% (0.0001)**. Both studies used the GRCm39 alignment reference. The authors provide no exact ampliconseq checkout. [Transformation study](https://doi.org/10.1038/s41586-025-09762-w) · [Colitis study](https://doi.org/10.1038/s41588-026-02673-0)

The published NG-TAS human reference panel includes 377 intervals on 14 chromosomes. The Java grouping table and all 12 BED files matched the original R output byte for byte. Both mouse assay panels and their combined design also matched across 51 files. [Human panel comparison](PANEL-COMPARISON.json) · [Mouse study evidence](STUDY-COMPARISON.json)

## Warnings and recovery

**SKIP3** means a required input or runtime was unavailable. Open the output directory’s `WARNINGS.md`, restore the specified file or dependency, then select a fresh output directory. **FAIL2** flags an invalid input, original task failure or unsuccessful output check. The warning and `runtime.log` identify the failing stage. A published reference panel and a mouse study require their own matching assemblies.
