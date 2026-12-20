# GATK germline workflows in 30 papers

**Check the neutral baseline before interpreting zero calls.** The [GATK copy-ratio guide](literature/gatk-copy-number.md) covers segmentation, native Java calling and the separate R006 workbook check. All 37 detailed totals agree. Churchill and study LOH calling remain open.

The original review below covers 40 GATK passages in 30 papers. The [20 December 2026 catalog mapping](literature/gatk-copy-number-papers.tsv) covers 31 GATK entries across 27 papers plus one related Churchill entry from the same selection. Use that mapping for current counts. The source review distinguishes newly called variants, inherited callsets, germline and somatic pipelines, copy-number workflows and cases where another engine implemented a GATK protocol. Each entry links its DOI and identifies the methods paragraphs and the reported version. [Study roles](literature/gatk-germline-studies/SOURCE-ROLES.json)

## Warnings and required actions

- **Check the actual engine and edition.** P132 used different releases and recalibration procedures in the UK and Iceland. P180 used a separate Long Ranger workflow for Syrian comparisons. P220 began with previously called gnomAD genotypes. P229 describes Sentieon in Methods and GATK in Results. P248 prints `4.1.5.0135`. Obtain the original executable or workflow when the edition is ambiguous.
- **Legacy mapping-quality annotations.** Newer GATK releases reject certain older gVCFs carrying `RAW_MQ`. Prefer gVCFs regenerated consistently with the chosen caller. If historical inputs must be used, the two genotyping methods accept `--allow-old-rms-mq true` for 4.1.9.0, 4.2.2.0 and 4.7.0.0. This explicitly selects the upstream deprecated calculation. Depth definitions and resulting RMS mapping qualities can differ. The run records the choice in `WARNINGS.md`.
- **Check known sites, intervals and read groups.** BQSR learns sequencing-error covariates from the supplied BAM and known sites. Match their assembly and read-group identities. An empty training table or no changed bases produces a warning. Five records from the archived public validation BAM had a nonzero mate position and an absent mate contig. The comparison excluded those five explicitly and preserved their read names. The archived input is intact.
- **Unavailable runtime.** Exit 3 skips the operation and writes recovery instructions to `WARNINGS.md`. Supply the matching JAR and Java executable on an authorized host. GenomicsDB also requires working native libraries. Use the qualified Linux environment if a local native library cannot load. An invalid input, stale workspace or failed upstream analysis returns 2. Inspect the named log, correct the cause and rerun to a new output directory.
- **Study-level reproduction.** Published VQSR training, legacy indel realignment, UnifiedGenotyper, CNV models, somatic filters and cohort-specific QC have separate requirements. See the study role for the outstanding inputs and operations.

## Install the selected release

The JAR and release ZIP are pinned by SHA-256. Installation supports an existing local archive or an authorized download. Choose a new private directory for each edition. [Official GATK releases](https://github.com/broadinstitute/gatk/releases) · [Verified files](literature/gatk-germline-studies/RUNTIMES.json)

| GATK version | Java used for the Linux comparison |
| --- | --- |
| 4.0.12.0 | Temurin 8 |
| 4.1.9.0 and 4.2.2.0 | OpenJDK 11 |
| 4.7.0.0, the default | OpenJDK 21 |

```sh
python3 tools/literature/install_gatk.py --allow-download --version 4.1.9.0 \
  --environment "$HOME/.local/opt/omicsmatic/gatk-studies/4.1.9.0" \
  --java /usr/lib/jvm/java-11-openjdk-amd64/bin/java
```

Launch OmicsMatic with its normal Java runtime. Its `--java` option selects the JVM for the external GATK release. On the authorized host the four JARs are under `$HOME/.local/opt/omicsmatic/gatk-studies/<edition>/gatk.jar`. The private Java 8 runtime used for 4.0.12.0 is under `$HOME/.local/opt/omicsmatic/gatk-studies/temurin8`. [Java 8 source and checksum](literature/gatk-germline-studies/JAVA8.json)

## Recalibrate base qualities

Prepare an indexed, coordinate-sorted, single-sample BAM with explicit read groups, a matching uncompressed FASTA with its FAI and sequence dictionary, and the study’s known-sites resources. Put one indexed VCF path per line in `known-sites.txt`. Relative paths resolve against the list’s directory. Both plain VCF with a Tribble index and compressed VCF with a tabix index are supported.

```sh
gatk_run() {
  java -jar omicsmatic.jar gatk-tools --no-config --gatk-version 4.1.9.0 \
    --gatk "$HOME/.local/opt/omicsmatic/gatk-studies/4.1.9.0/gatk.jar" \
    --java /usr/lib/jvm/java-11-openjdk-amd64/bin/java "$@"
}

gatk_run --method bqsr-train --reference genome.fa --input sample.bam \
  --known-sites-list known-sites.txt --out trained
gatk_run --method bqsr-apply --reference genome.fa --input sample.bam \
  --recal-table trained/recalibration.table --out applied
```

Training emits the original GATK report, including its covariate tables and the total substitution observations in `results.tsv`. Application emits `recalibrated.bam` and its index. The adapter checks retained read identities, bases, mate fields and coordinates and reports how many reads changed base quality. Add `--region CHR:START-END` to either operation to restrict that stage. A whole-sample table can be applied separately to multiple intervals.

## Import single-sample gVCFs and jointly genotype the cohort

Place one indexed, single-sample gVCF path per line in `samples.txt`. Use the same reference build and unique sample IDs. Select the contig, inclusive interval and cohort batch size explicitly. The example uses chromosome 20 on GRCh37. Choose ploidy from the study design.

```sh
gatk_run --method genomicsdb-import --reference genome.fa --inputs-list samples.txt \
  --region 20:10087820-10684106 --batch-size 50 --out imported
gatk_run --method genotype-genomicsdb --reference genome.fa --workspace imported \
  --ploidy 2 --out cohort
```

The import retains the GenomicsDB workspace, its sample map, interval and hashes. The entire completed import directory can be moved. The genotyping command verifies its edition, reference, members and sample identities before producing `variants.vcf` and its index. Compare downstream results from GenomicsDB and combined gVCFs where the distinction matters for replication. At GRCh37 20:10433328, GATK 4.0.12.0 assigned NA12891 ATATAT/AAT through GenomicsDB and A/ATATAT through combined gVCFs. The three newer releases reordered the alternate alleles at that site and agreed on the called allele sequences. All four GenomicsDB outputs matched their respective direct upstream runs. [Measured comparisons](literature/gatk-germline-studies/QUALIFICATION.json)

## Results by release

The public BAM supplied 1,505 valid alignments for training. Application over chromosome 20 positions 1,000,000–1,001,000 retained 709 reads and changed qualities in 691. Every emitted BAM record and every recalibration data table matched a separate direct invocation of the same release. The gVCF and joint-VCF comparisons used all variant data lines.

| GATK | Substitution observations in training | Single-sample gVCF records | Joint VCF records | Sites with matching allele genotypes across both cohort workflows |
| --- | ---: | ---: | ---: | ---: |
| 4.0.12.0 | 134,867 | 63 | 24 | 23 of 24 |
| 4.1.9.0 | 134,845 | 65 | 24 | 24 of 24 |
| 4.2.2.0 | 134,845 | 65 | 24 | 24 of 24 |
| 4.7.0.0 | 134,845 | 65 | 24 | 24 of 24 |

## Reproduce the public comparison

Restore the source archive using its generation-pinned GCS command, extract it to a new directory and run the following with SAMtools, BGZip and tabix on Linux. The source package includes the original 1000 Genomes trio inputs, Broad’s GRCh37 reference for chromosomes 20 and 21, and dbSNP sites. The preparation retains the source VCF records and removes header declarations for contigs absent from this reference panel. [Reference sources and restore command](literature/gatk-germline-studies/REFERENCE-GCS.json)

```sh
python3 tools/literature/gatk_germline_studies/qualify.py prepare --reference extracted --new panel
python3 tools/literature/gatk_germline_studies/qualify.py compare --reference panel \
  --jar /path/to/omicsmatic.jar --runtimes "$HOME/.local/opt/omicsmatic/gatk-studies" \
  --version 4.1.9.0 --new compare-4.1.9.0
```
