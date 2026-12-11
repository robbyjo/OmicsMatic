# DRAGEN germline calling for human trios

The cleft-palate study used DRAGEN Germline 3.7.5 for CPSeq read alignment and variant calling, then used individual gVCFs and pedigrees to call variants jointly. The Van der Woude syndrome study also reports single-sample VCFs and a trio de novo analysis. Both papers publish selected variants with hg38 coordinates. The commands below expose the documented local DRAGEN protocol. The authors ran BaseSpace, and their private patient reads, licensed execution environment and complete application configuration are prerequisites for reproducing their runs. [Cleft palate, P208](https://doi.org/10.1016/j.ajhg.2025.09.009), [Van der Woude syndrome, P222](https://doi.org/10.1016/j.ajhg.2025.08.008), [DRAGEN 3.7 joint calling examples](https://support.illumina.com/content/dam/illumina-support/help/Illumina_DRAGEN_Bio_IT_Platform_v3_7_1000000141465/Content/SW/Informatics/Dragen/gVCFJointCallingExamples_fDG_dtREF.htm)

**Private execution is skipped on systems without the matching DRAGEN installation.** Provide the path to your own licensed executable through `--executable` or `DRAGEN_EXECUTABLE`. Release 3.7 requires a compatible DRAGEN processor and entitlement. Supply the prebuilt DRAGEN hash table for the intended assembly and edition. The wrapper records the assembly you declare and the hash-table configuration checksum. Verify that the reference assembly, patch level, contig naming, alternate sequences and decoys match the intended analysis. Provision disk space for the alignment and caller outputs. [DRAGEN 3.7 reference genome components](https://www.illumina.com/content/dam/illumina-support/help/Illumina_DRAGEN_Bio_IT_Platform_v3_7_1000000141465/Content/SW/Informatics/Dragen/RefGenCom_fDG.htm)

## Paired-end germline alignment and calling

Run each member separately with their own sample and read-group IDs. Each output path must be new. If your pipeline writes compressed gVCFs, use those actual output names in the joint command below.

```sh
export DRAGEN_EXECUTABLE=/opt/edico/bin/dragen
java -jar omicsmatic.jar dragen align-call-original \
  --sample Kid --read-group Kid.lane1 \
  --read1 /data/Kid_R1.fastq.gz --read2 /data/Kid_R2.fastq.gz \
  --reference /refs/GRCh38 --assembly GRCh38 --emit both --prefix Kid \
  --out /results/Kid --no-config --no-log
```

The default `--emit gvcf` outputs reference-confidence calls for joint genotyping. Use `--emit vcf` for variant calls or `--emit both` for both files. The wrapper requests a BAM for all three choices, checks the BAM sample IDs, counts mapped and total alignment records, and reads the requested call files through to the end. A valid variants-only VCF can contain zero records. The report warns when this happens. A gVCF must contain data. [DRAGEN 3.7 alignment output](https://support.illumina.com/content/dam/illumina-support/help/Illumina_DRAGEN_Bio_IT_Platform_v3_7_1000000141465/Content/SW/Informatics/Dragen/SoftwareCommLine_fDG.htm), [Illumina guidance on simultaneous VCF and gVCF output](https://knowledge.illumina.com/software/on-premises-software/software-on-premises-software-faq-list/000007869)

For multiple read groups, replace the three single-pair options with `--fastq-list /data/fastq_list.csv` and keep `--sample Kid`. Supply the original DRAGEN CSV with full paths to both mates. DRAGEN selects the requested sample from its `RGSM` column and retains the lane/read-group assignments. [Illumina FASTQ list guide](https://knowledge.illumina.com/software/dragen/software-dragen-faq-list/000006031)

```csv
RGID,RGSM,RGLB,Lane,Read1File,Read2File
Kid.1,Kid,lib1,1,/data/lane1_R1.fastq.gz,/data/lane1_R2.fastq.gz
Kid.2,Kid,lib1,2,/data/lane2_R1.fastq.gz,/data/lane2_R2.fastq.gz
```

## Joint genotyping and de novo annotations

Supply three single-sample gVCFs and a tab-separated six-column pedigree ending in `.ped`. All three gVCFs and the caller reference must use the same assembly. The sample IDs in the pedigree must match the gVCF sample columns. The father precedes the mother in each offspring's pedigree row. The sex codes are 1 for male, 2 for female and 0 for unknown. [DRAGEN 3.7 pedigree mode](https://support.illumina.com/content/dam/illumina-support/help/Illumina_DRAGEN_Bio_IT_Platform_v3_7_1000000141465/Content/SW/Informatics/Dragen/PedigreeMode_fDG.htm)

```text
Family1	Dad	0	0	1	1
Family1	Mom	0	0	2	1
Family1	Kid	Dad	Mom	2	2
```

```sh
java -jar omicsmatic.jar dragen joint-trio-original \
  --mother /results/Mom/results/Mom.hard-filtered.gvcf.gz \
  --father /results/Dad/results/Dad.hard-filtered.gvcf.gz \
  --child /results/Kid/results/Kid.hard-filtered.gvcf.gz \
  --pedigree /data/family.ped --reference /refs/GRCh38 --assembly GRCh38 \
  --prefix Family1 --out /results/Family1 --no-config --no-log
```

The wrapper checks each gVCF for a distinct sample and reference-confidence metadata, validates parents against the pedigree, and invokes joint genotyping with three `--variant` arguments and `--pedigree-file`. It verifies the resulting VCF contains the three expected samples and declares genotype fields `DN` and `DQ`. Use `dragen trio-candidates --help` to apply study-specific candidate review to an existing DRAGEN VCF. Use `dragen released-variants --help` to read the published supplemental tables. [Trio candidate filters](TRIO.md), [published study comparisons](PAPERS.md), [DRAGEN 3.7 de novo options](https://www.illumina.com/content/dam/illumina-support/help/Illumina_DRAGEN_Bio_IT_Platform_v3_7_1000000141465/Content/SW/Informatics/Dragen/DeNovo_SmallVariant_Options_fDG.htm)

## Status and recovery

| Exit | Meaning | What to do |
| --- | --- | --- |
| 0 | Requested files passed format, sample and record checks. | See `results/` and `manifest.yaml`. Review `WARNINGS.md` if present, including any empty variants-only VCF or BAM with zero mapped reads. |
| 3 | A required file, matching executable, license or compatible processor is unavailable. | Read `WARNINGS.md`, supply the indicated requirement and retry using a new output path. |
| 2 | The request was invalid, DRAGEN failed, the job timed out, or the products failed verification. | Review the error and, when present, `original.log`, `version.log`, `WARNINGS.md` and `incomplete-results/`. Fix the cause before retrying. |

The default runtime version is `3.7.5`. For a deliberately different installed version, specify `--require-version MAJOR.MINOR.PATCH`. This changes the version check while retaining the documented 3.7 command arguments. Use `--timeout-seconds` when a run needs more than the default 86,400 seconds. The manifest records the version banner, executed arguments, input provenance and output checksums. Keep manifests and outputs in the project's authorized storage because they may contain family IDs and paths.

The open-source `dragen dragmap-index` and `dragen dragmap-align` commands cover reference construction and DNA read alignment with DRAGMAP. The vendor's gVCF and pedigree callers require the licensed runtime described above. [DRAGMAP commands and validation](ORIGINAL.md)
