# VarDictJava variant calling

OmicsMatic runs VarDictJava 1.8.3 on coordinate-sorted BAM files. It passes the calls through the release’s original R significance test and Perl VCF converter. The authors of P036 pinned this version in their published human somatic mutation workflow. P056 and P165 used VarDict in mouse Ampliconseq analyses. [VarDictJava release](https://github.com/AstraZeneca-NGS/VarDictJava/tree/v1.8.3) · [P036 workflow](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/duplex_nf/DuplexPipe/modules/vardict.nf)

## Calling variants

```sh
java -jar "$JAR" vardict call --mode paired \
  --bam tumor.bam --sample tumor --normal-bam normal.bam --normal-sample normal \
  --reference hg19.fa --bed targets.bed --runtime "$VARDICT_HOME" --out paired-calls
```

Supply the uncompressed reference FASTA and its adjacent `.fai`, and each BAM with its adjacent `.bai` or `.bam.bai`. Target contig names and lengths must agree with the BAM dictionaries and reference. Choose a new output directory. The runtime root contains the release’s `bin/` and `lib/` directories. The caller also needs Java, Rscript and Perl. [Installation and runtime checks](RUNTIME.md)

| Mode | Samples | Target intervals |
| --- | --- | --- |
| `single` | One BAM | Four-column BED with chromosome, start, end and target name |
| `paired` | Tumor BAM first, matched normal second | Same four-column format |
| `amplicon` | One BAM | Eight-column BED with the output interval start and end in columns 7 and 8 |

BED intervals use zero-based starts and exclusive ends. The standard profile defaults to one thread and a minimum allele fraction of 0.01. In single-sample mode, `--profile p036` applies the patient study’s exact caller and converter settings, including their separate allele-fraction thresholds. The authors used GRCh38 and their own target intervals. Matching patient calls requires the original sequencing inputs and preprocessing.

`results/variants.vcf` retains the original alleles, read counts, filter labels and sample order. Inspect the `FILTER` column before counting passing calls. In P036, the converter can also emit reference observations. The converter bundled in the verified 1.8.3 distribution labels its output `##source=VarDict_v1.8.2`. The command preserves that header and records the release and file digests in the run records.

## Native P036 site QC

```sh
java -jar "$JAR" vardict p036-site-qc --table combined-pre-qc.tsv.gz --out p036-site-qc
```

Supply the combined cohort table before filtering, with the author-derived columns `CHROM`, `POS`, `ID`, `TYPE`, `NM`, `FRACTION_N`, `CLASS_COVERAGE`, `DEPTH` and `MSI`, plus `SAMPLE`, `PATIENT`, `MUT_ID`, `VAF`, `REF_COUNTS` and `VAR_COUNTS`. Use stable chromosome names and positive one-based integer positions. Use the authors’ per-allele ID and retain repeated observations across samples. Splitting the input by sample can change both group means and coordinate masks. The source table is already annotated with pileup and coverage information. [Original VCF preparation](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/preprocessing/parse_raw_calling.py) · [Original cohort QC](https://github.com/oriolpich/normal_tissues_nature_2025/blob/e7bbb9e48c41ddec2a87db557f1d937bfd6d5042/src/preprocessing/qc_mutations.py)

1. Exclude rows with missing depth or `LOW` coverage. For the remaining rows accept `NM ≤ 5` and `FRACTION_N < 0.05`, or any non-SNV with `FRACTION_N < 0.1`.
2. Apply the authors’ patient/sample somatic eligibility rules. The helper identifies homozygous and heterozygous variants from normal samples, removes the 14 named samples, drops every occurrence of a `MUT_ID` with VAF above 0.15 among the remaining samples, and retains eligible somatic rows with VAF at most 0.01. Require `REF_COUNTS + VAR_COUNTS > 10000` for the mask population. `--min-cov` overrides this read-count cutoff.
3. Flag a coordinate when an eligible `INDEL` has `MSI > 5`. Independently, average nonmissing `NM` values across eligible occurrences of each `ID` and flag its observed coordinates when the mean exceeds 4. `--high-msi` and `--mean-nm` override these defaults.
4. Apply each coordinate flag to every eligible row at that chromosome and position, including other alleles and samples.

`results/sites.tsv` lists each flagged coordinate once with its two reasons. `results/rows.tsv` preserves input order and gives both initial and pre-mask eligibility, the group mean, both site flags and the decision for these rules. `passes_selected_rules` covers these steps. The authors also filtered using recurrent artifacts, site panels, read-position bias and other annotations. Their relaxed signature branch has a different exclusion list. The published final mutation workbook lacks the pre-QC columns and excluded rows needed to repeat the strict cohort analysis.

## Qualification on public and constructed inputs

The packaged caller and the original 1.8.3 release produced identical VCF files in single-sample, paired, amplicon and P036-profile runs on the public Colo829 fixtures. The comparison also covers the intermediate caller and Fisher-test outputs. [Caller comparison](ORIGINAL-COMPARISON.json)

The Java cohort filters and the original Python agreed on every row decision, site flag and group mean across five controls. Of 18,045 constructed rows, 17,061 met the default criteria for calculating site masks. Of 45 supported passing calls in the public P036-profile fixture, 25 passed initial QC and zero met the somatic and depth criteria together. A separately labelled constructed count and allele-fraction overlay exercised the mask calculation on those 25 rows. [Site-QC comparison](SITE-QC-COMPARISON.json) · [Study inputs and availability](STUDIES.md)

## Warnings and recovery

- **SKIP3** means an input, index or runtime is unavailable. Open `WARNINGS.md`, restore the named file or install the pinned runtime, and retry with a new output directory. The Java site-QC operation requires only the annotated input and the OmicsMatic JAR.
- **FAIL2** means the operation could not produce a verified result. Check the failing stage’s log, sample order, interval format, input consistency and output path. A completed VCF can contain zero calls for adequately specified targets with no qualifying observations.
- **Historical replay needs additional data.** P036 patient reads are controlled through EGA. Public human cell-line inputs exercise the caller, filters and profile. They have a different sample source and reference build from P036. [EGA study dataset](https://ega-archive.org/datasets/EGAD00001015726)
