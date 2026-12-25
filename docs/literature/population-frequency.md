# Population allele frequencies and pre-imputation QC

For sample-size matching with published PGR and gnomAD gene counts, see [carrier discovery curves](homlof-discovery.md).

Use `study-stats population-frequency` with local human reference VCFs and a table of normalized allele keys. This is a native Java operation. It takes no credentials, performs no network requests and requires no PLINK, tabix executable or R installation. Use one reference build and record every panel release.

**Read `analysis-status.json` and any `WARNINGS.md` before using results.** Exit 3 means a missing file. Restore the named workbook, panel, index or query and use a new output directory. If access or installation is prohibited, skip the affected analysis. Exit 2 means failure. Correct inconsistent columns, INFO declarations, build mismatches or duplicate alleles and retry. Both paths withhold partial tables. Exit 0 may still have unresolved sites. An absent allele, a filtered site and an observed allele count of zero have different meanings.

## Match local reference alleles

```sh
java -jar omicsmatic.jar study-stats population-frequency --profile annotate --build GRCh37 --input variants.tsv --panels panels.tsv --out lookup
```

A minimal `variants.tsv` is shown below. Query order is preserved. To request several ALT alleles at the same position, give each its own row. The optional `genome_build` column must agree with the command.

```text
variant_id
22:22200368:A:T
```

Use this tab-separated `panels.tsv` with the original gnomAD genomes 2.1.1 chromosome 22 region described under verification. Replace the paths with your files. Relative paths resolve from the panel table. A dot in `index` requests sequential reading. Supply the matching TBI path for indexed BGZF input.

```text
population	source	release	genome_build	vcf	index	ac	an	af
ALL	gnomAD_genomes	2.1.1	GRCh37	regional.vcf	.	AC	AN	AF
NFE	gnomAD_genomes	2.1.1	GRCh37	regional.vcf	.	AC_nfe	AN_nfe	AF_nfe
```

For the first row in this example, the ALL result is AC 17, AN 31,414 and reported ALT frequency 0.000541160. Use the header from your release to select population fields. Check whether the release includes the population, sequencing mode and quality stratum you need. The [gnomAD release notes](https://gnomad.broadinstitute.org/news/2018-10-gnomad-v2-1/) and [1000 Genomes field descriptions](https://internationalgenome.org/category/data-access/) explain the sources. A population-specific AF field should never be paired with unrelated global counts.

* Use one row per population per run. Repeated VCF paths share a scan. Use separate runs for separate chromosome files. Choose `GRCh37` or `GRCh38`. Prefix `chr` is optional for chromosomes 1–22, X, Y and MT. Match exact one-based POS, REF and ALT with uppercase A, C, G and T. Harmonize genome builds, strand, indel placement and allele representation beforehand. The command never swaps alleles, complements a strand, substitutes an rsID match or lifts coordinates.
* Plain, gzip and BGZF VCF 4.x are supported. Use standard [VCF INFO declarations](https://samtools.github.io/hts-specs/VCFv4.3.pdf) with ID, Number and Type. Counts require Integer and frequencies require Float. Number=A selects the matched ALT element. Number=1 is valid for AN or for single-ALT records. Duplicate exact matches fail. Tabix also returns overlapping records, so the reader checks start position and alleles again.
* Supply AC and AN together, AF alone, or all three tags. Write `.` for each unused tag. A named AF is authoritative and is preserved separately from the counts. To calculate frequency from counts, set `af` to `.`. A configured field that is missing makes that result unavailable for screening. Confirm that tags reflect the same population and estimator before using counts and reported frequencies together.
* `frequencies.tsv` records each query by population, source, release, filter, tags and status. Only `OK` rows have passed the source filter and supplied the requested values. Check `NOT_FOUND`, `ALLELE_MISMATCH`, `FILTERED`, `FILTER_UNKNOWN`, `ZERO_AN`, `MISSING_COUNTS` and `MISSING_FREQUENCY` explicitly. Its first six columns match the study rare-variant external count input. That workflow requires AC, AN and a prespecified minimum AN. AF-only rows cannot supply counts.
* The manifest records the query, panel specification and sequential VCF hashes. For indexed access it records the TBI hash, VCF size and modification time, and a digest of the header and retrieved sites through INFO. This digest covers the queried region only. Verify and retain the original source generation, full checksum and matching index independently.

### Screen annotated alleles

Add `--max-af 0.01 --relation lt` for strict ALT frequency below 1% or `--relation le` to include equality. Both flags are required together. Integer count ratios are compared before rounding. All selected populations must pass. One known failure produces `EXCLUDE` even with incomplete checks. Missing data alone produce `UNRESOLVED`. Inspect both reason columns in `screening.tsv`.

| Source | What the frequency check covers | Limits |
| --- | --- | --- |
| [R006, supplement pp. 9–11](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf) | The somatic SNV comparison uses a maximum population frequency below 0.0001. Choose the intended maximum field and `lt`. | The targeted panel has separate curation rules. See [MuTect notes](mutect.md). |
| [R047, supplementary methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC12443626.1/41586_2025_9272_MOESM1_ESM.docx) | The pLoF comparison requires gnomAD AF below 1%. Use `lt` after confirming the source. | The ancestry classifier is separate. VEP, LOFTEE, quality and targeted-region criteria still apply. |
| [R044](https://pmc.ncbi.nlm.nih.gov/articles/PMC13489957/) | The external frequency condition allows equality at 1%. Use `le` on the specified gnomAD 4.1.0 group maximum. | A maximum over arbitrary ancestry tags can differ. PGR platform checks and subsampling remain separate. |

## Reproduce the R048 frequency and summary checks

```sh
java -jar omicsmatic.jar study-stats population-frequency --profile r048 --build GRCh37 --input study.tsv --panels references.tsv --out qc
```

The [shaPRS paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/) describes pre-imputation QC in its IBD training data. Use the actual build and three panel names exactly. Map `NFE` to gnomAD non-Finnish Europeans, `TOPMED` to TOPMed global and `EUR` to 1000 Genomes Europeans. The command cannot infer the identities of user-selected fields. Confirm ancestry, releases and cohort overlap. Supply one biallelic autosomal SNP per row. The following is a synthetic input row.

```text
variant_id	study_af	call_rate	diff_p	hwe_control_p	hwe_case_p
1:100:A:T	0.2	0.99	0.08	0.9	0.01
```

The input is an ALT frequency, a call fraction, a differential missingness P value and separate HWE P values for controls and cases. Use `NA` or `.` for unknowns. Supply the original test summaries. Use the reported study rule before downstream imputation or PRS model fitting.

1. Exclude monomorphic variants. Require call rate ≥ 0.98 when study MAF < 0.01, otherwise ≥ 0.95.
2. Require differential missingness P ≥ 10⁻⁴, control HWE P ≥ 10⁻⁵ and case HWE P ≥ 10⁻¹².
3. Exclude A/T and C/G SNPs in either orientation if 1000 Genomes EUR MAF ≥ 0.45. EUR is only needed for this check.
4. For study MAF p and reference MAF q compute (p − q)² / ((p + q)(2 − p − q)). Exclude values strictly above 0.025 against NFE or 0.125 against TOPMed. A zero denominator is unresolved. Multiallelic reference matches cannot establish a biallelic MAF. The ratio columns in `screening.tsv` use decimal output, with comparisons made by exact cross multiplication.

## Audit R037 from the original workbook

```sh
java -jar omicsmatic.jar study-stats population-frequency --profile r037 --input 41586_2025_9350_MOESM3_ESM.xlsx --out r037
```

Use the [original supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/41586_2025_9350_MOESM3_ESM.xlsx) unchanged. The reader verifies its SHA-256, sheet layout and 95 data rows. [R037](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) describes frequencies in AFR, AMR, SAS and NFE. The workbook supplies effect allele labels, which do not establish genomic REF and ALT. This profile needs no VCF.

`published.tsv` preserves stored numeric tokens and three-decimal display values. At display precision, 92 rows were assessable, 30 had MAF < 0.05 across all four groups and 33 had NFE MAF < 0.01. The three unresolved rows are 52, 67 and 82. A displayed zero on 26 NFE rows cannot establish population absence. Read `summary.tsv` for the descriptive comparison. These thresholds do not select discovery associations.

## Verify locally

Use the unmodified R037 workbook above and the [public gnomAD 2.1.1 genomes release](https://gnomad.broadinstitute.org/news/2018-10-gnomad-v2-1/). The GRCh37 chromosome 22 VCF below is GCS generation `1597936820018195` with index generation `1597936819826476`. The required regional response is 18,910,537 bytes. With tabix 1.19, save the header and records with LF endings. Confirm SHA-256 `27424014a3b9e133d429cfd7d5552813882eabcdf1b9c3c1359db0fa4fa56c2f`.

```sh
tabix -h https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/vcf/genomes/gnomad.genomes.r2.1.1.sites.22.vcf.bgz 22:22200345-22212700 > regional.vcf
python -B tools/literature/check_population_frequency.py --java JAVA_EXE --jar JAR --workbook 41586_2025_9350_MOESM3_ESM.xlsx --sites regional.vcf --work NEW --out NEW.json
```

The [verification report](population-frequency/CHECKS.json) records 6,420 lookups on 1,284 public sites, the workbook audit and 4,608 synthetic R048 comparisons with exact rational arithmetic. The public VCF test uses global, AFR, AMR, EAS and NFE tags available in that release. The separate R037 workbook uses SAS. No original IBD participant-level analysis was run.
