# PLINK 2 association, clumping and LD with imputed genotypes

**Run dosage regression in Java.** Select [the native dosage GLM](plink-dosage-native.md) for VCF DS, GP or layout-2 BGEN. Effects count ALT. Review Firth convergence and the variant ledger. The remaining instructions describe the original engine and other dosage operations.

**Combine scores by participant.** The [PLINK 2 and Java score workflow](plink-score.md) applies PRS-CS weights, checks the scored alleles and sums the chromosome reports. Require all 22 autosomes for genome-wide scores. For P088, remove the effects of ten ancestry PCs before standardization.

Use `plink-tools --task dosage` to run the [PLINK 2 regression](https://www.cog-genomics.org/plink/2.0/assoc), [clumping](https://www.cog-genomics.org/plink/2.0/postproc#clump) or [LD](https://www.cog-genomics.org/plink/2.0/ld) operation. An independent Java operation screens submitted summary statistics. The [16 catalog records from 15 papers](plink-dosage-papers.tsv) identify which input and model choices still need checking.

**Do not interpret an unfinished fit as an association.** Inspect `STATUS`, `WARNINGS.md`, the raw PLINK report and the sample ledger before using estimates. Keep only successful, harmonized rows for the intended cohort and stratum. Protect the output directory as study data. It can contain participant identifiers, coded phenotypes, covariates and local paths.

## Screen one cohort or stratum in Java

```text
java -jar omicsmatic.jar plink-tools --task dosage --operation cohort-qc --summary summary.tsv --cases 100 --controls 400 --out screened --no-log --no-config
```

Supply a tab-separated table with unique IDs and fields `ID BETA SE P MAF INFO`. Extra columns, including allele labels, are preserved. Use the log odds coefficient for a binary trait. Supply the case and control counts for this cohort and stratum. The example counts are illustrative. Do not combine counts across strata.

The screen implements [P107's reported criteria](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649558/). It requires complete statistics, |BETA| ≤ 5, INFO ≥ 0.3 and 2 × min(cases, controls) × MAF × INFO > 5. A value of exactly five fails the last rule. Decimal comparisons retain the specified boundaries. `NA` or `.` marks an unavailable number. Invalid domains, including nonpositive standard errors, fail the file.

Read `qualified.tsv` for retained rows and `cohort-qc.tsv` for the effective count and exclusion reasons. This calculation uses the two supplied counts throughout. The article does not specify how every cohort handled marker-specific missing calls. The test is separate from PLINK's minor allele count filter.

## Set up the original operations

The three operations below use the repository's [runtime lock](../../tools/literature/plink-runtime-lock.json) for PLINK v2.0.0-b.1.2 dated 24 October 2026 on Windows x86-64. In an environment that permits installation and downloading, run the following command with a fresh private directory. The Java screen above requires no PLINK installation.

```text
python tools/literature/install_plink.py --home PRIVATE_HOME --allow-install --allow-download
```

Pass the sealed directory with `--home` or set `JLINALG_PLINK_HOME`. Installation is separate from analysis. The runtime identity, command arguments and input hashes are checked. Each operation takes a new output directory and one prepared, biallelic, uniquely named autosomal panel.

| Input | Required choices |
| --- | --- |
| `--pfile PREFIX` | Supply PGEN, plain PVAR and PSAM. Check dosage retention. A PGEN fileset can contain hard calls only. |
| `--vcf FILE --dosage DS` | Require a declared DS field on autosomal records. PLINK can fall back to a hard call when a dosage is missing. Inspect the warning and import log. |
| `--vcf FILE --dosage GP` | Use PLINK's explicit GP-force import, even when DS is present. Verify that genotype probabilities are the intended input. |
| `--bgen FILE --ref-mode ref-first` | Choose ref-first or ref-last to match the data. Supply `--sample FILE` for a separate Oxford sample file. Check the post-import identifiers and allele order. |

Restrict large panels to the intended loci before export. The Java reader retains marker metadata in memory. The PLINK defaults here are one thread, 768 MiB and a 3,600-second timeout per invocation. Adjust `--threads`, `--memory-mib` and `--timeout-seconds` as needed. Imported panel copies are temporary. Preserve the original files for reruns.

## Run an additive model

For binary models with shared cases or controls, [define separate comparisons](plink-contrasts.md) with `--contrasts` and check the reported overlap before using the estimates.

```text
java -jar omicsmatic.jar plink-tools --task dosage --operation glm --home PRIVATE_HOME --pfile panel --cohort cohort.tsv --model firth-fallback --binary-coding 0/1 --covariates age,sex --profile p107 --out fit --no-log --no-config
```

Use a tab-separated cohort table with `FID`, `IID`, `TRAIT` and the named numeric covariates. A leading # on FID is accepted. Use FID 0 when PSAM lists IID alone. The adapter joins to the genotype order, records excluded and incomplete samples in `sample-ledger.tsv` and compares the actual PLINK phenotype ID list to the included set. Missing numeric values use `NA` or `.`. Declare binary coding as `0/1` or `1/2`. The standard profile supports `linear` with `--binary-coding none`, and `logistic`, `firth` or `firth-fallback` for binary traits. Supply `--covariates none` only for an intentionally unadjusted standard model.

The optional P107 profile follows the [authors' regression script](https://github.com/JesperQT/APOEstratGWAS/blob/1f733e5efbe8a31fa6b86e085c24989fe839775f/1_GWAS_ANALYSIS#L6-L8). It requires covariates, logistic regression with Firth fallback, numeric INFO/R2, R2 ≥ 0.3, MAC ≥ 1 and extended allele counts and frequencies. The example covariates illustrate the interface. Select the actual PCs, center, technical factors and other covariates required for each cohort. The profile neither derives strata nor applies the other cohorts' SNPTEST or REGENIE models.

`results.tsv` records A1, its frequency, the number of observed samples, coefficient, standard error, p-value, Firth flag and status. For binary fits the coefficient is the natural log of the printed odds ratio, with the original log-scale standard error. Retain the raw `result.TRAIT.glm.*` file for original precision and counts. A PLINK error leaves BETA, SE and P unavailable in the normalized row, even if PLINK printed provisional numbers. A successful Firth estimate and a failed Firth attempt can both have a Y flag.

To use the cohort screen, harmonize the successful estimates first and supply the intended MAF and INFO columns by exact ID and allele. A1 frequency can exceed one half. The screen does not assume that A1 is the minor allele or that every quality field has identical semantics.

## Clump supplied association statistics

```text
java -jar omicsmatic.jar plink-tools --task dosage --operation clump --home PRIVATE_HOME --vcf panel.vcf --dosage DS --association locus.tsv --profile p107 --ld-mode unphased --out signals --no-log --no-config
```

The association table requires `ID`, `A1`, `P` and, for P107, the LD panel's `INFO`. Use one row per ID with an allele matching the selected panel. The P107 profile checks P < 2.5 × 10⁻⁸ and INFO > 0.8 before submission. It uses a 500 kb radius, r² threshold 0.01 and secondary threshold 1 for the submitted significant candidates. Inspect `candidate-audit.tsv`, `candidates.tsv` and the original `result.clumps`. Supply each already-defined locus and stratum separately. Regional boundaries, overlap resolution, historical PLINK build and phase options are not fully specified by the paper.

Choose `--ld-mode unphased` for dosage-vector LD or `--ld-mode haplotype` for PLINK's haplotype-based estimate. Omitting the P107 profile selects the standard mode, with configurable `--clump-p1`, `--clump-p2`, `--clump-r2` and `--clump-kb`. Those defaults are 0.0001, 0.01, 0.5 and 250.

## Export signed or squared LD

Matrices default to `--ld-mode unphased`. Add `--ld-mode haplotype` to request PLINK 2's phased statistic and read `panel.phased.vcor1.bin` or `panel.phased.vcor2.bin`. For the native estimator, phase restrictions, tie report and known missing-data difference see the [LD guide](plink-dosage-ld.md).

```text
java -jar omicsmatic.jar plink-tools --task dosage --operation ld --home PRIVATE_HOME --vcf panel.vcf --dosage DS --stat r --allele-order ref --out matrix --no-log --no-config
```

The binary matrix is row-major little-endian float64. Read `panel.unphased.vcor1.bin` for signed r or select `--stat r2` for `panel.unphased.vcor2.bin`. The corresponding `.bin.vars` file records the variant order, checked against PVAR and exported in `markers.tsv`. Signed r counts REF by default in this command. For `--allele-order major`, verify panel-specific major alleles using `panel.acount`. Review `panel.vmiss` for dosage and hard-call missingness. PLINK LD uses founders. Matrix space scales as 8 × markers² bytes.

Use the [native PLINK 1.9 hard-call command](plink-ld.md) when the intended input is a BED panel. R035 names PLINK 1.9 and imputed genotypes. This does not determine whether it retained dosages. R010 and P136 used LDstore for separate matrix analyses.

## Warnings and recovery

- **SKIP3** indicates an unavailable input or unavailable or changed runtime. Restore the named file or install the locked tools in a permitted environment. Retry in a new directory.
- **FAIL2** indicates a failed import, fit, option, report check or invalid table. Inspect the error and any retained logs, correct the cause and retry. Failed attempts preserve diagnostic logs and publish no result table.
- **Completed with warnings** can mean excluded samples, unavailable estimates, undefined matrix cells or an empty candidate set. Read the warning before interpreting any result. Empty clumps do not demonstrate absence of association.

## Validation

The [reproducibility scripts](../../tools/literature/plink_dosage) use Python 3.11 or later with the standard library. For each script supply a new report path. The last command uses the [published imputed VCF](https://github.com/yelabucsf/demuxlet_paper_code/tree/ec493d3a4fdb78a1141588c196358dfab1030935/fig2) identified by its digest in the [reference record](popscle/REFERENCE-GCS.json).

```text
python tools/literature/plink_dosage/check_glm.py --java JAVA --jar JAR --home PRIVATE_HOME --repo . --report glm.json
python tools/literature/plink_dosage/check_clump.py --java JAVA --jar JAR --home PRIVATE_HOME --repo . --report clump.json
python tools/literature/plink_dosage/check_ld.py --java JAVA --jar JAR --home PRIVATE_HOME --repo . --report ld.json
python tools/literature/plink_dosage/check_panel.py --java JAVA --jar JAR --home PRIVATE_HOME --vcf author.vcf.gz --report panel.json
```

- The synthetic cohort retained 148 of 150 samples. Both raw GLM reports matched the direct PLINK runs byte for byte. Of 17 binary and 20 linear rows, 35 estimates were reportable. A separated predictor produced an unfinished Firth fit with a provisional odds ratio. A constant linear predictor also failed. Both estimates were masked. A separate rare variant produced a successful fallback.
- The candidate check retained 295 of 300 synthetic markers. Unphased LD produced 12 clumps and haplotype LD produced eight. Both matched the corresponding upstream reports byte for byte. Choice of LD mode affected the result.
- Seven synthetic matrices matched direct results in all 1,270,768 cells. A separate integer calculation verified 270,768 cells from DS, including missingness and allele orientation.
- On the first 1,024 eligible chromosome 1 markers with globally unique IDs in the 32-sample public VCF, DS and GP imports each reproduced the corresponding direct PLINK matrix byte for byte. The independent DS calculation differed by at most 2.23 × 10⁻¹⁶. Changing from DS to hard calls changed the largest individual signed correlation by 0.86335. Using GP instead of DS changed it by up to 0.00307.

These tests validate the supplied-input operations. The original study cohorts, study-wide association results and clinical interpretations were outside this validation.
