# Genotype phasing and imputation

Choose the operation that matches the data you have. The commands below use `omicsmatic.jar` for the executable JAR and a fresh directory for each `--out`. Each tool also supports `--help`. For BGEN variant indexing and extraction, see [bgenix](bgenix.md).

| Input or task | Command |
| --- | --- |
| Prepare a service request from one or more chromosome VCFs | `michigan-imputation prepare` or `topmed-imputation prepare` |
| Import results from an existing service job | `fetch-original` for the corresponding service |
| Filter imputed samples or sites, or evaluate dosage accuracy | `michigan-imputation result-qc`, `filter-ukb-array`, `topmed-imputation audit` or `concordance` |
| Combine cohorts, phase local genotypes or compare phase to truth | `shapeit4 joint-input`, `phase-original` or `evaluate` |
| Impute a phased target, derive parental dosages or summarize published INFO values | `impute5 impute-original`, `parental-dosage` or `panel-summary` |

## Michigan and TOPMed servers

Use `prepare` to validate local inputs and record the service parameters offline. Supply a chromosome-specific BGZF VCF. For multiple chromosomes, replace `--vcf` with `--files` and a text file containing one file path per line. Use the genome build of the submitted genotypes.

```sh
java -jar omicsmatic.jar michigan-imputation prepare --vcf chr22.vcf.gz --panel hrc-r1.1 --build hg19 --population eur --out michigan-request
java -jar omicsmatic.jar topmed-imputation prepare --vcf chr22.vcf.gz --panel topmed-r3 --build hg38 --population all --out topmed-request
```

**Live submissions transfer genotypes.** For an authorized Michigan submission, select `submit-original` and supply `--send true`. On TOPMed, selecting `submit-original` starts the live path directly. Supply the account holder’s own token through the environment (`MIS_TOKEN` or `TIS_TOKEN`), or pass its environment-variable name with `--token-env`. After an interrupted submission, check the service dashboard for the recorded job name before retrying.

For a historical analysis, use the original job metadata and result file. Supply the exact result name reported by the job and, when available, its independently recorded SHA-256. Michigan also supports `--expected-application` to verify the archived application label. To retrieve a result through the service, use the same job ID and filename with account authorization. The current TOPMed submission interface supports `topmed-r3`. Historical release 2 and HRC jobs can be audited from matching archives.

```sh
java -jar omicsmatic.jar michigan-imputation fetch-original --job-id JOB_ID --file chr22.zip --metadata job.json --result-file chr22.zip --out michigan-import
java -jar omicsmatic.jar topmed-imputation fetch-original --job-id JOB_ID --file chr22.zip --metadata job.json --result-file chr22.zip --out topmed-import
```

### Chromosome X before and after phasing

For a GRCh37 chromosome X VCF, split the pseudoautosomal (PAR) and non-PAR records into separate inputs. After either portion is processed, join compatible files in coordinate order.

```sh
java -jar omicsmatic.jar michigan-imputation split-x --vcf X.vcf.gz --build hg19 --out split-X
java -jar omicsmatic.jar michigan-imputation join-x --par split-X/par.vcf --nonpar split-X/nonpar.vcf --build hg19 --out joined-X
```

The one-based inclusive intervals are 60,001–2,699,520 (PAR1) and 154,931,044–155,260,560 (PAR2). The other GRCh37 X positions go to `nonpar.vcf`. The commands retain genotype fields and chromosome spelling. Both files supplied to `join-x` must have identical VCF headers and sample order. Check `summary.tsv` for the record count in each interval and `joined.vcf` for the reconstructed order. This operation accepts hg19 coordinates.

### Quality control and dosage concordance

```sh
java -jar omicsmatic.jar michigan-imputation result-qc --input chr22.info.gz --cohort spark --out michigan-qc
java -jar omicsmatic.jar michigan-imputation filter-ukb-array --vcf imputed.vcf.gz --mac-source gt --samples analysis-samples.txt --quality-field R2 --out ukb-filter
java -jar omicsmatic.jar topmed-imputation audit --vcf imputed.vcf.gz --maf-source dosage --out topmed-audit
java -jar omicsmatic.jar topmed-imputation concordance --vcf imputed.vcf.gz --truth observed.vcf.gz --out dosage-check
```

Michigan `result-qc` accepts a Minimac INFO table or a biallelic VCF. Choose the study rule explicitly. For example, `spark` uses MAF > 0.001 and R² > 0.6. `spark-script` uses 0.005 < ALT frequency < 0.995 and R² > 0.6. The other choices are `alspac`, `mcs` and `ibdverse`. MCS requires genotype missingness and can use a separate `--missingness` table. Read `sites.tsv` for individual decisions and `summary.tsv` for totals. The UK Biobank array filter subsets samples first, then requires minor allele count > 5 and the selected quality field > 0.3. Choose `--mac-source gt` for observed allele counts or `ds` for dosage sums.

TOPMed `audit` reports dosage and genotype missingness, reported R² and population-frequency filters. Choose `dosage`, `gt`, `info` or `info-af` according to the source of MAF. Review `variants.tsv`, `samples.tsv` and `excluded.tsv`. The separate `concordance` operation compares measured dosages against observations with matching samples and allele keys. Read `variants.tsv` for measured r² and RMSE and `unmatched.tsv` for unmatched sites.

P168 used dosage hard calls after site filtering. Supply a prefiltered autosomal biallelic DS VCF to `topmed-imputation hardcall-p168 --vcf prefiltered.vcf.gz --out p168-calls`. The inclusive dosage intervals [0, 0.1], [0.9, 1.1] and [1.9, 2] generate GT 0/0, 0/1 and 1/1. Other valid dosages generate missing GT. The command retains samples with at most 10% missing calls and writes their GTs to `hardcalls.vcf`. Read `samples.tsv` for each denominator and decision. Site and ancestry filters are separate steps in the study.

## SHAPEIT4

```sh
java -jar omicsmatic.jar shapeit4 joint-input --cohorts cohorts.tsv --region 22:20000000-21000000 --build GRCh38 --sites intersection --out joint
java -jar omicsmatic.jar shapeit4 phase-original --input joint/joint.vcf.gz --region 22:20000000-21000000 --map chr22.map.gz --expected-version 4.2.2 --executable /opt/shapeit4/bin/shapeit4 --out phased
java -jar omicsmatic.jar shapeit4 evaluate --estimated phased/phased.vcf.gz --truth phased-truth.vcf.gz --out phase-check
```

In `cohorts.tsv`, supply the columns `cohort` and `vcf`, sorted inputs from one assembly, and disjoint sample IDs. `intersection` keeps shared ordered biallelic sites. `union` retains a site absent from a cohort with missing genotypes for that cohort. The result includes the indexed `joint.vcf.gz`, cohort membership and per-site decisions.

`phase-original` invokes a local SHAPEIT4 executable. Match the genetic map, chromosome naming, build and reference/scaffold inputs to the target. For BCF or CSI inspection, provide a working `bcftools` on PATH or via `--bcftools`. Versions 4.1.2 and 4.1.3 share an upstream banner. Use a verified exact executable. For an unresolved 4.1.x build, select `4.1.x` and specify `--executable-sha256`. The output includes `phased.vcf.gz` and `original.log`. For local evaluation, supply estimated and truth VCFs with named samples in common. Inspect `blocks.tsv` and `switches.tsv` for successive concordant phased heterozygotes within phase blocks. Haploid genotypes are excluded from this comparison.

## IMPUTE5

```sh
java -jar omicsmatic.jar impute5 impute-original --reference chr22-reference.vcf.gz --target phased-target.vcf.gz --region 22:20000000-21000000 --buffer-region 22:19500000-21500000 --expected-version 1.2.1 --executable /opt/impute5/bin/impute5 --out-ap-field true --out-gp-field true --out imputation
java -jar omicsmatic.jar impute5 parental-dosage --vcf imputation/imputed.vcf.gz --assignments parental-assignments.tsv --filter paper --out parental
java -jar omicsmatic.jar impute5 panel-summary --input published-panel-statistics.tsv.gz --info-cutoff 0.8 --out panel-summary
```

Supply an independently authorized local IMPUTE5 1.1.4, 1.1.5, 1.2.0 or 1.2.1. Match the indexed reference format to the selected release. Keep the `.bin` and `.fam` companions beside any XCF `.bcf`. Give a prephased target with matching reference alleles and one-based inclusive regions. Use an enclosing input buffer for a chunk, or pass a bare chromosome and omit `--buffer-region` for an upstream whole-chromosome run. Inspect `imputed.vcf.gz` and `original.log`.

`parental-dosage` requires phased biallelic GT and paired haplotype ALT probabilities in FORMAT/AP. Provide `sample` and `assignment_probability` columns, or the upstream target-first table. The first haplotype must be the predicted maternal haplotype. Choose `paper`, `tutorial` or `prefiltered` to match the supplied variants. Outputs include maternal, paternal and heterozygote differential BGZF VCFs.

`panel-summary` reads the literal columns `Panel`, `Phenotype`, `CHROM`, `GENPOS`, `ALLELE0`, `ALLELE1`, `A1FREQ` and `INFO` from one build. It counts observations and distinct ordered allele keys overall and by panel or phenotype. It records values equal to the cutoff separately. Repeated observations retain their weight in the medians.

## When an analysis is skipped or fails

**SKIP3 (exit 3)** means a required input, runtime, authorized service resource or historical release is unavailable for that operation. Read the reason and the suggested remediation in `WARNINGS.md` and `analysis-status.json` when present. Supply the requested compatible runtime or local archive, install it where permitted, then rerun into a fresh directory.

**FAIL2 (exit 2)** reports invalid options, malformed inputs, a failed upstream process or an unverifiable result. Read the diagnostic and, for local executable runs, `original.log` when available. Correct the reported issue before retrying. Preserve any server job ID returned by a real submission.
