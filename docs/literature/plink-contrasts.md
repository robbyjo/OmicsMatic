# Binary GWAS with overlapping cases or controls

Fit two to 64 separate additive models from one cohort table. Choose [native BED regression](plink-strata.md) to scan hard calls once in Java or [PLINK 2 dosage regression](plink-dosage.md) to fit one model per contrast on a common imported panel.

**Review `membership.tsv` and `overlap.tsv` before combining results.** Shared participants make estimates dependent. The workflow does not estimate cross-model covariance or perform a joint test. Do not pool overlapping estimates as independent studies.

## Define the comparisons

Use UTF-8 tab-separated text and one row per genotype sample, including people outside every comparison. Match FID and IID. Use `0` for an omitted PSAM family ID. Put `fid`, `iid`, then the contrast and covariate names in command order. Start each name with an ASCII letter and use letters, digits or underscores. Keep names distinct ignoring case and within 64 characters. The names `fid`, `iid`, `phenotype` and `NA` are reserved.

This excerpt shows membership only. The commands below also need ten numeric PC columns after `before9` and enough observations to fit the models.

```tsv
fid	iid	before11	after10	before9
F1	S1	1	.	1
F2	S2	1	.	.
F3	S3	.	1	.
F4	S4	0	0	0
F5	S5	0	.	NA
F6	S6	.	.	.
```

* With `--binary-coding 0/1`, controls are 0 and cases are 1. With `1/2`, controls are 1 and cases are 2. A person cannot be both a case and a control across comparisons.
* A dot means outside that comparison. `NA` denotes missing information. Use `--missing error` to stop on required missing values or `--missing exclude` to drop incomplete records from the affected model. A missing outcome in one contrast leaves valid outcomes in other contrasts intact.
* Prepare the case definitions, participant eligibility, genotype QC and covariates first. The program does not infer diagnoses from ages, ancestry from PCs or membership from the FAM phenotype.

## Run the comparisons

For autosomal BED, BIM and FAM files with prefix `study`, specify the actual genome build.

```sh
java -jar omicsmatic.jar plink-tools --task glm --engine native \
  --bfile study --cohort cohort.tsv --genome-build GRCh38 \
  --model logistic --binary-coding 0/1 --missing exclude \
  --contrasts before11,after10,before9 \
  --covariates pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --out bed-comparisons
```

Use `--contrasts` in place of `--stratify`. Native models also support `firth` and `firth-fallback`. Optional quadratic adjustment produces a second panel. Limits are 100,000 participants, 250,000 variants, 100 million genotype calls and two million attempted tests. Partition larger marker sets while preserving the full participant roster.

For imputed VCF dosages, supply the installed PLINK home. Use the standard binary GLM workflow. Linear, P107-specific and quadratic options do not apply here.

```sh
java -jar omicsmatic.jar plink-tools --task dosage --operation glm \
  --home PRIVATE_PLINK_HOME --vcf panel.vcf --dosage DS --cohort cohort.tsv \
  --model logistic --binary-coding 0/1 --missing exclude \
  --contrasts before11,after10,before9 \
  --covariates pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10 --out dosage-comparisons
```

## Check results and failures

1. Compare cases, controls, missing and outside counts in `membership.tsv` against the study design. For each panel, `overlap.tsv` counts shared eligible cases and controls by identity for each pair of comparisons. These counts precede marker-specific missingness.
2. Check `results.tsv` for marker-specific counts and effect orientation. The binary coefficient is a log odds ratio per copy of BIM A1 for BED or the tested ALT for dosage. The [PLINK 2 comparison](https://www.cog-genomics.org/plink/2.0/assoc) uses `omit-ref`. Review native `issues.tsv` or dosage error codes. Never interpret a withheld estimate as zero.
3. **Keep dosage output private.** Numbered contrast directories follow command order and include participant identifiers and original reports. Restrict access to the input table, logs and results.
4. **Exit 3 means skipped.** Restore missing inputs or install the pinned PLINK runtime where allowed and supply its home. Otherwise skip the dependent analysis. Native BED analysis requires no PLINK installation.
5. **Exit 2 means failed.** Follow the failure message and retained logs. Earlier warnings may mention tables that are withheld on failure. Reconcile identifiers and codes, check each comparison retains both classes and retry in a new directory.

## Study scope and verification

[R039, iPSYCH methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/#Sec28) used PLINK logistic regression with ten PCs in unrelated participants of European ancestry. The authors reported 9,500 cases diagnosed before 11, 9,231 after 10 and 5,451 before 9, with 36,667 controls per comparison. Equal totals alone cannot establish which people overlap. Use original eligibility assignments for replication. The [SPARK analysis](https://github.com/vwarrier/autism_agediagnosis/blob/63dd3a760bf5dac48132f16d3e276446f066ed88/SPARK/SPARK_replicationGWAS.R#L85-L100) used a separate model.

[Validation results](plink-contrasts/RESULTS.json) compare synthetic models against independent PLINK 2 runs. The BED examples use full and partial sharing with ten PCs, yielding 600 matches and 12 withheld tests. A second synthetic example assumes common controls, disjoint primary case groups and nested early cases. It matches the published totals using 55,398 artificial participants and verifies 12 estimates over four markers. The dosage example matches raw reports and eligible identifiers for three fits, with 15 estimates and three constant-marker errors. These checks do not reproduce study genotypes, participant overlap, historical software versions or effect sizes.

Run from the repository root with Java 21, Python and the pinned PLINK installation. Use fresh report paths.

```sh
python tools/literature/plink_strata/verify_contrasts.py --java JAVA --jar JAR --plink2 PLINK2_EXE --out hardcalls.json
python tools/literature/plink_strata/verify_margins.py --java JAVA --jar JAR --plink2 PLINK2_EXE --out margins.json
python tools/literature/plink_strata/verify_contrast_dosage.py --java JAVA --jar JAR --home PRIVATE_PLINK_HOME --out dosage.json
```

## Additional Firth checks

**Four standard errors exceeded the original tolerance of 0.000006.** The same sparse marker accounts for the difference in the shared-control `before9` model and partial-overlap `before11` model, each in both Firth and Firth fallback. The largest absolute difference was 0.00000921 or less. All 1,212 reported effects, test statistics and P values met their thresholds. Twelve constant-marker tests were withheld.

An independent base R calculation on six sparse-marker fits reproduced the printed PLINK 2 standard errors using the [upstream convergence and information-matrix update order](https://github.com/chrchang/plink-ng/blob/master/2.0/plink2_glm_logistic.cc#L3045-L3136). With tighter convergence and recomputed information, the R standard errors were within 0.0000000002 of Java. These differences matter for exact numerical replication. Keep the specified original executable and its raw reports when reproducing a PLINK run.

Run the additional check with base R installed. Expect a warning and inspect `runs[].discrepancies` and `sparse_checks`. An unexplained difference fails the check.

```sh
python tools/literature/plink_strata/verify_contrast_firth.py --java JAVA --jar JAR --plink2 PLINK2_EXE --rscript RSCRIPT --out firth.json
```
