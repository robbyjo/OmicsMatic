# Minimac result quality checks

Use the two Java commands below on existing imputation or sequencing results. They require no Minimac installation. For original imputation see the [workflow](../omics-2023-2026/MINIMAC_WORKFLOW.md) and [version-specific runtime setup](../omics-2023-2026/MINIMAC_RUNTIME_STATUS.md).

## Check a single cohort

Replace `omicsmatic.jar` with the path to your built JAR and choose the profile matching your study design.

```sh
java -jar omicsmatic.jar minimac-tools result-qc --cohort bbj1 --input imputed.info.gz --out bbj-qc
java -jar omicsmatic.jar minimac-tools result-qc --cohort ipsych-age --input array.vcf --out age-qc
java -jar omicsmatic.jar minimac-tools result-qc --cohort r022-array --input array.vcf --out array-qc
```

| Profile and source | Criterion | What to check |
| --- | --- | --- |
| `bbj1` [R040](https://doi.org/10.1038/s41586-025-10054-6) | Autosomes 1–22, MAF ≥ 0.01 and Rsq ≥ 0.7 | For chromosome-free IDs in a verified single-chromosome Minimac .info file, supply the chromosome with `--chromosome`. The BBJ association format lacks Rsq. Frequency alone cannot establish eligibility. |
| `ipsych-age` [R039](https://doi.org/10.1038/s41586-025-09542-6) | Biallelic SNPs with MAF > 0.01 | The age-at-diagnosis filter does not impose the separate BBJ or R022 quality cutoffs. |
| `r022-array` [R022](https://doi.org/10.1038/s41586-024-08217-y) | MAF > 0.01 and R² > 0.8 | Both inequalities are strict. Missing array quality is unassessed. The cross-cohort rule below also requires biallelic SNPs. |

Inputs can be plain or gzip-compressed. Inspect `summary.tsv`, `sites.tsv` and the retained source rows. The BBJ table preserves effect and other allele labels. Do not assume the effect allele is ALT. Use `--summary-only true` for aggregate counts without per-site results.

## Find eligible SNPs across cohorts

Save the following tab-separated roster as `cohorts.tsv`. Paths resolve relative to it. Use distinct names and files, the same assembly, and at least one array and one whole-genome sequencing (WGS) cohort.

```tsv
cohort	role	build	vcf
chip	array	GRCh38	array.vcf
reference	wgs	GRCh38	sequence.vcf
```

```sh
java -jar omicsmatic.jar minimac-tools intersect-cohorts --cohorts cohorts.tsv --out joint-qc
```

* Sort each VCF by chromosome and position. The order is 1–22, X, Y, MT and then other contigs in lexical order. A leading `chr` is removed. The remaining contig name must be present.
* One biallelic SNP with the same position and ordered REF and ALT must be present in each cohort. Reconcile strand and allele orientation before running. Each cohort must have MAF > 0.01. Each array requires R² > 0.8. Each WGS input must have an explicit FILTER of PASS reflecting the required sequencing QC.
* For sequencing frequency, check the supplied MAF or AF first. Otherwise the program uses AC and AN, then observed GT alleles when the counts are unavailable. Use a dot to indicate a missing field value. Repeated, valueless or invalid AC or AN fields fail the run. File aliases cannot represent different cohorts. Check for duplicate participants and copied files separately.
* Check `joint-sites.tsv` for the per-cohort decisions and `retained.tsv` for passing allele keys. Inspect `cohort-summary.tsv` and `summary.tsv` for missing cohorts, unsupported alleles and unassessed results. An empty retained set can be a valid outcome.

**On a warning or error**, read the console, `analysis-status.json` and `WARNINGS.md` when present. Exit 3 skips an unavailable input or runtime. Exit 2 requires correcting the named problem, such as a duplicate count tag or mixed genome builds. Retry with a new directory. If installation is forbidden, skip the original imputation and work only with available results.

## Check the packaged commands

Run this from the project root with Python 3.11 or newer and Java. It uses temporary synthetic files and requires no private study data or upstream application.

```sh
python -B tools/literature/check_counts_imputation.py --jar omicsmatic.jar
```

The test checks all three profiles and a two-cohort intersection including values just above and exactly at the thresholds. It also checks malformed data and [iDEP count preprocessing](../idep/README.md). Original cohort analyses require their own inputs, versions and independent checks.
