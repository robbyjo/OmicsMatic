# CC-GWAS for comparisons between disorders

CC-GWAS compares cases of two disorders using case–control GWAS summary statistics. A positive effect means that the effect allele is more common among cases of A than among cases of B. [P035, Grotzinger et al.](https://doi.org/10.1038/s41586-025-09820-3) used version 0.1.0 to compare 13 psychiatric disorders. The [method paper](https://doi.org/10.1038/s41588-021-00787-1) describes the OLS predictor and the Exact check against shared effects.

| Data available | Command | Primary result |
| --- | --- | --- |
| Two case–control summaries and model parameters | `ccgwas analyze` | Native Java estimates, standard errors, significance, four prevalence checks and differential tagging |
| Standardized effects aligned to the same allele, OLS weights and prevalences | `ccgwas contrast` | OLS and Exact effects. Supply error information for standard errors and P values. |
| Original R installation with study summaries and parameters | `ccgwas analyze-original` | Original software output including distance and run log. Supports subtypes and CC-GWAS+ with a direct case–case summary. |

## Warnings and required actions

- **SKIP3, no result.** Restore the missing input or provide a working Rscript and private package library for `analyze-original`. If installation is disallowed, leave that analysis skipped.
- **FAIL2, analysis failed.** Check the indicated columns, allele coding, effective sample sizes, genetic correlation and model settings. Resolve the cause before retrying in a fresh output directory.
- **Exit 0 with warnings.** Check `WARNINGS.md` and `analysis-status.json`. With point estimates alone, `contrast` writes `NA` for uncertainty. A missing overlap estimate or missing intercept can cause `analyze` to assume zero sampling-error correlation.
- **Study-level claims need the study filters.** The ordinary OLS threshold of 5 × 10⁻⁸ is less stringent than P035’s threshold of 5 × 10⁻⁸/91. Variant counts and LD-clumped locus counts measure different quantities.

## Analyze two case–control studies

Use a single assembly and verify allele orientation. Supply two tab-separated summary files, optionally gzip-compressed, with headers `SNP CHR BP EA NEA FRQ OR P Neff` and optional `SE`. Use autosomes 1–22 and positive base positions. Give the odds ratio for EA and the standard error of the log odds ratio. Follow the [authors’ input definition](https://github.com/wouterpeyrot/CCGWAS/blob/ce9764da946189623a0164f156ad119773bc32f5/README.md) for the EA frequency in controls. Use each marker’s effective sample size. For equally informative complete samples it is 4/(1/Ncase + 1/Ncontrol).

The following parameter TSV uses the authors’ schizophrenia and bipolar disorder example. Replace each value with one appropriate to your comparison. Provide prevalence and its bounds, liability-scale SNP heritability, genetic correlation, bivariate LD Score intercept, assumed number of causal variants, case and control counts and confirmed shared controls. The original method rejects genetic correlations greater than 0.8.

```text
parameter	value
A_name	SCZ
B_name	BIP
K_A1A0	0.004
K_A1A0_low	0.004
K_A1A0_high	0.01
K_B1B0	0.01
K_B1B0_low	0.005
K_B1B0_high	0.02
h2l_A1A0	0.2
h2l_B1B0	0.2
rg_A1A0_B1B0	0.70
intercept_A1A0_B1B0	0.2425
m	10000
N_A1	40675
N_A0	64643
N_B1	20352
N_B0	31358
N_overlap_A0B0	24265
```

```sh
java -jar omicsmatic.jar ccgwas analyze --a A.tsv.gz --b B.tsv.gz \
  --parameters parameters.tsv --out java-run
```

Java filters missing or unsuitable records, checks calibration against the effect scale implied by frequency and odds ratio, and aligns variants by ID, position and allele pair. A reverse match flips the second effect. Strand-ambiguous SNPs are excluded. Keep all eligible neighboring markers for the regional tagging check and allow temporary disk space for sorting.

- Use `results.tsv` for marker estimates. `CCGWAS_signif=1` requires the OLS test, nominal Exact test, four additional Exact tests at the prevalence bounds and passage of the regional tagging check.
- Consult `weights.tsv` and `model.tsv` for coefficients, genetic distance and sampling covariance. The error correlation uses the lesser of the LDSC intercept and the overlap-based limit, rounded to four decimals.

## Apply published weights

Use a tab-separated file with header `pair SNP A1A0_beta B1B0_beta OLS_weight_A OLS_weight_B K_A1A0 K_B1B0`. Supply the two standardized case–control effects on a balanced 50/50 scale, aligned to the same allele. OLS uses the supplied weights. Exact uses 1 − K_A and −(1 − K_B). To estimate uncertainty include all three additional columns `A1A0_se B1B0_se error_correlation`.

```sh
java -jar omicsmatic.jar ccgwas contrast --input aligned.tsv --out contrasts
```

## Install and run original CCGWAS privately

P035 gives a version without a source revision. The adapter checks [CCGWAS 0.1.0 at ce9764d](https://github.com/wouterpeyrot/CCGWAS/tree/ce9764da946189623a0164f156ad119773bc32f5) by version and Git commit. Its [DESCRIPTION](https://github.com/wouterpeyrot/CCGWAS/blob/ce9764da946189623a0164f156ad119773bc32f5/DESCRIPTION) has a placeholder for the license. Obtain the package directly from its authors where permitted. Keep the installation private. OmicsMatic distributes the adapter only.

```sh
Rscript --vanilla tools/literature/ccgwas_original_install.R /path/to/private-library
java -jar omicsmatic.jar ccgwas analyze-original --a A.tsv.gz --b B.tsv.gz \
  --parameters parameters.tsv --rscript /path/to/Rscript --r-library /path/to/private-library \
  --save-all true --out original
```

The [installer](../../../tools/literature/ccgwas_original_install.R) uses remotes, data.table and R.utils. The original writes `result.results.gz`, genetic-distance files and a log. Save the complete diagnostic output for comparisons with Java. Default trimming can remove nominal candidates that failed later screens. For subtypes set the `subtype_data` parameter to `true` only where the source assumptions hold. CC-GWAS+ uses a third summary via `--case-case FILE.gz` and four extra parameter rows, `N_A1_inA1B1`, `N_B1_inA1B1`, `intercept_A1A0_A1B1` and `intercept_B1B0_A1B1`.

## What the published studies establish

For P035, Tables 39–43 of the [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx) yielded 75 eligible comparisons and 412 pair-specific lead rows. All 824 Java effects agreed with the printed values within the precision of the input coefficients, weights and outputs. The maximum difference from the original R expression was 1.39 × 10⁻¹⁷. All 412 printed OLS and Exact probabilities passed the paper’s thresholds. The workbook omits the full sampling covariance, so the lead replay leaves recalculated uncertainties unavailable.

**Four locus groups have incomplete membership in the supplement.** Merging the published intervals within 100 kb recovered 109 groups. Table 42 omits 11 of the lead keys from Table 41. The 105 other groups matched exactly. The available labels do not uniquely establish which five independent loci were CC-GWAS-specific. Table 43 lists an AUD–OUD genetic correlation of 0.802 for an included pair. Its displayed value in Tables 39–40 is 0.80. Do not round high correlations just to pass the method’s guard.

For the [older methods workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC8038973.1/NIHMS1663271-supplement-2.xlsx), all 313 Table S13 leads agreed with the reconstructed OLS and Exact effects within printed precision. This workbook is a separate historical control outside the rolling catalog.

## Replay the release checks

The [comparison script](../../../tools/literature/gwas_models/ccgwas_check.py) requires Python 3.10+, openpyxl, NumPy, SciPy, Java 17+ on PATH and the private R installation. Use unmodified copies of both linked workbooks. Set `JAR` and `SHA` to the executable path and its SHA-256. Use a new private output directory. Omit `--fetch-fixture` when the five [author example files](https://github.com/wouterpeyrot/CCGWAS/tree/ce9764da946189623a0164f156ad119773bc32f5/test) are already present in `private-examples`.

```sh
python3 tools/literature/gwas_models/ccgwas_check.py --jar "$JAR" --jar-sha256 "$SHA" \
  --study 41586_2025_9820_MOESM3_ESM.xlsx --method NIHMS1663271-supplement-2.xlsx \
  --r-library /path/to/private-library --fixtures private-examples --fetch-fixture --out checks
```

Read `checks/summary.json` and the [reference comparison](CCGWAS-RESULTS.json). The four ordinary adapter comparisons cover the full and trimmed examples, subtype mode and CC-GWAS+ plumbing. The latter reuses a case–control table as a technical input. Five native comparisons use the authors’ example and constructed numerical tests. Independent NumPy and SciPy calculations compare coefficients, standard errors and probabilities.

**The teaching result and current README use different settings.** With [the 2020 settings](https://github.com/wouterpeyrot/CCGWAS/tree/623d0d0243cb9dd48a1d42d98248208b51a348c2) the current adapter recovers all 230 deposited cells. With the 2022 README parameters, 153 cells match. The two examples differ in case and control counts and the ordering of prevalence bounds. Use the older settings only to check that historical example.

## P035 genome-wide sensitivity

**The schizophrenia effective sample size is ambiguous.** The [2022 public schizophrenia release](https://doi.org/10.6084/m9.figshare.19426775.v7) labels its field NEFF. It reaches 58,749.13, while [P035 Table 1](https://www.nature.com/articles/s41586-025-09820-3/tables/1) reports 117,498. Using the field literally gave a median effect-scale ratio of 1.34606, beyond the 0.9–1.1 interval. Java stopped with exit 2 and no association table. Verify the convention, frequency definition and log-odds standard errors before reuse. The [2021 bipolar release](https://doi.org/10.6084/m9.figshare.14102594.v2) explicitly identifies its field as NEFFDIV2.

Doubling the schizophrenia field was a sensitivity analysis. It retained 6,179,638 common SNPs versus 6,075,351 in P035. The number of shared controls was also unknown. We compared native Java with the archived direct CCGWAS 0.1.0 results under both shared-control scenarios. Each comparison covered all marker identities and flags, and six numerical fields per marker at the precision printed by R.

| Assumed shared controls | Variants admitted by CC-GWAS | Also passed P035 OLS threshold |
| ---: | ---: | ---: |
| 0 | 435 | 22 |
| 77,258 | 2,385 | 51 |

Both sets included rs4950119 and rs10774603, the two published index SNPs. These comparisons test sensitivity to the inputs. They leave the paper’s marker selection, exact shared-control count and clumping reference unresolved.

### Reproduce the sensitivity privately

Review the [PGC access conditions](https://pgc.unc.edu/for-researchers/download-results/) before obtaining either release. Do not distribute the input tables. The [preparation script](../../../tools/literature/ccgwas_p035_prepare.py) uses GRCh37 coordinates, public control frequencies, INFO above 0.6, MAF above 1% and effective sample size above half the published total. It excludes ambiguous alleles, duplicate IDs and the specified MHC interval. The Java and original workflows apply their own additional filters. On Linux allow disk space for full summary tables and sorting.

```sh
S=tools/literature
python3 "$S/ccgwas_p035_release_inputs.py" private
python3 "$S/ccgwas_p035_prepare.py" BIP private/pgc-bip2021-all.vcf.tsv.gz BIP \
  --mhc-start 25000000 --mhc-end 34000000
python3 "$S/ccgwas_p035_prepare.py" SCZ private/PGC3_SCZ_wave3.european.autosome.public.v3.vcf.tsv.gz SCZ \
  --mhc-start 25000000 --mhc-end 34000000
```

Use the parameter TSV below for `pair.tsv`. These are sensitivity settings, including the prevalence bounds and m. For the second scenario set `N_overlap_A0B0` to 77258 and choose new output paths. Use `SCZ/header.tsv.gz` to check the literal-input failure.

```text
parameter	value
A_name	BIP
B_name	SCZ
K_A1A0	0.020
K_A1A0_high	0.020
K_A1A0_low	0.005
K_B1B0	0.010
K_B1B0_high	0.010
K_B1B0_low	0.004
h2l_A1A0	0.187
h2l_B1B0	0.223
rg_A1A0_B1B0	0.678
intercept_A1A0_B1B0	0.211707622884005
m	10000
N_A1	41917
N_B1	53386
N_A0	371549
N_B0	77258
N_overlap_A0B0	0
```

```sh
python3 "$S/ccgwas_p035_packaged.py" analyze --a BIP/documented.tsv.gz --b SCZ/double.tsv.gz \
  --jar "$JAR" --jar-sha256 "$SHA" --parameters pair.tsv --out pair-java
python3 "$S/ccgwas_p035_packaged.py" analyze-original --a BIP/documented.tsv.gz --b SCZ/double.tsv.gz \
  --jar "$JAR" --jar-sha256 "$SHA" --parameters pair.tsv --r-library /path/to/private-library --out pair-r
python3 "$S/ccgwas_p035_genome_compare.py" pair-r/result/result.results.gz \
  pair-java/result/results.tsv . comparison.json
```

The [whole-table comparison](../../../tools/literature/ccgwas_p035_genome_compare.py) uses GNU sort. Inspect unmatched IDs, positions, alleles, admission flags and fields outside rounding tolerance. The packaged study driver requests default trimmed R output. With different data, trimming can remove some nominal candidates. Use the full R diagnostic file when investigating such cases.
