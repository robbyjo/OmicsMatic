# Compare published GWAS estimates

Use `ldsc-tools concordance` to compare matched summary estimates, calculate the fraction of heritability captured by a polygenic risk score (PRS), or compare the X chromosome with autosomes. The calculations run in Java. Supply fitted estimates from the original analyses. These commands do not fit LD score regression (LDSC), GREML or GENESIS models, derive LD scores or train scores.

**Before interpreting results**, read `WARNINGS.md` and `analysis-status.json` in the output directory. A successful run can contain skipped rows and unavailable tests. Inspect `Reason`, `Decision`, `Status` or `NA` fields and check denominators. **SKIP3** means a necessary file is unavailable. Supply the missing file. **FAIL2** means the analysis failed. Fix the indicated column, ID, value or option. Always retry in a new directory. Keep `manifest.yaml` with the results for input hashes.

Save the examples below as tab-separated text with the indicated filenames. Replace `omicsmatic.jar` with the local executable JAR. Preserve case and leading zeros in labels. Use `NA`, `.` or `-` for unavailable numbers. Use finite estimates and strictly positive reported standard errors (SEs). All examples use synthetic data.

## Compare estimates in pairs

Save as `pairs.tsv`. Match phenotype definitions, effect orientation, units and scales first. Each combination of family, comparison and ID must occur once. `REPORTED_P` is optional.

```tsv
FAMILY	COMPARISON	ID	X	X_SE	Y	Y_SE	REPORTED_P
cohort	estimates	t1	0	0.02	0.1	0.01	0.05
cohort	estimates	t2	0.1	0.01	0	0.02	0.03
cohort	estimates	t3	0.2	0.02	0.2	0.01	NA
cohort	estimates	t4	0.4	0.03	NA	NA	NA
```

```sh
java -jar omicsmatic.jar ldsc-tools concordance --profile paired --input pairs.tsv --out comparison
```

- `pairs.tsv` in the output shows Y − X, Y/X, an absolute difference flag (> 0.1) and a nominal flag for supplied P < 0.05. The original P is retained. Deriving a new Wald test from marginal SEs alone could ignore dependence.
- `summary.tsv` uses the complete X and Y pairs within each family and comparison. This example has three complete pairs, one skip and Pearson r = 0.5. A zero X contributes to correlation, differences and root mean square error (RMSE). Only two rows contribute ratios. Mean and median ratios summarize individual ratios.
- Pearson P uses a two-sided Student t reference with N − 2 degrees of freedom and equal weights. At least three complete pairs and two varying columns are required. Check `NEG_LOG10_P` when P rounds to zero. Treat P as descriptive for overlapping traits, shared samples or selected pairs. Correlation alone cannot establish agreement.

## Compare PRS performance with heritability

Save as `h2.tsv`. Use liability-scale heritability for binary outcomes and observed-scale heritability for quantitative outcomes. Supply fractions throughout.

```tsv
ID	KIND	OBSERVED_H2	LIABILITY_H2
01	binary	0.08	0.20
1	quantitative	0.30	NA
3	quantitative	-0.01	NA
```

Save as `scores.tsv`. Use PRS-only R² in [0,1]. The example deliberately changes the order.

```tsv
ID	R2
1	0.15
3	0.04
01	0.12
```

```sh
java -jar omicsmatic.jar ldsc-tools concordance --profile capture --input h2.tsv --scores scores.tsv --out capture
```

Read `capture.tsv` in estimate order, followed by any score-only rows. ID `01` exceeds the strict R²/h² > 0.5 threshold. ID `1` equals the threshold and is excluded. ID `3` is skipped for nonpositive h². Missing measurements and unmatched IDs also give explicit skips. Duplicate IDs are fatal. **Review ratios above one** for scale mismatch, sampling uncertainty and score validation. Values remain unclipped.

## Compare X and autosomal estimates

Save as `traits.tsv`. Provide one row per cohort and trait. F and M indicate disjoint female and male strata. X and A refer to GENESIS heritability for X and autosomes. The last four fields contain autosomal LDSC estimates and SEs. Use consistent units.

```tsv
COHORT	TRAIT	FX	FX_SE	FA	FA_SE	MX	MX_SE	MA	MA_SE	F_LDSC	F_LDSC_SE	M_LDSC	M_LDSC_SE
demo	t1	0.004	0.001	0.18	0.02	0.008	0.002	0.22	0.03	0.16	0.02	0.21	0.03
demo	t2	0.006	0.002	0.23	0.03	0.007	0.003	0.26	0.03	0.22	0.01	0.24	0.02
demo	t3	0.002	0.001	0.11	0.02	0.001	0.001	0.13	0.01	0.13	0.02	0.12	0.01
```

```sh
java -jar omicsmatic.jar ldsc-tools concordance --profile x-autosome --input traits.tsv --complete true --out chromosomes
```

- `traits.tsv` contains equal-weight means (F + M)/2, differences M − F and their SEs. The difference SE is the square root of the sum of squared SEs. The mean SE is half that. The X influence (XI) is X/A, or 0.03 for t1. The dosage compensation ratio (DCR) is M/F within a region.
- For ratio r = Y/X, the delta-method SE is √(SEᵧ² + r² SEₓ²)/|X|, assuming zero sampling covariance. Check that assumption before use. Negative estimates are retained. A zero denominator makes the ratio unavailable and a near-zero denominator can make it unstable.
- Two-sided normal tests cover female X, male X, combined X and the two sex differences. **Use `--complete true` only for a complete set of traits.** Benjamini–Hochberg (BH) adjustment is separate for each test and cohort. Without a declaration all adjusted values are unavailable. A missing P disables adjustment for its entire family.
- `summary.tsv` compares autosomal LDSC with GENESIS separately by sex and combined autosomal with combined X heritability. Each correlation uses its own complete pairs.

## What the study checks cover

### R037 · Taiwan Precision Medicine Initiative

The [study](https://www.nature.com/articles/s41586-025-09350-y) compares TPMI LDSC to two alternative methods and three other biobanks. [Table S20](https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/41586_2025_9350_MOESM1_ESM.docx) provides 24 quantitative traits across five comparisons. There are 103 usable pairs and 17 missing pairs.

| Y compared with TPMI LDSC | Complete pairs | Pearson r |
| --- | ---: | ---: |
| LDpred2-auto | 24 | 0.9313 |
| SBayesS | 24 | 0.6615 |
| TWB | 21 | 0.8843 |
| BBJ | 17 | 0.8964 |
| UKB | 17 | 0.8390 |

**Two differences need review.** SBayesS is lower for 23 of 24 traits. For T-BIL the estimates are 0.110 for SBayesS and 0.058 for LDSC. The two-sided TWB P from the printed pairs is 1.047 × 10⁻⁷. The reported value is 1.05 × 10⁻⁵. Retain both results pending clarification.

In [Tables S6 and S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/41586_2025_9350_MOESM3_ESM.xlsx), 23 row positions differ between the tables. Match column A exactly. Use S6 column J for 265 binary outcomes and column E for 24 quantitative outcomes, then compare with S9 column I. Of 289 matched IDs, 19 have nonpositive h² and 270 can be evaluated. There are 36 above half (25 binary and 11 quantitative), including six above one. This check applies no additional Z filter.

### R038 · Whole-genome sequencing

For the [study](https://www.nature.com/articles/s41586-025-09720-6), the [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM3_ESM.xlsx) supplies 264 pairs.

- ST4 compares common and rare variant h² for 34 selected traits.
- ST7 compares common variant genetic correlations from LDSC and GREML for 86 trait pairs. Three absolute differences exceed 0.1 (CRP_HDL, CRP_DISLIP and DISLIP_LDL). The selection includes 25 negative LDSC estimates and is consistent with an absolute correlation cutoff of 0.2. A positive-only cutoff drops those rows.
- ST7 also compares common and rare variant correlations for the same 86 pairs. Six of the authors’ Wald P values are below 0.05. These are nominal comparisons.
- ST22 compares hg38 and T2T before and after correction. All 58 published ratios agree. ST22 addresses a different question from Supplementary Figure 10. Use the [univariate N sensitivity check](ldsc-h2-batch.md#adjust-sample-sizes) with independently supplied multipliers for the latter. The original factors remain unknown.

### R051 · Sex-stratified heritability

The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256796/) and [Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/mmc2.xlsx) cover 48 UK Biobank traits and three FinnGen traits. In UK Biobank the combined X versus autosome correlation is 0.8846 and median XI is 0.0303. At BH < 0.05, 36 female, 44 male and 45 combined X estimates pass. The sex differences pass for 19 X estimates and five autosomal estimates. FinnGen lacks autosomal LDSC estimates, so both LDSC comparisons there are skipped.

**Check FinnGen cells AI54 through AL55.** Of 1,224 published values checked, eight DCR estimates and SEs disagree with the within-row calculation. Each matches the other trait’s calculation for BMI and height. The verifier saves the reported and recalculated values in `checks.x.conflicts`. It leaves the source untouched. Confirm the trait assignments with the authors before using those eight values.

## Reproduce the checks

Use Python 3.11 or later, Java 17 or later, base R with `Rscript` on PATH and network access to the four linked supplements. Run the [verifier](../../tools/literature/ldsc_concordance/check.py) from the repository root with a fresh output path. No participant records or proprietary runtimes are required.

```sh
python -B tools/literature/ldsc_concordance/check.py --jar omicsmatic.jar --out study-checks
```

The verifier checks supplement lengths and SHA-256 digests, extracts the table values in memory, runs the CLI and compares results with Python and R. Inspect `comparison.json` for file hashes, software versions, the TPMI discrepancies and the FinnGen conflicts. If a download fails, restore access and retry. If the bytes change, check the source version before updating any expected values.
