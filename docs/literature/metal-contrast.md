# Compare two GWAS strata within each cohort

Use `metal-native --contrast` when each cohort has effect estimates for two independent groups. The command aligns the effect alleles, calculates one difference per complete cohort and marker, then combines the differences using inverse-variance fixed effects. It runs in Java without R, Python or an installed METAL binary.

[Study P107](https://www.nature.com/articles/s41588-026-02713-9) asked whether the effect of a variant differed between people in the combined APOE ε43+ε44 group and people in ε33. The [authors' script](https://github.com/JesperQT/APOEstratGWAS/blob/1f733e5efbe8a31fa6b86e085c24989fe839775f/2_APOE_STRATA_ANALYSIS#L29-L39) describes pooling cohort differences in METAL. The article's methods and [Table 2](https://www.nature.com/articles/s41588-026-02713-9/tables/2) specify the direction and standard errors.

**Check the study design first.** Use the same marker definition, assembly, outcome, effect scale and covariate conventions. Supply post-QC rows. The calculation assumes independent cohorts and zero covariance between strata within a cohort. Relatedness can violate this even when no person belongs to both groups. P107 flags this concern for FinnGen. For a dependent design, obtain valid cohort-level contrasts and standard errors from a model that accounts for the dependence before using `--differences`. Resolve overlap between cohorts separately.

## Run a small paired example

Save this tab-separated example as `pairs.tsv`. The first row counts C on the negative strand, so the analysis reports effects for G on the forward strand. Input order deliberately mixes cohorts and strata.

```text
COHORT	MARKER	ALLELE1	ALLELE2	STRAND	STRATUM	EFFECT	STDERR
west	x	C	A	-	e33	.2	.3
east	x	T	G	+	e43+e44	.9	.6
north	x	G	T	+	e33	.1	.3
south	x	G	T	+	e43+e44	.1	.3
east	x	C	A	-	e33	.1	.8
west	x	A	C	-	e43+e44	-.7	.4
```

Replace `omicsmatic.jar` with the JAR path. Use a fresh output directory.

```text
java -jar omicsmatic.jar metal-native --contrast p107 --estimates pairs.tsv --out paired --no-config --no-log
```

The aligned west difference is 0.5 with standard error 0.5. East contributes −1 with standard error 1. The weights are 4 and 1. The combined effect is 0.2 with standard error √0.2, Q of 1.8 on one degree of freedom and direction `+-??`. North and south each lack a partner. The audit identifies both exclusions.

For P107, `EFFECT` must be a log odds ratio. Supply the **jointly estimated** `e43+e44` group and `e33` for each cohort. The command rejects `e43` and `e44` as substitutes. This is the dominant comparison. Keep the additive dose model, directly estimated interaction terms and the [P107 discovery GWAS screen](metal-eligibility.md) separate. Subtracting two already pooled group means can change both the estimate and its significance because the contributing cohorts and weights can differ.

## Other strata and previously calculated differences

For other pairs, supply the two labels in subtraction order and the planned number of tests. This example checks how reversing the example's subtraction changes the sign.

```text
java -jar omicsmatic.jar metal-native --contrast difference --strata e33,e43+e44 --tests 29 --estimates pairs.tsv --out reversed --no-config --no-log
```

If the cohort differences are available, omit the STRATUM column and supply the signed difference and its standard error. Save the next example as `differences.tsv`.

```text
COHORT	MARKER	ALLELE1	ALLELE2	STRAND	EFFECT	STDERR
west	x	G	T	+	.5	.5
east	x	G	T	+	-1	1
```

```text
java -jar omicsmatic.jar metal-native --contrast p107 --differences differences.tsv --out supplied --no-config --no-log
```

The same input mode works with `--contrast difference --strata FIRST,SECOND --tests N`. For supplied differences, the labels document the sign convention. Verify it yourself before running. The supplied example has the same pooled result and two direction characters because the two unmatched cohorts are absent.

## Input checks and interpretation

* Use one TSV or compressed TSV per analysis. Supply the exact header shown above and positive finite standard errors. Each cohort and marker must have at most one estimate per stratum, or one row for supplied differences. Omit missing estimates. Duplicate rows and inconsistent ID capitalization cause errors.
* For each marker the first row defines the reported forward-strand allele pair. Use distinct A, C, G or T bases. A minus strand complements both alleles. Swapping the alleles then negates the effect. A strand change must be explicit. Check palindromic variants against a trusted allele map. For already aligned, allele-free effects, the generic profile accepts hyphens in both allele fields and a plus strand for every row.
* For each matched cohort compute Δ = β₁ − β₂, s = √(s₁² + s₂²) and w = 1/s². The pooled difference is Σ(wΔ)/Σw and its standard error is 1/√Σw. No sample sizes are inferred. See [the METAL documentation](https://genome.sph.umich.edu/wiki/METAL_Documentation) for inverse-variance weighting and heterogeneity.
* Inspect `contrasts.tsv` for source line numbers, sign flips, aligned effects and each row's status. Only MATCHED and SUPPLIED contribute. The status MISSING_FIRST or MISSING_SECOND identifies the absent estimate. An entirely missing pair produces no input row. `cohorts.tsv` records first-seen order for the signs in `primary.tsv`. A question mark means that cohort contributed no difference for that marker.
* `log10P` and `log10HetP` are base-10 logarithms. `metalLog10HetP` reports the historical tail approximation. P107 uses a strict two-sided P < 0.05/29, approximately 0.00172414. The printed 0.0017 is rounded. The denominator stays 29 even for subsets. The generic profile uses 0.05 divided by the specified positive number of tests. Pass is a numerical comparison only.
* **NO_RESULT** identifies markers without a complete pair. Review the unmatched rows. The primary file contains only its header when all markers lack pairs. A single contributing cohort cannot establish heterogeneity. **SKIP3** indicates a missing file. Restore it if available. **FAIL2** indicates invalid options, inputs or a failed calculation. Read the diagnostic and `WARNINGS.md`, correct the problem and choose a fresh output directory. Keep files containing cohort or participant information private.

## Study checks and limits

[Supplementary Figures 54 and 55, pp. 46–47](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649558.1/41588_2026_2713_MOESM1_ESM.pdf#page=46) show 49 cohort differences for seven selected signals. The verifier measures the embedded plots, assumes symmetric normal 95% intervals and retains the signs as plotted. It uses generic precomputed mode to avoid assuming a counted allele from the captions. Each of the seven panels has its own axis calibration. For SLC50A1, the two intervals with arrows use only the radius on the visible side.

**CLU is unresolved.** Six recovered pooled effects are within half a pixel of their plotted diamonds. The CLU estimate is about 4.87 pixels from its diamond. Neither the visible interval calculation (P ≈ 0.00201) nor omission of the Bonn interval touching both boundaries (P ≈ 0.00181) reproduces the published decision (P = 0.00080). The visible width is a lower bound if the interval was truncated. Obtain the authors' exact cohort estimates and standard errors before interpreting this discrepancy. Excluding every interval that touches a boundary or has an arrow leaves 39 rows and changes the TMEM106B decision as well. This sensitivity check changes cohort membership.

The main table has 28 rows. [Supplementary Table 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649558.1/41588_2026_2713_MOESM4_ESM.xlsx) covers a different mixed-model analysis with an additional SPI1 row. The reference group descriptions for that sensitivity analysis differ between the workbook and methods. The primary test follows the explicit Table 2 difference. The separate [ε44-only controls](snptest/STUDY-ANALYSIS.md) supply 13 matched pairs and three unmatched rows for two loci. They cannot recover the combined carrier effect. The [pooled summary comparison](snptest/PUBLIC-SUMMARIES.md) illustrates why the original cohort pairs matter.

## Reproduce the comparison

Use [the pinned URLs and checksums](metal-contrast/RESULTS.json) to place the study XML, supplementary PDF, workbook and authors' script in `source`. Keep their specified filenames. The development checks used Python 3.14 with pypdf 6.12.0, Pillow 12.1.1, openpyxl 3.1.5 and R 4.6.1. Use Java and Rscript on PATH or pass their paths with `--java` and `--rscript`.

```text
python tools/literature/metal_native/check_contrast.py --source source --jar omicsmatic.jar --out comparison --metal /path/to/metal
```

Use the [METAL 2020-05-05 source revision](https://github.com/statgen/METAL/tree/e2253cc3901df8403a331bd725d4d9fe1edfb19f) for the optional original program comparison. If installation is unavailable, omit `--metal` to run only Java and R. Check `metal_executed` in `checked.json`. R prepares the aligned differences independently. METAL receives those signed estimates and standard errors without allele columns, so its warning that it assumes a common direction is expected. The verifier checks directions by cohort identifier because METAL and Java can encounter cohorts in different orders. No original program or restricted data are bundled.
