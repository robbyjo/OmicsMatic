# Testing annotation enrichment after stratified LDSC

`ldsc-tools annotations` adjusts complete, prespecified groups of hypotheses in Java. Use one row for each trait and annotation in a group. A family can span traits, models or datasets. A baseline category included to adjust a regression need not be among the hypotheses being tested.

**Choose the test before examining the results.** A positive conditional regression coefficient asks whether an annotation contributes additional per-SNP heritability given the other predictors. The overlap enrichment contrast compares heritability per SNP inside and outside the annotation. The two tests can disagree. An enrichment ratio or its standard error alone cannot replace the contrast P value.

## Prepared results

Save this tab-separated example as `tests.tsv`. It tests two annotations together.

```tsv
family	family_size	trait	annotation	coefficient	coefficient_se
example	2	trait-1	cell-A	0.30	0.1
example	2	trait-1	cell-B	-0.20	0.1
```

```sh
java -jar omicsmatic.jar ldsc-tools annotations --input tests.tsv --test coefficient --correction bh --out coefficient-results
```

Only cell-A passes. The positive-tail P value is about 0.00135 and the Benjamini–Hochberg adjusted value is about 0.00270.

| `--test` | Required data in addition to the four identifying columns | Calculation |
|---|---|---|
| `coefficient` | `coefficient`, `coefficient_se` | Divide by a positive SE and use the upper standard normal tail |
| `z` | `coefficient_z` | Use the signed z-score and the same positive tail |
| `coefficient-p` | `coefficient_p` | Adjust a published coefficient P directly, preserving its original tail definition |
| `enrichment` | `enrichment_p` | Adjust the model's supplied enrichment contrast P directly |

An optional natural-log column, `coefficient_log_p` or `enrichment_log_p`, must agree with the corresponding probability. A zero requires a finite log probability that exponentiates to zero. Use unrounded data. The software never replaces missing or rounded zeros with a floor.

## Read selected rows from fitted models

Save the following as `plan.tsv`. Resolve relative model paths from the directory containing the plan. Each file must describe a single trait. One file may supply many annotations. Match the complete annotation name, including any LDSC suffix.

```tsv
family	family_size	trait	annotation	format	path
example	2	trait-1	cell-A	native	overlap-summary.tsv
example	2	trait-1	cell-B	native	overlap-summary.tsv
```

Save this small example as `overlap-summary.tsv` alongside the plan. It illustrates the required columns from the native overlap output. The untested baseline may lack a contrast.

```tsv
annotation	enrichment_p
baseline	NA
cell-B	0.01
cell-A	0.20
```

```sh
java -jar omicsmatic.jar ldsc-tools annotations --models plan.tsv --test enrichment --correction bonferroni --out overlap-results
```

Cell-B passes with adjusted P = 0.02. The result follows the order in the plan.

* For `native`, use the `StratifiedLdscCli` output `coefficients.tsv` for coefficient and SE, or `overlap-summary.tsv` for coefficient, z or enrichment.
* For `ldsc`, use tab-separated [LDSC results](https://github.com/bulik/ldsc/blob/master/ldscore/regressions.py) with `Category`, then `Coefficient` and `Coefficient_std_error`, `Coefficient_z-score` or `Enrichment_p` as appropriate. A zero requires `Enrichment_log_p`. Supply full precision separately if the exported file omits it.
* Use `--input` for reported coefficient P values. Choose exactly one input mode. Extra columns never change the selected test.

## Results and recovery

Use `bh` for Benjamini–Hochberg or `bonferroni` for Bonferroni. The adjusted probability must be strictly below `--alpha` (default 0.05). BH uses the minimum of the scaled P values at the current and all higher ranks, capped at one. Tied values receive the same adjustment. The comparison uses unrounded thresholds. Log columns use natural logarithms.

**Check exit code 0 and analysis-status.json before using either results file.** Inspect `tests.tsv` for input-order estimates, probabilities, adjustments and decisions. The z column is NA for supplied probabilities. Review counts in `families.tsv` and input hashes in `manifest.yaml`. For underflow warnings, use `log_p` and `log_adjusted_p`.

* **SKIP3** means an input is unavailable. Restore the plan and all permitted model files, then retry with a new directory.
* **FAIL2** means the command could not admit the result. Read stderr and `WARNINGS.md` when present. Check column names, finite values, exact case, missing or duplicate annotations and the full planned family size. Correct the data and retry with a new directory.
* Keep all nonsignificant rows. Declare the same positive `family_size` for every row in a family. Within each family every trait and annotation pair must be unique. The command checks the declared counts but cannot detect an omitted family or an incorrectly specified study design. It rejects more than one million tests.

## Comparison with three publications

The checks cover the statistical steps after fitting. They use 4,286 distinct rows. Some rows are evaluated in more than one way. The comparisons do not recreate the original cohorts, annotations, LD scores or model fits.

| Source and inputs | Family and correction | Results at 0.05 |
|---|---|---|
| [P187 liver multiome](https://doi.org/10.1016/j.ajhg.2025.11.009), [Table S11](https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc2.xlsx) | 703 traits × 6 cell types, one BH family per test | 59 coefficient results pass using either z or coefficient/SE. The separate enrichment column yields 565. |
| [P182 cartilage](https://doi.org/10.1016/j.ajhg.2024.10.019), [Table S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC11639091.1/mmc10.xlsx) | 3 traits × 6 modules, one BH family using Enrichment_p | 8 of 18 pass. All decisions agree with the published FDR column. |
| [P162 Hashimoto’s thyroiditis](https://doi.org/10.1038/s41588-026-02704-w), [ST13 and ST14](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447099.1/41588_2026_2704_MOESM4_ESM.xlsx) and [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447099/#Tab2) | Separate Bonferroni families of 8 broad thyroid types, 11 immune subsets, 15 DICE types and 16 case/control combinations | Respectively 1, 2, 1 and 1 pass. |

**Published discrepancy in ST14.** Three DICE rows are bold in the workbook and the article describes three significant results. Only activated CD8+ T cells (P ≈ 0.00332438) pass 0.05/15. TFH and activated CD4+ T cells exceed that threshold. Applying the printed 0.0033 literally yields zero. The 16 tests in Table 2 form a different family with cutoff 0.003125. Retain the source labels and original markings alongside any recalculation.

For the liver study, use the coefficient test for the analysis described in Methods. Both sets of adjusted values agree with their respective published columns to within 2 × 10⁻¹⁴. The liver supplement comes from PMC version 2. The catalog retains the original version 1 article record. For the thyroid analysis, use reported P values where coefficients are rounded. Reconstructing P from the displayed coefficient and SE changes some values by as much as 0.00515, with no change to the exact Bonferroni decisions here.

### Repeat the checks

Run the [comparison script](../../tools/literature/ldsc_annotations/verify.py) with Python 3.10+, Java, [base R](../../tools/literature/ldsc_annotations/reference.R) and access to the public PMC files. The command itself needs only Java. The comparison reads checksum-verified source files in memory and writes derived tables into a new private directory. Use the files under their respective publication terms.

```sh
python tools/literature/ldsc_annotations/verify.py --jar omicsmatic.jar --out study-check
```

Read `comparison.json` only on success. It records seven comparisons, checksums, errors against R's normal tail and multiple-testing functions, published columns where available, and the separate DICE decisions. Java and R agreed on all decisions. Maximum absolute adjusted-P difference was below 10⁻¹⁵. The R comparison uses full precision for computation and decimal output for transfer.
