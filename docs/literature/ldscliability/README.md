# Convert observed LDSC estimates to the liability scale

**Verify the case fraction and population prevalence before fitting or interpreting a model.** Use observed-scale estimates only. A second conversion of an already transformed result will silently change its meaning. This command needs only Java. It accepts fitted estimates and does no regression or prevalence estimation.

The [paper catalog](../catalog-20261220/tool-uses.tsv) records liability-scale heritability for [P035](https://pmc.ncbi.nlm.nih.gov/articles/PMC12779569/), [P074](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807872/), [P088](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/) and [R022](https://pmc.ncbi.nlm.nih.gov/articles/PMC11634775/). Their study-specific fitting, cohort selection and ascertainment decisions are separate. The checks below examine the conversion itself.

## Quick start

Save the two tab-separated tables below as `traits.tsv` and `observed.tsv`. These are illustrative values.

```tsv
trait	sample_prev	population_prev
case_control	0.20	0.05
height	QT	QT
```

```tsv
trait	h2	se
case_control	0.10	0.03
height	0.32	0.02
```

```sh
java -jar omicsmatic.jar ldsc-tools liability --prevalence traits.tsv --input observed.tsv --out converted
```

Substitute your JAR path. Each trait needs one exact, unique prevalence declaration. Use fractions strictly between zero and one. For a quantitative trait use the literal `QT` in both fields. Use the fraction of cases appropriate to the analyzed sample, including the study's effective-size convention where applicable. Document how you chose the target prevalence. To check sensitivity, rerun with a different prevalence file and a fresh output path.

The case-control estimate becomes about 0.132571 with SE 0.039771. The height result is unchanged. Read `converted.tsv` with `analysis-status.json` and any `WARNINGS.md`. The manifest records both input digests. Input TSV files may be gzip-compressed with the `.gz` suffix.

| Format | Observed input | Results |
| --- | --- | --- |
| `--format h2` (default) | `trait,h2,se` as above, including [RG](../../vignettes/ldsc-genetic-correlation.md) heritability.tsv | One row per estimate |
| `--format estimates` | [Hsq](../../vignettes/ldsc-heritability.md) estimates.tsv with metric and value columns | One h2 and h2_se pair. Provide exactly one prevalence declaration because the table lacks a trait ID. |
| `--format pairs` | [RG batch](../ldsc-batch.md) diagnostics.tsv or equivalent. Supply trait1, trait2, h2_1, h2_1_se, h2_2, h2_2_se, gcov, gcov_se. | Two h2 rows then one genetic covariance row per pair. Preserve pair IDs and input order. |

Keep the original admission report. For a batch, confirm all planned fits were admitted in the parent analysis before using diagnostics. Any supplied status column must say `OK` on every row. A plain table without a status column assumes the caller verified the fit. The converter cannot detect an omitted pair. The output records each source record, prevalence values, observed estimate and SE, conversion multiplier, converted estimate and SE, and flags.

## Interpretation and failures

For sample case fraction P, population prevalence K and standard normal upper-tail quantile t at K, the h² multiplier is

```text
c = [K (1 − K) / φ(t)]² / [P (1 − P)]
```

The [Java API](../../../src/main/java/org/jlinalg/xwas/LdscLiability.java) evaluates the factor in log space. Genetic covariance uses the product of the two square-root factors. A quantitative trait contributes one. The corresponding SE receives the same multiplier as the estimate. This assumes fixed prevalences and excludes their uncertainty. Genetic correlation remains invariant under consistent rescaling. No intercepts, correlation estimates, P values or sampling covariance matrices are rewritten.

- **SKIP3** means an input was unavailable. Restore the named table and rerun in a new directory.
- **FAIL2** means the conversion failed. Check the warning for an inconsistent row, rejected fit, unmatched trait, invalid fraction, negative SE or numerical error. Correct the source issue and retry in a new directory. Neither a failed nor a skipped conversion publishes a partial results table.
- **H2_OUTSIDE_RANGE** preserves h² outside [0,1] on either scale. **ZERO_SE** preserves a zero standard error. Inspect the fit, jackknife and study assumptions before using these estimates. Do not clip estimates or discard failed source pairs to obtain a successful status.

## Independent checks

The [Neale Lab download](https://nealelab.github.io/UKBB_ldsc/downloads.html) of October 2, 2019 contains 4,178 primary estimates. Following [its assumptions](https://nealelab.github.io/UKBB_ldsc/methods.html), the test uses the reported sample fraction as K for the 3,600 binary traits and checks it against case and control counts. The maximum absolute differences from reported h² and SE were below 1.96 × 10⁻¹³ and 2.12 × 10⁻¹³ respectively. The other 578 estimates and SEs were unchanged. All 1,047 negative binary estimates were retained. Only 396 binary results carried the source's high-confidence flag. This is a numerical comparison, and the original confidence labels still apply.

A second test calls the original [CBIIT LDSC functions](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/regressions.py#L70-L128) on 45 constructed pairs including unequal prevalences, quantitative traits and rare outcomes. All 135 estimates, factors and SEs matched within absolute tolerance 10⁻¹². Neither comparison reruns a catalog paper.

To repeat these checks, use the unmodified [LDSC source archive](https://codeload.github.com/CBIIT/ldsc/zip/6c673952cee74bd5c57aef1555a03b1c015399a0) and the Neale Lab topline file. The [verifier](../../../tools/literature/ldscliability/check.py) checks the core Python file and study table hashes. The comparison environment used Python 3.14, NumPy 2.3.5, SciPy 1.16.3, pandas 2.3.3 and bitarray 3.8.0. Python is only needed to run the verifier.

```sh
python -B tools/literature/ldscliability/check.py --jar omicsmatic.jar --ldsc path/to/extracted-ldsc --topline ukb31063_h2_topline.02Oct2019.tsv.gz --report comparison.json
```
