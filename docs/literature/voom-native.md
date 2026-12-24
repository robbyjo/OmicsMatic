# Native voom for expression and eQTL analysis

Use [native limma inference](limma-fit.md) with the matching design, `logcpm.tsv` and `weights.tsv` to test fitted contrasts.

Pass the log CPM matrix and optional precision weights to [native batch adjustment](limma-batch.md). Check that you retain your experimental design.

`limma-tools voom` takes a dense count matrix and produces log₂ counts per million (CPM), observation-level precision weights and covariate-adjusted expression. It runs in Java. Use the indicated effect columns to decide which parts of the fitted signal to restore to the weighted residuals.

The statistical reference is [limma 3.68.5](https://github.com/bioc/limma/blob/RELEASE_3_23/R/voom.R). The weighted adjustment follows the [authors' function](https://github.com/LiChen1990/lncRNA_circRNA_eQTL/blob/532bb9334753e4c753ca92c5d8afb34ec6215a97/eQTL_mapping/HBCC.circRNA.eQTL.com.txt#L59-L106) and its [application to circular junctions](https://github.com/LiChen1990/lncRNA_circRNA_eQTL/blob/532bb9334753e4c753ca92c5d8afb34ec6215a97/eQTL_mapping/HBCC.circRNA.eQTL.com.txt#L167-L187) from [P183](https://doi.org/10.1016/j.ajhg.2025.11.012).

## Try a small example

Save as `counts.tsv` with tab separators. Use a unique feature ID per row and a unique sample ID per column. Nonnegative fractional counts are allowed.

```tsv
feature	A	B	C	D	E	F
r1	0	0	0	0	0	0
r2	1	3	1	4	5	3
r3	4	5	8	1	3	6
r4	6	8	3	15	2	8
r5	11	7	13	3	6	7
r6	3	1	6	16	20	13
r7	1	3	1	4	5	3
r8	4	9	0	8	3	13
```

To get expression and weights for a simple intercept-only design, run

```sh
java -jar omicsmatic.jar limma-tools voom --counts counts.tsv --out intercept
```

Save the next table as `design.tsv`. Supply the actual numeric model matrix in count-column order. Prepare factor contrasts and any interactions explicitly. The program does not rename or reorder IDs.

```tsv
sample	(Intercept)	batch	group
A	1	0	0
B	1	1	0
C	1	0	0
D	1	1	1
E	1	0	1
F	1	1	1
```

The following command removes the fitted batch effect and keeps the group effect.

```sh
java -jar omicsmatic.jar limma-tools voom --counts counts.tsv --design design.tsv --keep group --out batch-adjusted
```

In this example, samples A, C and E retain their log₂ CPM. B, D and F have the fitted feature-specific batch coefficient subtracted. For the P183 adjustment, use the study design and omit `--keep`. The default restores the effect of the column named exactly `(Intercept)` if present. A supplied design without that name has no automatic restoration. Select additional columns by exact name with `--keep term1,term2`.

## Inputs and statistical choices

* Library depths default to count column sums. To supply effective depths, use `--libraries sizes.tsv` with columns `sample` and `library_size` in the same order. Incorporate any required normalization factors in those positive depths.
* Empty libraries fail by default. P183 used the median of all computed depths, including zeros, for each zero-depth library. Choose `--zero-library median` explicitly for that convention. A nonpositive median fails. Inspect every replacement before using the results. The counts themselves remain unchanged.
* The transformation is log₂((count + 0.5) × 10⁶ / (depth + 1)). The initial unweighted fit estimates residual standard deviations. [LOWESS](https://stat.ethz.ch/R-manual/R-patched/library/stats/html/lowess.html) smooths their square roots against mean log counts, omitting all-zero features only from trend estimation. Adaptive span is min(1, 0.3 + 0.7 × (50 / feature count)^(1/3)). For a fixed span choose `--span 0.5` or another number in (0, 1].
* At each fitted log count, use linear interpolation with constant endpoint extension and mean values at tied locations. Precision is the inverse fourth power of the fitted trend. Each feature receives its own weighted least-squares fit using a scaled, pivoted QR decomposition. Residuals are on the original log₂ CPM scale.
* Use a full-rank design. The rank check uses tolerance 10⁻⁷ after normalizing columns to unit norm. A saturated design has no residual degrees of freedom. It produces unit weights and a warning. Other designs require at least two distinct mean log counts among nonzero rows. With positive residual degrees of freedom, the command fails when every nonzero feature fits to within QR rounding tolerance. Check for duplicate samples or a design that explains all variation. No clipping of weights or automatic dropping of terms is applied.

## Outputs and recovery

Require exit 0 and check `analysis-status.json` before downstream use. Read the input hashes, span, design degrees of freedom and restored effects in `manifest.yaml`. Check `WARNINGS.md` when present.

| File | Contents |
|---|---|
| `logcpm.tsv`, `weights.tsv` | Expression and precision for every original feature and sample |
| `coefficients.tsv` | Weighted effects in input design order |
| `residuals.tsv` | Expression minus all fitted effects |
| `adjusted.tsv` | Residuals plus the selected effects, including any named intercept |
| `libraries.tsv` | Observed totals, effective depths and depth source |
| `trend.tsv` | Features used by LOWESS, sorted by estimated log count, and the fitted square root of standard deviation |

**SKIP3** means an input is unavailable. Restore it and retry in a new directory. **FAIL2** means that no results were admitted. Check names and sample order, finite counts, depths, covariate rank and numeric capacity. Preserve the full dataset. Matrices are limited to a million rows or 50 million numeric entries each. The shared LOWESS implementation also bounds work. Do not split the features to work around a limit because it changes the trend.

This operation assumes independent observations and no prior weights, offsets or between-array normalization. For blocking, repeated measures with estimated correlation, eBayes or TREAT, use the original `limma-tools --request` workflow with a compatible R installation. The separate `differential` screening method is unchanged. Downstream inverse-normal transformation, PEER and eQTL mapping are separate steps.


## Reproduce the comparisons

The Java command needs no R installation. To regenerate the validation tables use Python 3.11 or later, Java 21, R 4.6.1, limma 3.68.5 and statmod 1.5.2. Start in the repository root with network access to the public reference sources. Replace `omicsmatic.jar` with your package path. Use new directories on each attempt.

```sh
python tools/literature/voom_native/verify.py prepare --rscript Rscript --out controls
python tools/literature/voom_native/verify.py compare --jar omicsmatic.jar --controls controls --out validation
```

Review `validation/comparison.json`. The verifier checks identifiers and requires an absolute error at most 10⁻⁸ for every compared value. It checks 3,496,517 values across five runs against R, including expression, weights, coefficients, residuals, adjusted expression and the LOWESS trend.

* The archived 180-feature input uses raw column sums for the fresh R control. A separate comparison against 4,320 archived values supplies the original TMMwsp effective depths. This checks the transformation with those depths. It does not estimate normalization factors.
* Two simulated designs exercise median replacement and fixed span with supplied depths and group restoration.
* Nine [GSE161368 profiles](viper-activity/CONTRAST-REFERENCES.json) from P134 contribute 25,448 features including fractional counts. Eight [airway libraries](https://bioconductor.org/packages/airway/) from GSE52778 contribute 63,677 features. The airway example removes donor effects and keeps the treatment effect with untreated as the reference.

These datasets test the P183 procedure on available counts. The authors' original P183 participant data and cohort-specific analysis remain unverified. P134 used VIPER and the airway study is outside the paper sample.
