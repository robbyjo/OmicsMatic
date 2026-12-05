# Recalculate credible effects from a scCODA posterior

Use the statistics from a completed fit to check which covariate–cell-type effects survive a different expected false discovery rate (FDR). Java reads the saved table directly. A different reference cell type or design changes the model and requires another fit.

```sh
java -jar omicsmatic.jar sccoda effects \
  --statistics fitted/results/effect-statistics.tsv \
  --fdr 0.05 --out checked-effects
```

### Supply the fitted quantities

Keep the original covariate order. Each covariate must contain every cell type in the same order, including its zero-effect reference. TSV and gzip-compressed TSV are supported.

| Column | Value |
| --- | --- |
| `covariate` | Exact fitted design column label |
| `cell_type` | Exact fitted cell-type label |
| `intercept` | Cell-type intercept from the original ArviZ summary's “Final Parameter”, including its summary rounding |
| `inclusion_probability` | Proportion of all chain-zero beta draws for which the absolute value is strictly greater than 0.001 |
| `mean_nonzero` | Mean of the draws passing that same cutoff, or zero for no passing draws |
| `mean_sample_total` | Mean row sum of the model's observed count matrix, repeated for every effect |

To recompute inclusion and conditional means, add `--beta-draws chain0.tsv.gz`. Its header must be `covariate`, `cell_type`, then `draw_0`, `draw_1` and subsequent consecutive draws. Each row is one effect on the identical ordered axes. With raw draws the statistics table may omit both `inclusion_probability` and `mean_nonzero`. If supplied, both are checked against recomputation. `--reference CELL_TYPE` validates that the named reference has zero posterior effect. Never combine different chains or fits in these tables.

### Read the decision

For each positive distinct inclusion probability, scCODA considers all effects at or above that candidate. It selects the lowest candidate whose mean of one minus the selected probabilities is strictly below the requested FDR. It rounds the applied threshold **down** to three decimal places and includes ties at the rounded threshold. If no candidate passes, it uses 1. A fully included effect may consequently survive even at a target FDR of zero. The reported FDR estimate belongs to the unrounded candidate.

The final parameter is the conditional signed mean for effects passing the threshold and zero otherwise. The original credible call tests whether the final parameter differs from zero. Opposite signed draws can cancel exactly and produce a false call even when the inclusion probability is one. An exact `±0.001` draw contributes to the denominator only. A NaN beta draw likewise counts in the denominator and cannot pass the cutoff.

For a baseline sample, the release normalizes the exponentiated intercepts across cell types and multiplies by the mean sample total. For each covariate it adds its selected effects to the intercepts, repeats that calculation, and reports the base-two log ratio to baseline. These are fitted expected counts for a unit change of one design column. The method preserves release overflow, undefined ratios and nonfinite outputs. Inspect the posterior and the fitted intercepts when the command reports them.

| Output | What to inspect |
| --- | --- |
| `results/effects.tsv` | Original effect order, sufficient statistics, selected parameter, credible call, expected counts and log2 fold change |
| `results/threshold.tsv` | Target FDR, unrounded candidate, FDR at that candidate, applied threshold and fallback flag |
| `WARNINGS.md` | Nonfinite values or a threshold fallback. SKIP3 asks for a readable completed input. FAIL2 identifies malformed, inconsistent or changed inputs. Retry with corrected files and a new output directory. |

**An unreportable HMC fit cannot support inference.** Keep its `run.json` beside the original `effect-statistics.tsv`. Java verifies the recorded SHA-256 and carries the `UNREPORTABLE FIT` warning into the effects output. It retains numerical results for diagnosis. Earlier fit reports with zero acceptance or a divergence flag for every retained draw receive the same warning. Rerun HMC with an appropriate step size and adaptation, compare independent chains and inspect acceptance and divergences. A standalone table has no accompanying chain-quality record.

The comparison uses the unmodified release's `CAResult.summary_prepare`, `complete_alpha_df`, `complete_beta_df` and `credible_effects`. Separate checks exercise the numerical edge cases and re-evaluate saved model posteriors at four FDRs through the statistics-only, draw and joint-input paths. [scCODA 0.1.9 release](https://pypi.org/project/scCODA/0.1.9/) · [Technical comparison](EFFECTS-COMPARISON.json) · [Fit a model](WORKFLOW.md)
