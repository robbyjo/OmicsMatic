# LTPI quantitative updating and trait selection

The native commands implement two numerical stages of the LTPI 1.0 release cited by P147. Both use named trait covariance tables. `ltpi quantitative` incorporates measured quantitative traits into existing binary-model estimates. `ltpi select` chooses auxiliary traits using their joint genetic covariance with a named target. Output scores are on the liability scale. [Archived source, Cue Hyunkyu Lee](https://doi.org/10.5281/zenodo.14531633) · [Publication](https://doi.org/10.1038/s41588-025-02370-4)

## Quantitative update

```sh
omicsmatic ltpi quantitative --con example/qinput.txt \
    --gencov example/genetic_covariance_con.txt --bout binary-output/result \
    --out quantitative-output
```

A quantitative TSV contains an `IID` column and one column per measured auxiliary trait. Each covariance TSV contains a trait-name header followed by numeric rows in the same order. The first genetic covariance column identifies the target. The command matches the remaining traits by name and accepts a different order in `--envcov`. Without an environmental matrix it uses a diagonal matrix with entries equal to one minus each genetic variance and reports that choice.

The binary prefix identifies two genuine LTPI files. The command joins `PREFIX.ltpi_scores.gz` to the quantitative rows by literal IID, then joins to `PREFIX.config_summary` by literal CONF. This preserves leading zeros. The configuration table supplies EG and G_SE. A missing G_SE receives the unweighted mean of the available configuration spreads, including configurations absent from the current sample set. If they are all missing, corresponding scores are NA.

For the observed auxiliary set *O* of each individual, the archived implementation computes

\[
\mathrm{LTPI}=\mathrm{EG}+\frac{\mathrm{G\_SE}}{\sqrt{G_{TT}}}
  G_{TO}\,(G_{OO}+E_{OO})^{-1} q_O.
\]

Java solves the linear system directly. The target's environmental cross-covariances do not enter this expression. Partially observed rows use their observed submatrix. Rows with no observed auxiliary measurements are omitted. The output `ltpi_scores.tsv` follows quantitative input order and contains IID, LTPI and CONF. The optional `--rint` flag saves the raw estimate as obs_LTPI and replaces LTPI with the standard normal quantile at (mean tie rank − 3/8)/(number of retained rows + 1/4). Missing raw scores retain NA and still count in that denominator. This is the quantitative model's internal transformation. [Source conditional update and model ranks](https://github.com/cuelee/LTPI/blob/e12c6ffd3fd447c34643485395babdc0db564619/framework/est_maxlikelihood.py)

The reader averages mirrored covariance entries that differ by at most 32 floating-point units at the scale of the entry or its marginal variances and rejects larger asymmetry. The implementation requires positive target genetic variance and an invertible observed-trait covariance block. Negative covariance eigenvalues are replaced with 10⁻⁹ for the quantitative stage, with a warning. Numerical differences are possible for nearly singular matrices. A separate difference can arise in well-conditioned matrices with a repeated eigenvalue within a correlated block. The source calls NumPy's general eigensolver and reconstructs the covariance even when it was already positive definite. Eigenvectors for a repeated eigenvalue may be nonorthogonal, which can change that reconstructed matrix. Java retains the symmetric covariance using its orthogonal eigenbasis and writes a warning. Use `ltpi quantitative-original` for the release's behavior in this case. The same binary configuration estimates are required when comparing two quantitative runs. The binary estimator samples from truncated distributions, so independently estimated EG and G_SE can change the downstream scores.

## Automated trait selection

```sh
omicsmatic ltpi select --gencov example/genetic_covariance_bin.txt \
    --pi trait_C --Q 3 --r2 0.001 --out selection-output
```

The source treats Q as the total number of traits including the target. At each step it chooses the remaining trait with the largest cumulative genetic R². The calculation uses the target genetic variance and the Moore–Penrose inverse of the auxiliary block. It includes both positive and negative associations. The source tries twelve shrinkage factors spanning 0.01 to 0.99, shrinking the covariance towards a diagonal matrix with the mean genetic variance. The native command returns the first factor whose full greedy trajectory lies in [0,1] and never decreases. Subsequent unused factors cannot change that result.

The retained prefix ends at the first increment that is less than or equal to `--r2`, including the first step. The reported COND is the base-10 logarithm of the condition number of the selected auxiliary covariance block. The source resolves equal criteria in input-column order and excludes labels contained within the target name. Java reports that substring exclusion. Floating-point differences can affect ordering at numerically indistinguishable R² values. [Source selection and stopping rules](https://github.com/cuelee/LTPI/blob/e12c6ffd3fd447c34643485395babdc0db564619/framework/r2_selection.py)

Outputs are `selected_traits.txt` in target-first order, `shrinkage_value.txt`, and `r2_summary.tsv` containing TID, R2 and COND. If no auxiliary passes the threshold, Java emits a target-only list, a header-only table and a warning. The original CLI completes without writing selection files in this case. Rank-deficient selection blocks use the source pseudoinverse cutoff of 10⁻¹⁵ times the leading singular value. The quantitative update requires an ordinary inverse.

## Reproducing the numerical checks

The verifier reads the author's archived example and the two output files from a genuine original binary run. It reuses those binary estimates for the source, Java and independent block-solve comparisons. Its separate controls exercise partially and wholly missing quantitative rows, unreported configuration spreads, reordered inputs, signed covariances, rank ties and a covariance whose ATSA trajectory requires stronger shrinkage. [Numerical verification driver](../../../tools/literature/ltpi/native_qualify.py) · [LTPI source license and attribution](https://github.com/cuelee/LTPI/blob/e12c6ffd3fd447c34643485395babdc0db564619/LICENSE)

The packaged commands reproduced the archived release in eight trait selections and eight of nine quantitative comparisons. The largest absolute difference across those sixteen cases was 3.56 × 10⁻¹⁵. In the ninth quantitative comparison, an equicorrelated block had a repeated eigenvalue. The two numerical conventions differed by as much as 0.34524 among 162 finite scores from 186 rows. An independent calculation reproduced both results using their respective eigenvector conventions. Across all 17 comparisons, Java differed from its independent numerical reference by at most 1.56 × 10⁻¹⁵. Three invalid-input controls verified errors for duplicate sample IDs, missing binary-result IDs and materially asymmetric covariance. The receipt includes the seven simulated binary inputs used to make the release example repeatable. [Numerical results](NATIVE-QUALIFICATION.json)
