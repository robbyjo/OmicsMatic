# Original SciPy correlation checks

The reference suite calls the published SciPy distributions on 27 pairs of synthetic vectors. It runs 88 Pearson and Spearman calls under 1.8.0 and 98 each under 1.10.0 and 1.10.1. The 284 calls produced 206 returned results and 78 expected exceptions. Another 36 calls cover whole-matrix axes, masked arrays and version-specific API behavior. Each source script, installed implementation and release archive is hash-identified. All environments used CPython 3.10.17 and NumPy 1.23.5 for this comparison. [Source distributions and wheels](ORIGINAL-SOURCES.json) · [Complete original results](ORIGINAL-CORRELATIONS.json)

**Warning for one-sided Pearson tests.** SciPy 1.10.0 uses the absolute value of the correlation to choose its tail probability. This can reverse the interpretation of a one-sided test for negative correlations. With three observations and `r = −0.9999999999999998`, the original `less` p-value was 0.9999999932921207 in 1.10.0 and 0.0000000067078793 in 1.10.1. Choose 1.10.0 when reproducing that exact runtime. For a directional test on new data, use a profile with the corrected one-sided calculation. All 98 corresponding statistics, warning categories, exception outcomes and NaN patterns agreed between the two patches. [Upstream issue 17795](https://github.com/scipy/scipy/issues/17795) · [1.10.0 source](https://github.com/scipy/scipy/blob/v1.10.0/scipy/stats/_stats_py.py) · [1.10.1 source](https://github.com/scipy/scipy/blob/v1.10.1/scipy/stats/_stats_py.py)

P234 describes its chromosome-wise expression correlation using Spearman and reports SciPy 1.10. Its authors' published environment specifies 1.10.1. P009 lists SciPy 1.8.0 and NumPy 1.21.6. It attributes Pearson correlations and confidence intervals to `scipy.stats.pearsonr`. The original 1.8.0 function returns the statistic and the two-sided p-value as a tuple. Retrieving a confidence interval from that result raises `AttributeError`. The later 1.10 functions provide a confidence-interval method. The authors’ composition notebook defines its own Fisher transformation and uses the Gaussian quantile from SciPy. Its whole-coronal notebook groups the measurements by age. The Pearson profile here covers the original coefficient and p-value. The study panel and notebook intervals have a separate validation. [P234](https://doi.org/10.1016/j.ajhg.2026.02.022) · [P009](https://doi.org/10.1038/s41586-024-08334-8) · [Authors’ composition notebook](https://github.com/sunericd/spatial_aging_clocks/blob/6fc8c3fb245d52b0c5b7abcc06e9d781d950169c/2B_cell_type_composition_analysis.ipynb) · [SciPy 1.8.0 Pearson documentation](https://docs.scipy.org/doc/scipy-1.8.0/reference/generated/scipy.stats.pearsonr.html)

A separate version check evaluated the 1,512 within-cluster pairs in the P234 whole-blood release. Both original SciPy patches produced identical 64-bit floating-point values for every Spearman coefficient and p-value. The inputs spanned 670 participants, 1,977 genes, 883 clusters and all 22 autosomes. [P234 patch comparison](ORIGINAL-P234-PATCH.json)

## Reading the tests

| Input | Observed upstream behavior |
| --- | --- |
| Two nonconstant observations | Pearson returns a signed unit correlation and p = 1. Spearman returns an approximately signed unit correlation and an undefined p-value. |
| One or zero observations | Pearson raises a length error. Spearman returns two NaNs. |
| Constant or nearly constant | A constant vector generally produces a warning and two NaNs. Pearson warns for the nearly constant fixture while returning finite answers. |
| Missing input to Pearson | For more than two observations, nonfinite values in the tested nonconstant pairs raise a finite-array error. The two-observation NaN case returns an undefined statistic and p = 1. |
| Spearman with omission | In the historical masked-data path, zero jointly valid observations return two NaNs. One raises an error. Two produce a defined statistic with undefined p. A series that becomes constant after excluding missing pairs can return zero correlation and p = 1. |
| Infinity in Spearman | A single infinity sign ranks as an endpoint under each tested policy. Both signs together can activate the original sum-based NaN detector. With omission, the tested mixed-infinity vector kept three of five observations. |
| Near-perfect Pearson | Stable scaling handles the tested magnitudes of 10²⁵⁰ and 10⁻²⁵⁰. A correlation close to ±1 can produce a small nonzero p-value. The six-observation fixture gives about 3.60 × 10⁻¹⁷. |
| True masked array | In these releases, `stats.spearmanr` read the masked element’s underlying value. Explicitly deleting that element gave the same answer as `stats.mstats.spearmanr`. For the control these correlations were −0.90 and −0.80, respectively. |

The native command operates on pairs of columns. The original API diagnostics also evaluate `spearmanr(axis=0)`, `axis=1`, `axis=None` with two arrays and the original matrix-wide missing-data rules. SciPy’s Spearman p-value is an asymptotic test using the Student-t distribution. Its documentation recommends considering permutation tests for smaller samples. [SciPy 1.10 Spearman documentation](https://docs.scipy.org/doc/scipy-1.10.0/reference/generated/scipy.stats.spearmanr.html)

The packaged CLI matched all 284 paired calls, including 78 original exceptions. The largest absolute differences were 1.11 × 10⁻¹⁶ for a coefficient and 6.66 × 10⁻¹⁶ for a p-value. The comparison also checks relative error for positive p-values below 10⁻⁶ and exact zero for a source p-value of zero. [Packaged comparison](ORIGINAL-COMPARISON.json)

## Repeating the original checks

From the repository root, run the same script in a separate environment for each SciPy release. The filenames, archive checksums and shared NumPy release are listed in the source receipt. Each run creates a fresh output directory containing small input tables and `results.json`.

```sh
python tools/literature/scipy/original_correlations.py --out controls-1.10.1
```

Use the Java distribution and the three original output directories for the packaged comparison.

```sh
python tools/literature/scipy/original_compare.py --jar omicsmatic.jar \
  --reference controls-1.8.0 controls-1.10.0 controls-1.10.1 --out comparison
```
