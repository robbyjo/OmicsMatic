# NumPy methods

| Command | Study use |
|---|---|
| `numpy gene-ld` | Compute counted and minor allele frequencies and signed within-gene dosage correlations for COAST-SS. [P204 inputs, outputs and study comparisons](P204.md) |
| `numpy polyfit` | Fit degree-one polynomials for cross-species age conversion and mouse aging analyses. [P007](P007.md) · [P009](P009.md) |

## Degree-one polynomial fitting

`numpy polyfit` fits an unweighted straight line separately for each named series. The first coefficient is the slope and the second is the intercept. This is the float64, degree-one operation used by the two aging studies. [NumPy 1.21 manual](https://numpy.org/doc/1.21/reference/generated/numpy.polyfit.html) · [NumPy 1.24 manual](https://numpy.org/doc/1.24/reference/generated/numpy.polyfit.html)

```sh
java -jar omicsmatic.jar numpy polyfit --input ages.tsv --reference-version 1.21.6 --out age-fit
```

Supply a tab-delimited file, optionally gzip-compressed, with the header `series`, `x`, `y`. Use plain decimal or scientific notation for finite numbers in both execution modes. Each row is one observation. Use the same series value for all points in a fit. The command preserves their input order and accepts interleaved series. For mouse clock validation, a point is one mouse’s median predicted age for one cell type. For cross-species age conversion, the paired ages come from a developmental-event model. Identify the paper’s predictor and response before fitting a line.

The fit scales both columns of the degree-one Vandermonde matrix, applies a singular value decomposition, discards singular values below the relative cutoff of the number of rows times float64 epsilon, and rescales the coefficients. The selected reference version is recorded in the manifest. Supported labels are 1.21.6, 1.22.4 and 1.24.4. The P009 paper and its released environment list different versions.

`fits.tsv` contains one row per series. Its `rank` and `singular_1` and `singular_2` columns describe the scaled design. An empty second singular value means there was only one observation. The residual sum of squares is available for full-rank, overdetermined fits. Empty residual fields distinguish an unavailable sum from a measured zero.

## Running the original release

If NumPy is missing, install the paper’s release in a compatible isolated Python environment, for example with `python -m pip install "numpy==1.21.6"`. Pass the Python executable from the intended NumPy installation when comparing against a historical release or a BLAS-specific result. The command verifies the installed version, records the reported LAPACK libraries in `runtime.json`, and runs `numpy.polyfit(x, y, 1, full=True)` separately for each series.

```sh
java -jar omicsmatic.jar numpy polyfit --input ages.tsv --reference-version 1.21.6 \
  --python /path/to/numpy-1.21.6/bin/python --out original-age-fit
```

The packaged original option returned the same numerical results as direct NumPy for all 16 conditioning cases in each of three releases. Java selected the same ranks in all 48 comparisons and flagged all four ill-conditioned full-rank designs per release. At a predictor offset of 10¹⁴, the largest relative coefficient difference from NumPy 1.24.4 was 0.684%. The run with the original interpreter matched that release exactly. [Case-level comparisons](CONDITIONING.json) · [Reproduction script](../../../tools/literature/numpy/compare_conditioning.py)

## Warnings and recovery

- **Ill-conditioned fit** means the scaled design still has full rank, but its condition number is at least 1/√ε (about 67 million in float64). At this scale two SVD implementations can produce measurably different coefficients. Check the units and predictor range. Use the original interpreter when comparing coefficients with the historical analysis.
- **RankWarning** means the data identify fewer than two independent coefficients. The command returns the minimum-norm solution for the scaled design. Check the range of the predictor before interpreting the slope.
- **Nonfinite coefficients** can follow a NaN or infinite response. The fit retains its design rank and reports undefined coefficients. Check the source data and declare any exclusion rule before repeating the analysis.
- **Exit 2** identifies malformed data or a fit that failed, including a zero-scale predictor. The diagnostic names the affected series. Check its predictor values, units and file layout, then use a new output directory.
- **Exit 3** identifies a missing input, unavailable interpreter or mismatched NumPy version. Restore the stated file or pass an interpreter with the named release installed, then use a new output directory.

The catalog lists ten NumPy article attributions and a separate use in P011’s released software. The line-fitting command covers a specific operation shared by P007 and P009. [Article roles](../numerical-package-review/README.md) · [P011 released-code inventory](../destruct/COMPANION-TOOLS.md)

## Comparisons with published studies

Across two reconstructed event grids for four ape species and the human control (20,000 points), the ten Java line fits agreed with NumPy within 4.18 × 10⁻¹⁴ per coefficient. All 28 published ape age corrections agreed with the digitized figure within 0.024 years. Exact conversion inputs are missing, and the two grid reconstructions differed from the table by up to 12.005 and 0.992 years. [Data, limits and reproduction](P007.md)

For 360 plotted mouse medians across 18 cell types, the Java slopes and intercepts agreed with three original NumPy releases within 3.34 × 10⁻¹⁶ and 8.89 × 10⁻¹⁵ months, respectively. All 18 printed correlations agreed at figure precision. Replaying the authors’ held-out T-cell clock on 1,042 cells from 20 mice independently reproduced the displayed mouse medians within 0.000738 months. The separate coordinate-permutation role remains pending. [Figure, clock inputs and reproduction](P009.md)
