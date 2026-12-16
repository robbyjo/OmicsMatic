# R046 OptBinning comparison

The [PanGIAtlas notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/7_Trajectory_analysis/Genes2Genes_alignment_analysis_RQ1-v2.ipynb#L1252-L1260) has SHA-256 `966fd8dc1a3e8a38bb1b4df4a74987070fd4ab91f47e63a26bf9b625ede19957`. The checked [OptBinning 1.1.0 wheel](https://pypi.org/project/optbinning/1.1.0/#files) has SHA-256 `be45db09c3af16eb1ab7ac2b6bed234bec0dd0c5c8cb6d9911c36c7a984be849`. No study cell profiles are used.

Run from this directory using Python 3.14 with OptBinning 1.1.0, scikit-learn 1.10.0, NumPy 2.5.5 and OR-Tools 9.15.6755. Set the Java executable and JAR paths and choose new working and report paths. Do not disable Python assertions.

```sh
python -I -B verify.py --java "$JAVA" --jar "$JAR" --work test-r046 --receipt check-r046.json
```

The verifier computes independent fits using the original Python package, then runs each synthetic pair in Java and provider modes. It checks cell order, normalized times, split boundaries, counts, zero-based assignments, interval means and the optional 14-point grid. It also checks absence of partial scientific tables on missing-provider and duplicate-cell failures.

## Pilot results

| Synthetic pair | Cells in reference / query | Splits in reference / query |
|---|---:|---:|
| Independent skewed time vectors on different scales | 1,981 / 1,423 | 13 / 13 |
| Repeated values and almost constant query | 258 / 3 | 5 / 0 |
| Uniformly spaced times | 81 / 99 | 15 / 15 |
| Larger uniform and beta samples | 10,015 / 8,220 | 15 / 14 |

Each implementation matched all 90 cut points and all 22,080 cell assignments exactly. The maximum absolute interval-mean error was 8.89 × 10⁻¹⁶ or less. The no-split case produced one interval with a warning. The solver’s `model_data.py` and the [tagged source](https://github.com/guillermo-navas-palencia/optbinning/blob/e6d6435a8e59bdada37cc441282daa60f7f113bd/optbinning/binning/model_data.py#L330-L350) agree after line-ending normalization.

The pilot also exercised nine JUnit tests. During development, 13 of 97 evenly spaced cases initially disagreed with scikit-learn because of floating-point summation order after a split. Matching the right-child rotation resolved the differences across all 697 independent tree checks, including those 97 cases. The verifier keeps two evenly spaced regressions alongside the skewed, tied and larger fixtures. Other software versions or tied integer solutions can produce alternate endpoints. Check warnings before interpreting the cut points.
