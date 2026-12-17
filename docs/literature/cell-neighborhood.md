# Cell neighborhoods and group comparisons

[R008](https://doi.org/10.1038/s41588-025-02351-7) used ten-cell neighborhoods and ten clusters in a human lung tumor cohort. The [original pipeline](https://github.com/nolanlab/NeighborhoodCoordination/tree/d6e309c6404c00d26b80ee0bad72a3a36794ed33/Neighborhoods) uses nearest neighbors for the local features and MiniBatchKMeans for clustering. The three operations below can run separately.

## Input and runtime

Use one row per cell with the [same TSV fields as scimap](scimap.md). Each image is an independent sample for group comparisons. R008 used one region per patient in Figure 4d. Pooling repeated images from the same participant as independent replicates would invalidate the tests. Use a tab-separated group file with unique `image` and binary `group` (0 or 1) matching the data exactly.

Only **fit** needs Python. Install the verified packages in a permitted environment and provide the executable path. The original notebook leaves dependency versions open. This implementation pins scikit-learn to keep its estimator defaults explicit.

```sh
python -m pip install scikit-learn==1.10.0 numpy==2.5.5
java -jar omicsmatic-0.4.1.jar cell-neighborhood fit --cells cells.tsv --python /path/to/python --out fit
java -jar omicsmatic-0.4.1.jar cell-neighborhood compare --frequencies fit/frequencies.tsv --groups groups.tsv --out comparisons
java -jar omicsmatic-0.4.1.jar cell-neighborhood enrichment --assignments fit/assignments.tsv --groups groups.tsv --out enrichment
```

**If a command stops**, see WARNINGS.md and analysis-status.json. SKIP3 means restore a required file or provide the pinned Python environment. Where installation is prohibited, skip fit. The native Java comparisons can still run on existing tables. FAIL2 means correct the stated validation, runtime or estimation problem before retrying in a new directory.

## What each result measures

- **Fit** finds up to 20 candidate cells in each image and uses the first ten by distance, including the focal point. At least ten cells are required per image. Distance ties follow the pinned neighbor library and may depend on input order. Like the notebook, the code counts cell types in each window in first-observed column order and fits all images jointly with ten clusters and random state 0. It reports the nonzero counts in `windows.tsv`, labels in `assignments.tsv`, proportions in `frequencies.tsv` and prototype counts with log₂ enrichment in `centers.tsv`. Each prototype receives the pooled phenotype proportions as a pseudocount vector, is renormalized and is divided by those proportions before taking logs. Cluster numbers have no intrinsic biological interpretation. The study's manual names are not assigned.
- **Compare** accepts `image`, `neighborhood`, `frequency`. Include explicit zeros and all neighborhoods for every image. Frequencies must sum to one. `comparisons.tsv` reports two-sided Welch tests of raw proportions by default. Use `--variance pooled` for the notebook's equal-variance test.
- **Enrichment** accepts `image`, `cell`, `phenotype`, `neighborhood`. For each phenotype, add 0.001 to each overall or neighborhood-specific fraction and take log₂. The model predicts the neighborhood-specific value using the overall value, group and intercept. A sample with no cells in a neighborhood is omitted for that neighborhood. The coefficient represents group 1 relative to 0. `enrichment.tsv` gives the two-sided OLS group test, equivalent to a one-degree-of-freedom partial F test. Check the sample count and status for each row. Rank-deficient and degenerate models are flagged. Neither operation adjusts for multiple testing.

## Evidence

The [Figure 4 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12513832.1/41588_2025_2351_MOESM8_ESM.xlsx) provides 320 raw frequency observations for ten neighborhoods, 13 nonprogressors and 19 progressors. All ten Welch P values agreed within 6 × 10⁻¹⁴ with the deposited values. The pooled test matched none at tolerance 10⁻⁷. This supports Welch as the default without establishing the authors' original call. The published aggregate tables do not supply all cell coordinates and assignments needed for a cohort reconstruction.

The [verifier](cell-neighborhood/verify.py) also checks 1,200 synthetic cells across 20 images. It uses the original neighbor and normalization functions, compares every window, label, center and frequency, and checks 40 adjusted effects and P values against statsmodels. The regression notebook contains inconsistent variable names. The verifier supplies explicit aligned inputs to the documented model. It does not execute the whole notebook.

Place the workbook in `reference/fig4.xlsx`. Save [the identification notebook](https://raw.githubusercontent.com/nolanlab/NeighborhoodCoordination/d6e309c6404c00d26b80ee0bad72a3a36794ed33/Neighborhoods/Neighborhood%20Identification.ipynb) as `reference/identify.ipynb` and [the regression notebook](https://raw.githubusercontent.com/nolanlab/NeighborhoodCoordination/d6e309c6404c00d26b80ee0bad72a3a36794ed33/Neighborhoods/Cell%20Type%20Differential%20Enrichment.ipynb) as `reference/ols.ipynb`. The verifier checks all three hashes.

```sh
python -m pip install pandas==3.1.2 scipy==1.18.1 openpyxl==3.1.5 statsmodels==0.15.0
python -B docs/literature/cell-neighborhood/verify.py --java java --jar omicsmatic-0.4.1.jar --source reference --work new-check --receipt check.json
```
