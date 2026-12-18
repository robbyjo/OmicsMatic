# CellOracle scoring for the human skeletal atlas

[R021](https://www.nature.com/articles/s41586-024-08189-z) used [CellOracle 0.12.0](https://pypi.org/project/celloracle/0.12.0/) to compare simulated shifts with the progression of osteogenesis. The native commands cover the numerical operations in [notebooks F, G and H](https://github.com/Teichlab/skeletal_dev_atlas/tree/91630a160f2fb62bf7a1cec3df4643fb7e5ede46/celloracle). Start with an existing numerical embedding and shifts, or with published cluster scores. The command does not fit a regulatory network, generate perturbations, estimate diffusion pseudotime or reproduce clinical results.

**Inspect WARNINGS.md, analysis-status.json and the stage tables.** SKIP3 means restore readable inputs when authorized or skip. FAIL2 means review the indicated field, labels and file permissions before retrying in a new directory. NO_RESULT means no usable scores. A missing score must remain missing.

## Score supplied fields

```sh
java -jar "$JAR" celloracle score --cells shifts.tsv --details true --out scored
java -jar "$JAR" celloracle summarize --scores scored/scores.tsv --out summary
```

Use UTF-8 tab-separated input with the following exact column order.

```text
condition	cell	cluster	x	y	pseudotime	dx	dy	rx	ry
```

Give each _KO or _OE condition a contiguous block. Each cell or metacell needs a unique ID in its block. Repeat identical cells, order, coordinates, cluster and pseudotime for every block. Analyze different trajectories separately. The last four values are supplied two-dimensional shifts and corresponding randomized shifts. Use finite values on the original embedding scale. Resolve missing or infinite pseudotimes upstream.

* The global 40 by 40 grid extends each axis using the release's sequential 2.5% expansion. A degree-three polynomial ridge fit with an intercept and unit penalty maps pseudotime to it. Finite differences use grid index spacing, followed by square-root length normalization and scaling to mean unit norm.
* Each cluster uses 50 nearest cells with Gaussian smoothing 0.8 and a minimum simulation mass of 0.005. Ties at the neighbor boundary that could change the field require review. The calculation uses the raw weighted flow divided by the larger of one and its mass.
* The article describes a cross product. Notebook G invokes the release's inner product. This command follows the executed dot products with the reference gradient, digitizes retained grid times using ten bins and reports the arithmetic mean for each cluster. Both supplied and randomized scores appear in cluster-stats.tsv. Omitting --details avoids the potentially large grid.tsv.
* Groups with fewer than 50 cells, no grid support or a constant retained time range get NA with an explicit reason. The Java implementation refuses to reuse any previous cluster on a failed calculation.

## Summarize existing scores

Give --scores a wide TSV with header condition and unique cluster names. Use one row per condition and blank or NA for missing scores. row-stats.tsv and row-z.tsv describe each condition using sample standard deviations. Notebook H's quantity labelled entropy uses the log of the shifted values, not the log of normalized probabilities. It is undefined for a row with missing entries. Within each suffix, top.tsv reports up to five available scores per cluster in descending order. selection.tsv records ties, missingness and short groups. Ties use input order. selected-z.tsv contains column z scores over the selected union for each suffix in input order. The two modes remain separate. No plotting, hierarchical ordering or figure reconstruction is claimed.

## Verification and interpretation

**Warning about endpoint bins.** Do not assume that the highest pseudotime bin will have the same integer ID across independently fitted grids. The original release constructs floating-point edges with NumPy arange and can emit bin 10 as well as 0–9. In the reproducible comparison, the highest retained time for one cluster fell into bin 9 in Java and 10 in Python for all four conditions. All 5,472 bins agreed with the original digitizer when evaluated at the same fitted times. Every difference from the separate fits is retained in the report. The cluster means use raw scores and are independent of bin assignment.

Download the [published Figure 6b workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578895.1/41586_2024_8189_MOESM9_ESM.xls) as paper.xls and the CellOracle 0.12.0 wheel as celloracle.whl in a private directory. Check the exact sizes and hashes in [sources.json](celloracle/sources.json). The Java command has no Python dependency. The optional comparison requires a private Python environment with xlrd 2.0.2, pandas, NumPy, SciPy and scikit-learn. If installation is not permitted, skip the comparison.

```sh
D="$REPO/docs/literature/celloracle"
python -I -B "$D/extract.py" --workbook "$INPUTS/paper.xls" --out published.tsv
java -jar "$JAR" celloracle summarize --scores published.tsv --out published-summary
python -I -B "$D/verify.py" --jar "$JAR" --inputs "$INPUTS" --out comparison.json
```

[extract.py](celloracle/extract.py) accepts only this exact workbook, including its numeric strings. [check_summary.py](celloracle/check_summary.py) independently recalculates all five output tables, their labels, missingness and totals. [verify.py](celloracle/verify.py) also runs the numerical functions directly from the hash-verified wheel, using their original definitions without loading the entire interactive application. The checked environment used Python 3.14.10, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2 and scikit-learn 1.10.0. The release and the published workbook are separate checks.

| Input | Comparison |
| --- | --- |
| Published workbook | 988 conditions, 12 clusters, 11,704 observed values and 152 missing. The selected unions contain 44 KO and 41 OE entries. |
| Six-cluster comparison | CranialMes, SutureMes1, SutureMes2, HHIP+PreOB, Osteoblast and Osteocyte. The 30 KO slots have 24 distinct entries after deduplication and the 30 OE slots have 28. |
| Seeded numerical control | 156 cells, four conditions and two clusters. All grid memberships matched. Maximum absolute score difference 4.21 × 10⁻¹⁴ or less. All eight mean scores agreed within 8 × 10⁻¹⁷. The four endpoint differences above produced PASS_WITH_ENDPOINT_DIFFERENCES. |

The paper reports 485 detected transcription factors. The workbook contains 494 distinct paired labels. Do not silently discard nine labels or treat repeated top-five entries as distinct factors. The panel comparison is a column selection for checking summaries. It does not establish the published heatmap order, the historical network fit or the authors' unprovided per-cell shifts. Reproducing those steps would require the corresponding original intermediate data and analysis environment.
