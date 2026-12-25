# Cell density on an existing embedding

Use `scanpy-tools embedding-density` to estimate the local density of cells at
their supplied coordinates. The Java command implements the two-dimensional
calculation in [Scanpy's embedding_density](https://scanpy.readthedocs.io/en/stable/generated/scanpy.tl.embedding_density.html).
It requires no Python runtime and leaves the input unchanged. Use
[`scanpy-tools --request`](SCANPY_CATALOG_INTEGRATION.md) for the separate upstream
workflow and its supported operations.

## Run

```sh
java -jar omicsmatic.jar scanpy-tools embedding-density --h5ad cells.h5ad --basis umap --groupby condition --out by-condition
java -jar omicsmatic.jar scanpy-tools embedding-density --coordinates coords.tsv --basis umap --out pooled
```

Replace the JAR name with the path to your build. Choose a new output
directory each time. Omit `--groupby` to pool all rows. To use the first
command, supply a categorical `obs` column named `condition` or substitute
your own column. Select the cells and embedding before running this command.
It does not calculate new coordinates, fit a model of differential cell
abundance or render a plot.

For the second command a minimal tab-delimited input is

```tsv
cell	UMAP1	UMAP2
c	0	1
d	1	3
a	0	2
b	5	0
```

The scaled densities in input order are approximately 0.67725, 0.25638, 1
and 0. To split a TSV into groups, add a column and pass its name with
`--groupby`. All other columns except `cell` are ordered dimensions.
The first occurrence of each distinct label assigns its code. To retain
unused groups or impose a particular order, add `--categories levels.tsv`
with a `category` header and one row per permitted group. Blank group fields
are unassigned. The literal label `NA` is an ordinary category. Both TSV
files may be compressed with gzip.

## Matching a Scanpy call

- The default `--profile 1.13.0` uses the bare basis key in `/obsm` first
  and falls back to `X_<basis>`. Profile `1.10.4` requires the prefixed
  key. Basis names are lowercased and `fa` maps to `draw_graph_fa`.
  For instance, use `--basis pca --components 10,3` for PCs 10 and 3.
- The default pair is `1,2`. Ordinary bases subtract one from the requested
  numbers. Diffusion maps use those numbers directly as zero-based indices,
  skipping the first column by default. Negative indices after this conversion
  count backwards from the end as in NumPy. Check the resolved columns in
  `params.json`, especially if a component is zero.
- Supply an AnnData file with an indexed `/obs` group and dense numeric
  `/obsm` datasets with one row per observation. Re-export legacy compound
  tables or unsupported encodings to this layout or TSV. Explicit categorical
  codes and levels preserve their order. For repeated plain strings the reader
  uses encounter order, which may differ from AnnData's natural sort. Use
  explicit categorical columns when codes or unused levels matter. Convert
  ordinary numeric labels to categorical values before analysis.
- Both input formats require unique nonblank cell identifiers and finite
  selected coordinates, even on rows without a group. Keep control characters
  out of labels. Check exact names before pooling cells.
- The estimator follows [SciPy's Gaussian KDE](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.gaussian_kde.html)
  with equal weights, unbiased sample covariance, Scott factor
  `n^(-1/6)` and evaluation at the observations, including the observation
  itself. The scaled value is `(raw - min) / (max - min)` **within each
  group**. Each cell pair is evaluated once with a triangular solve for the
  coordinates. Working memory is linear. Runtime grows with the sum of
  squared group sizes. Splitting a large group changes the estimate.

## Read the result and act on warnings

Check `analysis-status.json`, standard error and any `WARNINGS.md` before using
results. Input and output checksums are recorded in `manifest.yaml`.

| File | What to check |
| --- | --- |
| `density.tsv` | Cell IDs in the original order, group label, raw density, scaled density and status. |
| `groups.tsv` | Group code, label, size, bandwidth factor, raw extrema and fit status. The pooled label is empty. |
| `params.json` | Basis, actual embedding key, requested components and resolved columns, profile, covariate and intended observation key. Use `--key-added NAME` to override the default `<basis>_density[_<groupby>]`. |

**Compare concentrations within a group.** Two groups can each have a maximum
of 1 despite very different sample counts or raw densities. Scaled values
alone cannot establish changes in cell proportions.

| Status or exit | Action |
| --- | --- |
| `UNASSIGNED` | Restore missing group labels or exclude these rows from interpretation. Their scaled zero is the original initialized value. No KDE was evaluated for them. |
| `TOO_FEW`, `SINGULAR` | Check for unused categories, fewer than three cells, a repeated axis or collinear coordinates. The current profile warns and returns NaNs for that group. The older profile fails the run. |
| `CONSTANT` | The raw span is zero. No scaled estimate exists. |
| `UNSTABLE_RANGE`, `ILL_CONDITIONED` | Inspect raw values and coordinates. Rounding can control the ordering when the raw span or final covariance pivot is within 64 units in the last place of its reference scale. |
| `NO_RESULT` | No group yielded a stable estimate. Exit 0 with warnings can still carry this flag. Check the group table before proceeding. |
| `SKIP3` or `FAIL2` | Restore a missing file for exit 3. For exit 2 correct the indicated input, component, rank or output path. Retry in a new directory. Failed and skipped analyses admit no density tables. |

Java rejects exact lines in the supplied binary coordinates even if a
floating-point factorization would round a zero pivot above zero. A SciPy
build can therefore differ at the rank boundary. For symmetric points, even
distinct normalized values can come from roundoff alone. Do not interpret a
ranking in a flagged group as biological evidence.

## P048 and limits of replication

The [Nature article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11779626/)
reports `tl.embedding_density` on UMAP in the human and mouse single-cell
methods. Keep species, cell selections and annotation levels separate.
The paper also reports subset frequencies. Those require their own
denominators and sample-level counting.

**Original P048 densities remain unverified.** The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC11779626.1/41586_2024_8290_MOESM1_ESM.pdf),
[figure workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11779626.1/41586_2024_8290_MOESM2_ESM.xlsx)
and [GEO supplemental file list](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274229/suppl/filelist.txt)
did not establish the original cell coordinates and complete density call.
Figure 1 describes 43 patient samples (13 localized, 24 hormone-sensitive
and 6 castration-resistant). The [human GEO matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274229/matrix/GSE274229-GPL24676_series_matrix.txt.gz)
lists 44 biopsy libraries (13, 25, 6). A library and a patient sample can
represent different units. Reconcile the sample-to-library mapping before
aggregation. Do not discard a library merely to match the figure. Recover
the original cell IDs, coordinates, filters, grouping column and runtime
version to attempt replication. The default profile is a software choice.

## Reproduce the software checks

[Comparison results](scanpy-density/RESULTS.json) include package versions,
source hashes, per-case differences and the two rounding-sensitive scaling
controls. The test uses the reduced 700-cell PBMC dataset in the Scanpy
1.10.4 wheel. Only previously computed coordinates and annotations are
re-exported to current H5AD layout. The script checks the cell axis,
labels and both arrays after re-export. The example is unrelated to P048.

Use two isolated Python environments. For Python 3.12 install
`scanpy==1.10.4 scipy==1.14.1 numpy==1.26.4 anndata==0.10.9 pandas==2.2.3 h5py==3.12.1 matplotlib==3.9.3 scikit-learn==1.5.2 numba==0.60.0 umap-learn==0.5.7 zarr<3 setuptools<81`
with argument quoting appropriate to the shell. For Python 3.14 use the
[current requirements](../../examples/scanpy-workflow/runtime-versions.txt).
Run from the repository root with new output paths and the same JAR.

```sh
.venv-older/bin/python tools/literature/scanpy_density/compare.py --jar omicsmatic.jar --pbmc reduced.h5ad --export-pbmc --report older.json
.venv-current/bin/python tools/literature/scanpy_density/compare.py --jar omicsmatic.jar --pbmc reduced.h5ad --report current.json
```

Substitute the paths to your Python executables. Keep assertions enabled.
The reference checks cover grouped and pooled densities, a nondefault PCA
pair, missing labels, a basis name collision, diffusion maps, negative
indices, the force-directed alias, small and unused groups, rank loss
and symmetric coordinates. Absolute tolerance is 1e-10 for raw and stable
scaled values. The two near-tie controls retain both scaled vectors
without requiring the scaled order to agree.
