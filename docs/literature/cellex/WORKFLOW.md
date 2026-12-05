# CELLEX cell-type expression specificity

Use CELLEX to calculate gene-by-cell-type expression specificity from an annotated count matrix. The default workflow uses CELLEX 1.2.2 for preprocessing and the Java implementation of all four specificity estimators. The same command can run the entire original Python release for comparison. Once the summaries have been saved, Java can score them without Python. [Original release](https://github.com/perslab/CELLEX/tree/5b41b0505c734da42dc1b694b4f8aa46712ac9a8) · [Method](https://doi.org/10.7554/eLife.55851)

```sh
java -jar omicsmatic.jar cellex specificity --counts counts.mtx.gz --genes genes.tsv --cells cells.tsv --out specificity
java -jar omicsmatic.jar cellex prepare --counts counts.mtx.gz --genes genes.tsv --cells cells.tsv --out saved-summaries
java -jar omicsmatic.jar cellex score --summaries saved-summaries --out scores-from-summaries
```

### Inputs

| Input | Required contents |
|---|---|
| `--counts` | Coordinate Matrix Market, genes by cells, integer or real, with finite nonnegative entries. Use one-based coordinates. Duplicate coordinates are added. |
| `--genes` | UTF-8 TSV with one column named `gene_id`, one unique ID per matrix row, in row order. |
| `--cells` | UTF-8 TSV with columns `cell_id` and `cell_type`, one unique cell per matrix column, in column order. Join metadata to barcodes by identifier before writing this table. |

Plain and gzip-compressed files are accepted. Preserve gene identity and cell-type labels when preparing inputs. Different labels change the observed means, the shuffled-group summaries and the specificity ranks. All commands take a new output directory. [Adipose study preparation and label checks](P192.md)

### Engines and saved summaries

`cellex specificity --engine auto` and `--engine hybrid` run original preprocessing and Java scoring. `--engine original` runs the original preprocessing **and** its original `ESObject.compute()` function. The tested release uses float32 by default. Specify `--dtype float64` for an analysis performed at that precision. The preprocessing defaults are `--remove-non-expressed true`, `--normalize true` and `--anova true`. Use `false` only where the input and intended analysis justify that change. The original release filters unexpressed genes, library-normalizes and log-transforms counts, and retains genes with one-way ANOVA P < 10⁻⁵. Its empirical null uses a single cell-label permutation with NumPy seed 1. [Preprocessing and summary implementation](https://github.com/perslab/CELLEX/tree/5b41b0505c734da42dc1b694b4f8aa46712ac9a8/cellex)

`cellex prepare` saves ten compressed tables. These comprise the mean, sample variance, nonzero count and cell count for each observed and shuffled cell type, plus the overall mean and nonzero count for each gene. Keep the entire output directory with `run.json` and `manifest.yaml`. `cellex score` verifies the file checksums in an OmicsMatic preparation manifest. It reads the precision from the original preprocessing report. When using external summary tables in that schema without `run.json`, supply their precision explicitly with `--dtype float32` or `--dtype float64`. Ordered gene and cell-type axes must match throughout.

### Outputs

Both scoring routes produce 18 gzipped TSV files. Use `esmu.tsv.gz` for the aggregate specificity estimate and `essd.tsv.gz` for the population standard deviation across the four normalized method ranks. For each of `det`, `ep`, `ges` and `nsi`, the suffixes `.esw`, `.esw_null`, `.pvals` and `.esw_s` denote the observed weight, shuffled-label weight, empirical P value and normalized rank. The first field in each row is the gene ID. Subsequent columns follow the original cell-type axis.

The choice of arithmetic precision and normalization implementation can change GES ranks when a gene has nearly zero estimated expression outside its cell type. An independently evaluated raw-count Java candidate changed some final ESμ scores by approximately 0.25. The supported workflow retains the release’s Python preprocessing. Even the pinned, unmodified release can differ from some values in the authors’ historical regression files. [Per-table numerical comparisons](ORIGINAL.md) · [Native estimators](NATIVE-ESTIMATORS.json)

### Runtime and warnings

`specificity` and `prepare` require a compatible Python environment with CELLEX 1.2.2. The bridge checks all 28 upstream Python source files. Set `--python` to the environment’s executable or set `CELLEX_PYTHON`. The authorized Linux host already has a qualified private installation at `~/.local/opt/omicsmatic/cellex/1.2.2/bin/python`. To create another environment where installation is permitted, use the pinned requirements. [Tested requirements](../../../tools/literature/cellex/controls_requirements.txt) · [Runtime versions and source digest](ORIGINAL-RUNTIME.json)

```sh
python3.10 -m venv cellex-env
cellex-env/bin/python -m pip install -r tools/literature/cellex/controls_requirements.txt
cellex-env/bin/python -m pip check
```

| Outcome | Action |
|---|---|
| **SKIP3** with no analysis tables | Read `WARNINGS.md`. Supply the missing readable inputs, choose a writable directory, or point `--python` at the qualified environment. Original preprocessing expands the sparse matrix in memory and requires room for working copies. If installation is prohibited, skip raw-count analysis. Existing complete summaries remain usable with `cellex score`. |
| **FAIL2** with no analysis tables | Inspect the diagnostic and `original.log` if present. Correct matrix dimensions, negative/nonfinite counts, missing or repeated identifiers, misordered summary axes or an incompatible dtype. Restore a changed prepared file by its recorded hash or rerun `prepare`. |
| **ANALYSIS WARNINGS** with completed outputs | Inspect nonfinite counts by table in the manifest or original report. A cell type with too few observations, undefined variance or no nominally significant genes can yield nonfinite source results. Examine those entries before interpreting specificity. |

`manifest.yaml` records the effective engine and hashes. For the hybrid workflow, `run.json` describes the Python preprocessing step, whose mode is `summaries`. The final Java tables and their hashes appear in the manifest. [P192 public study comparison](P192.md)
