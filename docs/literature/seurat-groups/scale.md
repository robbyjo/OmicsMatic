# Regress cell-level covariates and scale expression in Java

`seurat-groups scale` implements linear [Seurat ScaleData](https://satijalab.org/seurat/reference/scaledata) with an optional LogNormalize step. It can adjust expression for numeric scores, categorical batches or both. The Java command requires no R installation.

**Check the layer before running.** Supply expression on the scale you want to adjust. For raw RNA counts, add `--normalize log` to compute LogNormalize. Keep the original counts for count models. Before regression, check whether the covariates also encode the cell state or disease contrast you want to study.

## Choose an input

The following examples use a placeholder JAR filename and a fresh directory for each result.

```sh
java -jar omicsmatic.jar seurat-groups scale --expression normalized.tsv --metadata cell-cycle/scores.tsv --regress S.Score,G2M.Score --out cycle-adjusted
java -jar omicsmatic.jar seurat-groups scale --matrix matrix.mtx.gz --genes features.tsv.gz --cells barcodes.tsv.gz --feature-type "Gene Expression" --normalize log --features selected.tsv --metadata cells.tsv --regress S.Score,G2M.Score,percent.mt,nCount_RNA --out adjusted
java -jar omicsmatic.jar seurat-groups scale --expression normalized.tsv --metadata cells.tsv --regress depth,batch --factors batch --split-by donor --scale-max Inf --out by-donor
```

| Option | Format or effect |
| --- | --- |
| `--expression` | TSV with header `cell` then unique gene IDs. Each cell appears once. The first example consumes the scores from [cell-cycle scoring](../seurat-module/README.md). That scoring command reads genes in rows. The scaling command reads cells in rows. |
| `--matrix`, `--genes`, `--cells` | Gene-by-cell Matrix Market with headerless feature and barcode tables. Column one in the feature table is the exact gene ID. Duplicate coordinates are summed. For a mixed library, select the assay by its exact column-three type. |
| `--features` | Optional TSV with the single header `gene`. Supply each selected gene once in desired order. All input genes are selected by default. The output reserves the name `cell`. |
| `--normalize none\|log` | The default passes expression through. LogNormalize uses log1p(count × scale factor / cell total) across the assay **before** selecting genes. Default factor 10,000. Choose a positive integer up to 2,147,483,647. Supply nonnegative values with a positive total for each cell. |
| `--metadata` | TSV with a `cell` column and all requested covariates. Rows may be shuffled. The exact same unique cell IDs must occur in both inputs. Extra columns are ignored. |
| `--regress` | Comma-separated metadata fields. The model adds an intercept. Without this option no regression is fitted. |
| `--factors` | Comma-separated subset of the regressors. Each uses treatment coding with the first observed level in Java string sort order as reference. Values such as `01` and `1` are distinct. Confirm the baseline in `coefficients.tsv`. Other regressors must be finite numbers. |
| `--split-by` | A separate metadata column indicating independent populations. A single model with a batch term estimates a shared slope. Splitting fits separate models and computes scaling statistics within each population. Use an unconfounded design in every split. |
| `--center`, `--scale` | Both default to true. With centering, scale by the sample SD. Without centering, divide by the square root of the sum of squares divided by n−1. With scaling disabled the divisor is 1. |
| `--scale-max` | Default 10. Caps only the upper tail after the requested transformations, including when scaling is disabled. Use `Inf` for no cap. |
| `--use-umi true` | Requires nonnegative inputs, `--regress` and `--normalize none`. Within each gene and split subtract the minimum linear residual and take log1p before scaling. Coefficients always describe the original linear fit. |

For example, these metadata rows specify one factor, one continuous variable and a split label. Supply enough cells and variation for every fit.

```tsv
cell	depth	batch	donor
cell01	807	run2	d1
cell02	924	run1	d1
cell03	1026	run1	d1
cell04	1401	run2	d1
```

## Read the results and warnings

**Require exit 0 and check `analysis-status.json`.** On **SKIP3**, restore the named input. On **FAIL2**, check the input layer, cell membership, factor levels and model dimensions. Correct the error and retry in a new output directory. Failed analyses withhold result tables. Consult stderr and `WARNINGS.md` when present.

- `scaled.tsv` and `residuals.tsv` have one row per cell in original order. The latter contains the values immediately before centering and scaling, including any UMI transformation. Without regression it is the selected expression layer after optional normalization.
- `models.tsv` gives design rank and residual degrees of freedom. `coefficients.tsv` records each term per gene and split. Inspect rank-deficient models. Redundant terms have `NA` coefficients and the fitted projection uses the estimable columns. A saturated fit is refused.
- `statistics.tsv` reports the center, divisor and number of upper-tail clips. A zero divisor produces a zero row on the feature axis. A nonzero gene whose peak residual is at most 10⁻¹² of the original peak is marked `near_perfect`. Its scaled pattern can be dominated by rounding. Review those flags before PCA.
- `cells.tsv` links each fit to the original cell position. `manifest.yaml` includes settings, sizes and input checksums. Keep these files private when they contain sensitive identifiers or file paths.

The engine factors each design once with ordered Householder QR at relative rank tolerance 10⁻⁷. Residual scaling uses n−1 even when regressors are fitted. Unsplit unadjusted scaling uses the [5.6.0 dense raw-moment formula](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/src/data_manipulation.cpp). A nonfinite statistic or negative variance from cancellation stops the run. Verify extreme or nearly constant inputs. Each split requires at least two cells, positive residual degrees of freedom and two observed levels for each factor. Split output is restored by cell identity. The comparison uses independent within-split calls to avoid relabeling interleaved cells after concatenation.

This operation covers linear fits on a supplied matrix. SCTransform, Poisson and negative-binomial regression, automatic selection of assay variable features, and formula interactions lie outside this command. Use the original design and workflow when those choices matter. The selected matrices are dense in memory even for sparse input. Limit `--features` or increase `-Xmx` if capacity checks fail.

## Paper use and validation

[Seurat occurs in 46 papers](../catalog-20261224-r2/tool-uses.tsv). [P046](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668669/) describes S and G2/M adjustment with Seurat 5.4.0. [P182](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639091/) describes cell-cycle, mitochondrial expression and UMI covariates using Seurat v3. The columns shown above illustrate those choices. Verify the original score definition and technical measures, especially whether a mitochondrial value is a fraction, percentage or expression measure.

[P010](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893904/), [P192](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568758/), [P233](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461018/) and [R053](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) motivate scaling before dimensionality reduction. The catalog attributes [P160](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597827/) and [R040](https://pmc.ncbi.nlm.nih.gov/articles/PMC12999510/) details to supplementary methods. [P187](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/) supplies context for normalization before PCA. No unreported regression formula was assigned to those studies.

The controls use [Seurat 5.6.0](https://github.com/satijalab/seurat/blob/75dfa8603befe31505e6287d32dc86c607732bd6/R/preprocessing.R), SeuratObject 5.4.0 and R 4.6.1. They test software behavior. Historical editions and study cohorts have not been reanalysed. [Results](scale/RESULTS.json) record the version pins, numerical comparisons and tested scope.

| Control | Values compared |
| --- | ---: |
| Eight synthetic designs plus the bundled 80-cell PBMC matrix | 51,136 scaled and 51,136 pre-scaling values |
| Cell-cycle scoring followed by adjustment on synthetic expression | 168 scores, 84 phase labels, 12,600 adjusted values |
| [Archived original workflow](../seurat-workflow-development/VALIDATION.json) with numeric and factor regression | 7,680 scaled values |

For an offline check without R use the archived comparator. For the full set first generate the control directory using the original packages. Use an absolute Java path and new output directories.

```sh
python -B tools/literature/seurat_scale/archived.py --java /path/to/java --jar omicsmatic.jar --out archived-check
Rscript --vanilla tools/literature/seurat_scale/reference.R original-controls
python -B tools/literature/seurat_scale/check.py --java /path/to/java --jar omicsmatic.jar --controls original-controls --out java-comparison
```
