# Statistical workflows

Each example takes tab-separated input and writes to a fresh output directory. Run `java -jar omicsmatic-0.4.1.jar COMMAND --help` for options and table schemas. [Paper and tool catalog](literature/statistical-workflows/PUBLIC-STUDY-USES.md)

## Independent-effects meta-analysis with metafor

Supply harmonized effects and positive sampling variances. This example uses one row per study and the columns `study`, `yi` and `vi`. Use `--se SE` for standard errors or `--moderated-t T` to derive variance from a moderated statistic and the effect.

```sh
java -jar omicsmatic-0.4.1.jar metafor fit --input effects.tsv --study study --method REML --heterogeneity-ci true --out meta
```

Read estimates and confidence intervals in `coefficients.tsv`, heterogeneity in `model.tsv` and study contributions in `weights.tsv`. Use `--moderators` for numeric predictors, `--factors` and `--reference-levels` for categorical predictors, and `--group-by` to fit independent groups. Group like rows together before enabling `--contiguous-groups true`. Use `metafor fit-original` for a single original R fit.

## Multiple testing with qvalue

Supply the entire family of P values tested together. `estimate` writes q-values to `rows.tsv` and the fraction of true nulls to `pi0.tsv`. `pi0`, `lfdr` and `truncp` expose estimation of that fraction, local false discovery rates and rescaling by the largest observed P value. The optional `--id-column` preserves test identifiers. `--density-coordinates pre-4.4` selects the older R density coordinate convention.

```sh
java -jar omicsmatic-0.4.1.jar qvalue estimate --input tests.tsv --p-column p --id-column marker --out fdr
java -jar omicsmatic-0.4.1.jar qvalue empirical --input observed.tsv --stat-column stat --null permutations.tsv --out empirical
```

`empirical` expects larger statistics to be more extreme. It pools all numeric null columns by default. Set `--pool false` and provide matching null rows or columns for test-specific permutations. Square null matrices use columns. Matching R commands are `estimate-original`, `pi0-original`, `lfdr-original`, `truncp-original` and `empirical-original`. For `truncp-original`, install an edition that exports `qvalue_truncp`.

`gene-interactions` takes a group, gene and P-value column. Within each group it performs Bonferroni adjustment across a gene’s tests, selects the first minimum, and estimates q-values and local false discovery rates across genes. `selected.tsv` uses the local false discovery rate cutoff, which defaults to 0.25.

## Heatmaps with pheatmap and ComplexHeatmap

Both read a numeric matrix with unique row identifiers in the first column and unique column names. Java `draw` writes the SVG, display matrix, colors and axis orders. Each package’s `render-original` invokes R and produces a PDF. Set `--cluster-rows false --cluster-columns false` to preserve input order.

```sh
java -jar omicsmatic-0.4.1.jar pheatmap draw --matrix expression.tsv --scale row --out expression-heatmap
java -jar omicsmatic-0.4.1.jar complexheatmap draw --matrix effects-matrix.tsv --row-split row-groups.tsv --out grouped-heatmap
```

For pheatmap, custom colors and breaks are separate files with one color or value per line. `prepare-composition` takes a neighborhood-by-cell-type count table for one group, calculates column proportions and scales each column by its range. The P040 display uses the resulting `matrix.tsv`, `--palette p040` and clustering disabled on both axes.

For ComplexHeatmap, split tables have `id` and `group` columns. An explicit order file lists one ID per line. A color table contains numeric `value` and hex `color` columns.

- `prepare-correlations` takes the columns `assay`, `dx`, `ID`, `estimate`, `FDR` and `crossDis_cat`, with a required `--assay`. Pairwise Spearman correlations use common non-shared genes. Undefined values remain in `raw.tsv` and appear as zero in the display matrix.
- `prepare-celltypes` reads `cell_id`, `phenotype`, `patient`, `group`, `area`, `neighbors` and marker columns. It gives each phenotype equal weight when standardizing the marker means. A directed edge table can supply neighbor counts.
- `prepare-pseudotime` takes a genes-by-cells matrix and a two-column `id` and `pseudotime` table for one preselected lineage. It calls R smoothing splines and can call the R seriation package. Inspect `matrix.tsv`, `times.tsv` and `row-order.txt`.

## Differential expression with MAST

`fit-original` runs MAST on a gene-by-cell assay and cell metadata with the same cell IDs as the assay columns. Supply the factor reference, model covariates and tested coefficient. The default log-scale input must preserve zeros. `--scale counts` applies log2(1 + count) to raw counts.

```sh
java -jar omicsmatic-0.4.1.jar mast fit-original --assay genes-by-cells.tsv --cells cells.tsv --covariates group,age --factors group --reference-levels group=control --test groupcase --out mast-fit
java -jar omicsmatic-0.4.1.jar mast markers-original --object prepared.rds --ident-1 cases --ident-2 controls --out markers
```

`markers-original` calls Seurat FindMarkers with MAST on a prepared R object. Use `--expected-seurat` and `--expected-version` to check each package. Java `mast concordance` compares two previously fitted result tables by gene and cell type. It requires the same contrast direction, both adjusted P values below 0.01 and both effects of the same sign with absolute magnitude above log2(1.2). The output records concordant, opposite-sign, below-threshold and unassessed pairs.

## Mixed models with lme4 and lmerTest

Java `lme4 fit` fits Gaussian or binomial random-intercept models. The Gaussian default is restricted maximum likelihood. Set `--reml false` for maximum likelihood. For Gaussian fixed effects, `--df-method satterthwaite` calculates denominator degrees of freedom and associated P values. The binomial default uses a Laplace approximation. Set `--n-agq` to select a higher quadrature order.

```sh
java -jar omicsmatic-0.4.1.jar lme4 fit --input measurements.tsv --family gaussian --formula "score ~ exposure + (1 | donor)" --df-method satterthwaite --out mixed
```

`fitted.tsv` identifies retained input rows and gives conditional fitted values and residuals. For original lme4 optimizers, crossed groups or random slopes, use `fit-original`. To request lmerTest inference there, install lmerTest in the selected R library and pass `--df-method satterthwaite`. [R007 models and intervals](literature/statistical-workflows/R007.md)

To report two-sided Gaussian confidence intervals, pass `--interval-method residual-t` or `--interval-method satterthwaite` with an optional `--conf-level 0.95`. The result table gives the degrees of freedom used for each interval. `lme4 plot-model` fits the same Gaussian model and writes `forest.svg` and `forest.tsv`. Supply `--terms` for a specific top-to-bottom plot order.

```sh
java -jar omicsmatic-0.4.1.jar lme4 plot-model --input measurements.tsv --formula "score ~ exposure + (1 | donor)" --interval-method residual-t --out forest
```

`lme4 fit-original` also supports Poisson and negative-binomial counts. Gaussian original fits accept `--anova true` to export the single-model sequential test in `anova.tsv`.

## Additional study statistics

`study-stats` accepts one TSV and a named operation. Use `ranknorm` for inverse-normal scores within strata, `sumz` for weighted Stouffer tests, `pcor` for partial correlations and `simplem` for an effective number of tests. `ptdt` and `ptdt-summary` handle trio-level and published summary inputs. `auc-se`, `compare` and `fisher` provide AUC uncertainty, nested-model comparisons and two-sided exact tests. `enfusion` evaluates previously exported fusion-caller evidence by breakpoint and records each decision criterion in `events.tsv`. [Method details and worked examples](literature/statistical-workflows/NATIVE.md)

## Warnings and runtime setup

**SKIP3** means a required executable or package is unavailable. Read the diagnostic, install the named dependency in a permitted R library, and supply `--rscript PATH` and the applicable package release options. **FAIL2** means the input, settings or execution failed. Check the command’s error, `WARNINGS.md` and `analysis-status.json` where present, correct the reported issue, and retry with a fresh output directory. Successful analyses can also report omitted observations, skipped model groups or undefined estimates in `WARNINGS.md`. [Upstream runtime checks](literature/statistical-workflows/UPSTREAM.md)
