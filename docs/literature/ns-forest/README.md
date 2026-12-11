# NS-Forest marker selection in labeled single-cell data

Run `nsforest original` to identify marker combinations from a labeled expression matrix. Run `select` to repeat the downstream selection in Java from ranked forest features. Use `score` to evaluate a marker combination you already have. The `study` command reads the published human temporal cortex workbooks and compares original-run marker tables with the published lists. [Original workflow](UPSTREAM.md) · [Native operations](NATIVE.md) · [Temporal cortex study](PAPERS.md)

## Discover markers

Supply an AnnData file whose expression matrix and observation labels match the analysis you intend to run. The historical study exported the Seurat RNA assay’s normalized data separately for pediatric and adult nuclei. Set the number of worker processes to fit the machine you are using. The study script defaults to 30,000 trees for each cell type. The pinned upstream distribution defaults to 1,000. Record which engine, input cohort and options you used. [Study methods](https://doi.org/10.1038/s41588-024-01990-6) · [Author scripts](https://doi.org/10.5281/zenodo.13321265)

```sh
java -jar omicsmatic.jar nsforest original --input pediatric.h5ad \
  --cluster-column MTG_annotation_log_normalised --engine study --jobs 2 \
  --export-candidates --out pediatric-markers
```

The candidate export records the fitted forest’s ranked features and the expression values the Java selection needs. Marker selection compares the cells in a target cluster with all remaining labeled cells. Keep the comparison cells in the input when you restrict which target clusters to evaluate.

```sh
java -jar omicsmatic.jar nsforest select \
  --expression pediatric-markers/candidate-expression.tsv.gz \
  --ranks pediatric-markers/candidate-ranks.tsv --out pediatric-selected
```

## Score a supplied marker panel

Supply a table with columns `cluster` and `gene`, one row per member of each panel. The expression table starts with `cell_id` and `cluster`, followed by numeric gene columns. The command fits the original one-gene decision stumps to the labeled cells, combines the selected leaves and reports the confusion counts, positive predictive value and F-beta for each panel. These are in-sample scores on the supplied cohort.

```sh
java -jar omicsmatic.jar nsforest score --expression labeled-cells.tsv.gz \
  --panels published-panels.tsv --beta 0.5 --out panel-scores
```

Across the 28,026 pediatric and 28,026 adult nuclei reconstructed from the public expression object, Java and the original Script 15 function gave identical confusion counts for every published panel. All 74 pediatric and 75 adult F-beta scores matched the published workbook within 1e−12. The largest absolute difference was 9.44e−16. This comparison evaluates the published marker sets. The original-workflow checks document the genes, cells, clusters and forest size used to discover markers. [Panel comparison](PANEL-VALIDATION.json) · [Study expression and cohorts](STUDY-EXPRESSION.json) · [Original discovery runs](UPSTREAM.md)

## Read the temporal cortex study

```sh
java -jar omicsmatic.jar nsforest study --markers supplementary-data-5.xlsx \
  --counts supplementary-data-7.xlsx --binary-markers supplementary-data-8.xlsx \
  --out published-markers
```

Supplementary Data 5 reports 202 pediatric and 196 adult cell-type–gene pairs. A gene can mark multiple cell types. The published pediatric list has 74 scored panels and the adult list has 75. Add `--compare-pediatric` or `--compare-adult` with an original marker CSV to compare a new discovery run to the published results. [Published marker panels](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631765.1/41588_2024_1990_MOESM7_ESM.xlsx)

**Check the cohort and version.** The Methods report NS-Forest v2.0 and 4,865 nuclei per sample. Script 14 records 4,671. Five functions in Script 15 match the bodies in the pinned upstream 3.9 series, with study-specific defaults. The authors released their function definitions without the final invocation. [Source check](ARTICLE-SOURCE.json) · [Matching upstream revision](https://github.com/NLM-DIR/NSForest/tree/f0b7bb8cdde3b1f6c5822ba594a7c78e0a4d5c76)

**Warnings and recovery.** SKIP3 (exit 3) identifies a required input or dependency that is unavailable. Restore the input or select a Python environment with the required packages. If installation is unavailable, retain the skip. FAIL2 (exit 2) identifies an invalid input or failed run. Read the diagnostic, correct the reported problem and retry in a new output directory. The original method can legitimately return no markers for a cluster whose leading genes have no positive target median. Inspect the per-cluster status before interpreting an empty result.
