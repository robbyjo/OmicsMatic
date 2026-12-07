# Native MAGMA.Celltyping inputs and combined enrichment results

## Prepare gene covariates and top-decile sets

```sh
java -jar omicsmatic.jar magma-celltyping prepare-covariates \
  --specificity human-specificity.tsv.gz --gene-map hgnc-to-entrez.tsv \
  --out human-cell-model
```

Supply a tab-separated human gene-by-cell-type specificity matrix. The first column is `hgnc_symbol`; subsequent columns hold cell types in the order of the original annotation level. For a hierarchical reference, run one level at a time. The map needs `hgnc_symbol` and `entrez` columns in original order. To export the published mapping from the installed R package:

```r
write.table(MAGMA.Celltyping::hgnc2entrez_orthogene, "hgnc-to-entrez.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)
```

The command bins positive entries independently in each cell type, using the type-7 quantiles and right-closed intervals of EWCE 1.16.0. Nonpositive entries receive bin zero. Tied cut points collapse. For a single distinct positive value, EWCE assigns the middle bin. The default is 40 bins for the gene-property analysis and 10 for the marker sets. The gene mapping follows the saved map order and retains the first symbol and then the first Entrez ID for duplicates. The original workflow requires at least 100 mapped genes.

Project users with bucket access can restore the exact Java-ready example and map. These two files have been verified by complete readback. [Reference manifest](NATIVE-REFERENCES.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/magma-celltyping/native-v1/hgnc-entrez-2.0.15.tsv#1796640407801507' hgnc-entrez-2.0.15.tsv
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/magma-celltyping/native-v1/AIBS-human-specificity.tsv#1796640532877306' AIBS-human-specificity.tsv
java -jar omicsmatic.jar magma-celltyping prepare-covariates \
  --specificity AIBS-human-specificity.tsv --gene-map hgnc-entrez-2.0.15.tsv --out aibs-cell-model
```

To preserve a precomputed annotation, substitute `--quantiles specificity-quantiles.tsv --deciles specificity-deciles.tsv` for `--specificity`. The matrices must have the same gene IDs and ordered cell types. The Java command accepts human gene symbols. For a mouse reference, the [original R adapter](ADAPTER.md) can perform the documented ortholog conversion.

- `gene-covariates.tsv` has an `entrez` column followed by the linear MAGMA covariates. The original version drops later cell-type columns whose names are duplicates when converted to uppercase.
- `top-decile.sets` has one space-delimited row per cell type, starting with the normalized label followed by the Entrez IDs in bin 10. A cell type can have an empty set after quantile breaks collapse. See `WARNINGS.md` for sparse columns and omitted genes.

The original R packages and Java were compared on the Allen Institute adult human middle temporal gyrus reference with six cell types. Starting from raw specificity or the saved bins produced identical covariate and set files, covering 12,415 mapped genes and 7,209 memberships. [Comparison](NATIVE-COMPARISON.json) · [Reproduction script](../../../tools/literature/magma-celltyping/native_compare.R)

## Combine adjusted results from the two P035 methods

```sh
java -jar omicsmatic.jar magma-celltyping combine-results \
  --magma STUDY-MAGMA.tsv --ewce STUDY-EWCE.tsv --out combined-cell-results
```

The tab-separated inputs use the header `stage, dataset, region, cell_class, cell_type, factor, fdr` (separated by tabs). Supply each method’s adjusted probability as `fdr`. The first six fields identify a result. `combined.tsv` reports the two component values and their arithmetic mean, following P035. Regions and cell classes remain part of the key even when the cell-type name appears elsewhere. A missing result remains visible with `NA` for the average. Repeated keys or probabilities outside [0, 1] fail. The published mean can differ slightly from a mean computed using separately rounded printed values. [Published-table comparison](NATIVE-STUDY.json) · [Paper](https://doi.org/10.1038/s41586-025-09820-3)

**Exit 3 (skipped)** identifies a missing input. Restore the file named in the warning and choose a new output directory.

**Exit 2 (failed)** identifies an invalid matrix, inadequate mapped-gene coverage, or invalid result pairs. Read the console message or `WARNINGS.md`, correct the inputs, and choose a new output directory.
