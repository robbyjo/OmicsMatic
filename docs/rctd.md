# Decompose spatial RNA counts with RCTD

Use `rctd` to fit cell-type mixtures to spatial transcriptomic spots using a labeled single-cell reference. The command runs the original `spacexr` 2.2.1 model. Choose `full` to estimate weights for every reference cell type at each fitted spot. Choose `doublet` for the original singlet, doublet and rejection decisions.

## Run a fit

```sh
java -jar omicsmatic.jar rctd \
  --edition 2.2.1 --mode full --cores 2 --seed 117 \
  --spatial-rds SpatialRNA.rds --reference-rds Reference.rds \
  --rscript /path/to/Rscript --out adrenal-fit
```

Each RDS must contain its original `spacexr` S4 object. Alternatively, supply integer counts with genes in rows and spots or single cells in columns. A TSV count matrix starts with a gene identifier column and a header of unique barcodes. For a sparse matrix, use Matrix Market format and provide headerless feature and barcode files in the exact matrix order. Each side independently accepts RDS, TSV or Matrix Market.

```sh
java -jar omicsmatic.jar rctd \
  --mode doublet --seed 117 --cores 2 \
  --spatial-counts spatial.mtx --spatial-format mtx \
  --spatial-features spatial-genes.txt --spatial-barcodes spots.txt \
  --coordinates coordinates.tsv \
  --reference-counts reference.tsv --cell-types labels.tsv \
  --rscript /path/to/Rscript --out doublet-fit
```

`coordinates.tsv` needs the tab-separated header `spot_id x y`. `labels.tsv` needs `cell_id cell_type`. Both must cover exactly the barcodes in their respective count matrix. Optional `--reference-umi` and `--spatial-umi` tables supply original UMI totals when the gene matrix contains a subset of genes. Use `--cell-type-levels` with one label per line when the reference has a specified factor order. Use `rctd --help` for model thresholds and runtime options.

## Read the results

| File under `results/` | Contents |
| --- | --- |
| `weights.tsv` | Original fitted weights for each spot and every reference cell type. Check row sums before using them as proportions. |
| `spot-status.tsv` | Every input spot and its fitted, filtered or classified status. |
| `classifications.tsv` | In doublet mode, the package's class assignments and confidence fields. |
| `two-type-weights.tsv` | In doublet mode, the pair-specific weights in the order supplied by the package. |
| `fitted.rds` | The original fitted object, including the full-precision values and model configuration. |
| `runtime.json` | R and package versions, supplied settings, seed, input and fitted populations, and observed weight-sum range. |

**Skipped or failed runs.** The parent output directory contains `WARNINGS.md` and the run manifest. Exit 3 means the required runtime was unavailable. Select an R installation that loads the original `spacexr` 2.2.1 package, `Matrix` and `jsonlite`, and pass its path with `--rscript`. Use `--r-library` for a separate R library. Exit 2 calls for checking the diagnostic and `rctd.log`, including integer counts, gene overlap, unique barcodes, coordinates and cell labels. Rerun in a fresh directory. A completed fit can still contain filtered or rejected spots. Check `spot-status.tsv` before interpreting any cell assignment.

On the original cerebellum example, 71 of 100 spots passed the original filters. The packaged run reproduced all 43 singlets, 11 certain doublets, 10 uncertain doublets and 7 rejections. [Packaged comparison](literature/rctd/VIGNETTE-PACKAGED.json)

The validated upstream revision and its public example inputs are recorded in the [runtime restoration guide](literature/rctd/RUNTIME.md) and [reference manifest](literature/rctd/VIGNETTE-REFERENCE-GCS.json). The authors of the adrenal atlas reported package version 2.2.1. Their deposited notebooks do not specify a Git revision. The mouse brain atlas used a modified optimizer, candidate selection and confidence rules. Its specific solver requires separate qualification. [Paper methods](literature/rctd/SOURCE-ROLES.json)
