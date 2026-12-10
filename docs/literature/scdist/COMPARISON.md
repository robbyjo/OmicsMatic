# Comparing condition and cell-type distances

`scdist compare-original` estimates the size of a condition effect within each cell type and the distances between pairs of cell types. It calls the internal `condition_v_celltype_distance()` function in scDist 1.1.5. The P046 study used the within-type model and signed gene rankings. The between-type comparison is an additional operation from the same release. [Upstream function](https://github.com/phillipnicol/scDist/blob/a198d22a2121474f5b0ebe53f2bd3c7d56fabb84/R/condition_v_celltype_distance.R)

Supply normalized genes by cells, with the first column named `gene`. Metadata begins with `cell` and can use a different row order. Each expression cell must have exactly one metadata row. The option `--expression-rds` accepts a trusted numeric matrix or sparse Matrix with named axes. The original package converts sparse input to a dense matrix. Size the R process for the full matrix and the temporary copies used by PCA.

```sh
java -jar omicsmatic-0.4.1.jar scdist compare-original \
  --expression normalized.tsv --metadata cells.tsv \
  --condition group --reference control --clusters cell_type \
  --random-effects sample_id --pcs 12 --min-cells 24 --seed 641 \
  --r-library /path/to/scdist/lib --out cell-type-comparison
```

The two stages use different settings in release 1.1.5. Each within-type condition fit uses the requested design, gene weights, PC count, truncation and minimum cell count. Each pairwise fit uses cell type as the fixed effect and carries forward the random intercepts. It uses the original defaults of 20 PCs, at least 20 cells, unweighted genes and no truncation. The source visits cell types in their first observed order for pairwise fits and consumes one random-number stream. Preserve input cell order and seed when comparing repeated runs.

| Output | Contents |
| --- | --- |
| `condition-distances.tsv` | One original posterior median per returned cell type, with the label used by the plotting layer. |
| `cell-type-distances.tsv` | The entire symmetric matrix in row order, including both directions and diagonal zeros. |
| `comparison-status.tsv` | One row per unordered pair and its inclusion in the source boxplot. The plot includes values above `1e-10` and reserves the label `condition`. |
| `comparison.rds` | The original R result, including its matrix and ggplot object. |
| `original.log`, `settings.tsv`, `design.tsv` | Upstream messages, settings and the mapping from metadata columns to model terms. |

**Check a zero between two different cell types before interpreting it.** The source can leave its initialized zero in the matrix after a caught pairwise error. `zero_or_failed_source_fit` records that ambiguity. Read `original.log` and check that the pair has enough cells and features to estimate 20 PCs. A diagonal zero is expected.

**SKIP3** means a dependency is unavailable. Install scDist 1.1.5 and tidyverse in the selected library and retry. **FAIL2** means the inputs or upstream run failed. Check cell IDs, effect columns, reference level and the original log, then retry in a fresh output directory. [Installation and input formats](ORIGINAL.md)

## Validation against the original R function

The public Seurat PBMC example supplies normalized expression for 230 genes in 80 cells and three identity classes. Both the unweighted and gene-weighted runs matched the original three-by-three distance matrix and both sets of plot coordinates exactly. In a 12-gene control the original pairwise procedure could not fit its default 20 PCs. It caught all three errors and returned zeros. All three pairs received the ambiguity warning. With one returned cell type, the upstream matrix lost its axis label. The adapter preserved its value, used the numeric position and reported that limitation. [Four direct comparisons](COMPARISON-QUALIFICATION.json)
