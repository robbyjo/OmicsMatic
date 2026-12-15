# Drug2Cell expression scoring

`drug2cell score` calculates cell-level gene-set scores in Java. It accepts tabular expression or an AnnData H5AD file. `drug2cell original` invokes a separately installed Drug2Cell Python package. The project catalog records uses in three human single-cell papers. [Catalog](literature/catalog-20261215/tool-uses.tsv) · [Drug2Cell documentation](https://drug2cell.readthedocs.io/en/latest/)

```sh
java -jar omicsmatic.jar drug2cell score --h5ad cells.h5ad --sets panels.tsv --out panel-scores
java -jar omicsmatic.jar drug2cell score --expression cells.tsv --sets panels.tsv --method seurat --n-bins 25 --ctrl-size 50 --seed 123 --out corrected-scores
java -jar omicsmatic.jar drug2cell original --h5ad cells.h5ad --sets panels.tsv --python /path/to/python --edition 0.1.2 --out original-scores
```

### Inputs and outputs

Use the same expression values, row order, gene identifiers and set definitions for each comparison. Log-normalized expression is the authors’ usual input. The command scores the values you supply. An expression TSV starts with `cell`, followed by one numeric column per gene. `--dtype float32` selects single precision for TSV input. The default is float64. TSV input can be gzip-compressed.

The target table has `set` and `gene` columns with one membership per row. An optional `category` column describes nested target dictionaries. With `--categories A,B` the first selected category takes precedence if both define a set. Drug2Cell’s nested dictionary ordering can differ from the physical order of set names in the file. The native command reads `--sets` or a path supplied through `DRUG2CELL_TARGETS`. For the original package’s built-in library, use a permitted installation. Add `--export-sets true` to the original command to write a reusable `target-library.tsv`. [Runtime instructions](literature/drug2cell/RUNTIME.md)

H5AD input supports dense, CSR and CSC matrices, including empty sparse rows. The default matrix is `X`. Select `--layer NAME` or `--use-raw true` to score a different matrix. When raw is absent, the original behavior falls back to X and the command records a warning. Gene matching uses the axis of the selected matrix. The Java reader streams dense and CSR rows. For CSC it transposes the stored entries for row scoring and uses a temporary file if the in-memory conversion exceeds its budget.

The default `mean` score averages matching expression columns for each cell and set. `seurat` subtracts a control profile. It bins genes by average expression, samples a control group once per bin, and equally averages the control profiles of the bins represented by a set. The same seed and input precision matter when comparing control selection. Use `--seed` for a repeatable run.

- `scores.tsv` contains cells as rows and matched sets as columns. Labels retain the input cell order.
- `targets.tsv` lists the matched genes in expression-axis order. Repeated symbols in the H5AD gene axis represent separate contributing columns.
- The native command reports sets that lack a matching identifier in `unmatched-sets.tsv`. A set with some matching genes uses those genes as its denominator.
- The manifest records the selected matrix, input checksums, dimensions and scoring choices.

### Warnings and recovery

**SKIP3** indicates a missing input or runtime. Open `WARNINGS.md`, supply the named file or select an interpreter with the permitted original installation, and rerun to a fresh directory. **FAIL2** indicates an invalid input or analysis failure. Check the reported matrix, feature identifiers, category, option or row. Inspect any nonfinite scores or omitted sets before using results. [Numerical qualification](literature/drug2cell/QUALIFICATION.md) · [Original license](https://github.com/Teichlab/drug2cell/blob/main/LICENSE)
