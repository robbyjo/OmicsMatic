# AnnData matrices and atlas integration

The 250-paper review identified 29 AnnData uses in 16 papers. They include working with cell-by-marker measurements, joining datasets on shared genes, transposing to gene space, subsetting cells or features, preserving raw counts and preparing query genes in atlas order. Five commands run through the installed Python AnnData library. [Paper methods and public study comparisons](PUBLIC-STUDY-USES.md)

## Commands

Run `java -jar omicsmatic.jar anndata --help` for usage. In each example, supply the path of the installed JAR and choose a new output directory. `--python` selects an interpreter. `--expected-version` checks the installed AnnData release. A successful run writes `data.h5ad` and a machine-readable summary of the axes and stored annotations.

For example, a matrix headed `cell_id`, `CD3`, `CD8` and metadata headed `cell_id`, `x`, `y` can be converted and then subset with the following commands. Use tab-separated columns in both files. The cell IDs in `selected-cells.txt` determine output order.

```sh
java -jar omicsmatic.jar anndata create-original --matrix markers.tsv --obs cells.tsv --spatial-columns x,y --out markers-h5ad
java -jar omicsmatic.jar anndata subset-original --input markers-h5ad/data.h5ad --cells selected-cells.txt --out selected-h5ad
```

| Operation | Inputs and result |
| --- | --- |
| `create-original` | `--matrix markers.tsv --obs cells.tsv --obs-numeric x,y --spatial-columns x,y` constructs numeric X, joins metadata by cell ID and copies both coordinates into `obsm["spatial"]`. The first column of each TSV contains cell IDs. The matrix header determines feature order. |
| `roundtrip-original` | `--input cells.h5ad` reads and writes the annotated object using the selected AnnData release. |
| `concat-original` | `--inputs batches.tsv` reads a TSV with columns `key` and `path` and joins observations on the intersection of feature IDs. `--api modern` calls `anndata.concat`. `--api legacy` calls the instance method used in the lung-cancer notebook. With default options, the latter adds a batch column and suffixes observation IDs. Modern merging of variable annotations, unstructured annotations and pairwise matrices depends on `--merge`, `--uns-merge` and `--pairwise`. |
| `subset-original` | `--input cells.h5ad --cells cell-ids.txt --genes gene-ids.txt` selects in the order of the supplied lists. Each file has one exact ID per line and no header. Omit an axis to retain it. `--use-raw` selects from the expression values stored in raw/X and their own feature index. Ordinary variable selection preserves the raw feature axis. `--transpose` applies the selected release’s transpose to the resulting object. |
| `align-reference-original` | `--input query.h5ad --reference atlas.h5ad` reproduces the organoid notebook’s query alignment. It makes query feature names unique, keeps the intersection, pads missing reference genes with sparse zeros and writes columns in the reference order. The rebuilt object carries X, query obs, query obsm and a new var symbol column. Raw counts, layers and other slots are omitted by the notebook’s constructor. |

For large matrices, `subset-original --chunk-size N` streams X, each layer and raw/X along their compressed axis, or by rows for dense matrices. N limits the number of rows or columns per block. Other annotations, including pairwise graphs, are loaded into memory. `--p021-autosomal` uses the cortical study’s gene_type and gene_chrom predicate, keeps all cells by default and sets N to 500,000 unless overridden. The study used chromosome labels MT, X and Y. Datasets using other spellings need appropriately labeled annotations or an explicit feature list.

## Warnings and recovery

The exit code and `analysis-status.json` identify the outcome. A successful run with warnings still writes the result. Read `WARNINGS.md` for upstream warnings or an empty shared feature set before interpreting it.

**SKIP3** means the interpreter, dependency, requested version or input file was unavailable. Install AnnData in an allowed environment if needed (for example, `python -m pip install anndata==0.10.7`), then pass that environment’s Python executable and retry with a new output directory. **FAIL2** means the requested operation failed. Read `WARNINGS.md` for the failing input, identifier, option or operation. Failed and skipped runs contain no completed H5AD result.

The published workflows also used Scanpy, scVI, spatial readers, custom transformation code and separate annotation tools. The catalog attributes those steps to the corresponding tools. [AnnData concatenation semantics](https://anndata.readthedocs.io/en/stable/generated/anndata.concat.html) · [Public organoid notebook](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig5_disease_atlas/project_and_analyze.ipynb)
