# Prepare single-cell RNA counts and request a Loupe export

**Licensed export remains pending.** Use `loupe-tools prepare` for the tested local preparation step. It needs neither LoupeR nor the 10x converter. Adding `--rscript` creates an R object with the open-source Matrix package. An RDS file cannot be opened as a Loupe file.

[P087](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649586/) reports generating a Loupe file with LoupeR 1.1.4 alongside a separate ShinyCell app. We confirmed the method paragraph against the [saved article record](visium-matrix/LOUPER-SOURCE-ROLES.json). The retrieved XML has a different whole-file hash, but the paragraph hash is unchanged. We found no mention of Loupe in the 72 R, R Markdown, Markdown and Python files checked in the [authors’ archive](https://zenodo.org/records/21997255). The two supported routes below use the published package interfaces. The exact study call and arguments are unknown.

## Prepare a count matrix

```sh
java -jar omicsmatic-0.4.1.jar loupe-tools prepare --matrix matrix.mtx.gz --features features.tsv.gz --barcodes barcodes.tsv.gz --clusters clusters.tsv --projections projections.tsv --out prepared --no-config --no-log
```

Keep the output directory new and private. Use plain UTF-8 or gzip with a `.gz` suffix. Both annotation files are optional. Use counts for one RNA assay and the original feature and cell order.

| Input | Required contents |
| --- | --- |
| `--matrix` | Feature rows, cell columns, one-based Matrix Market coordinate integer general. The legacy real general banner is also supported when all stored counts are exact positive integers. Omit zeros. Duplicate coordinates, fractions and values above 2,147,483,647 fail. |
| `--features` | Headerless TSV. Use unique feature IDs and gene names, optionally followed by a third field equal to Gene Expression. Use the same width throughout. |
| `--barcodes` | One unique cell ID per line without a header. Preserve prefixes and suffixes. Confirm barcode eligibility with the vendor before export. |
| `--clusters` | TSV headed by `barcode` plus one or more categorical columns. Literal labels such as `NA` and `007` are preserved. |
| `--projections` | TSV headed by `barcode`, followed by adjacent pairs of finite coordinates such as `UMAP_1` and `UMAP_2`. Use distinct projection names. |

Each annotation table must contain every matrix barcode exactly once. The command reorders by matching IDs. It never guesses which cells an unlabeled table describes. Example annotation rows for a two-cell matrix follow.

```tsv
barcode	lineage	group
AAACATACAACCAC-1	T cell	007
AAACATTGAGCTAC-1	Monocyte	NA
```

```tsv
barcode	UMAP_1	UMAP_2
AAACATTGAGCTAC-1	4.25	1.5
AAACATACAACCAC-1	-1	2.75
```

Inspect `cell-totals.tsv` for each barcode's sum and number of detected features. Review warnings about empty cells or repeated gene names. The command preserves the two feature columns in `features.tsv` and writes a plain integer `matrix.mtx`, `barcodes.tsv` and any reordered annotation files. Counts are unchanged. Grouping entries by cell reduces temporary memory and additional scans on large inputs.

Add `--rscript /absolute/path/to/Rscript` for a private `loupe-inputs.rds`. The list contains a sparse `count_mat` with feature IDs as row names and barcodes as column names, the same `feature_ids`, named `clusters` factors and two-column `projections`. The explicit ID convention prevents ambiguous or renamed symbols. A prepared list is distinct from a Seurat object.

## Export only with your own licensed runtime

**Skip this step unless authorized.** Check the [LoupeR 1.1.4 license](https://github.com/10XGenomics/loupeR/blob/fb9c6d1cddeeb6760d77c0c836a114f0e15c271a/LICENSE) and [10x license agreement](https://www.10xgenomics.com/products/loupe-browser/downloads/eula). Users supply their own eligible data, preconfigured LoupeR 1.1.4 installation and matching converter. Complete any required vendor setup privately. Use `--licensed yes` only when those requirements are met. This flag grants no rights and accepts no agreement. The command never calls setup, installs packages or runs Cell Ranger. If installation is prohibited or prerequisites are absent, skip export.

With a trusted serialized Seurat object, use the [Seurat interface](https://github.com/10XGenomics/loupeR/blob/v1.1.4/man/create_loupe_from_seurat.Rd). Only open RDS inputs from trusted sources. Verify the selected assay, reductions and labels in the original object.

```sh
java -jar omicsmatic-0.4.1.jar loupe-tools export --seurat atlas.rds --rscript /absolute/path/to/Rscript --converter /absolute/path/to/louper --licensed yes --out exported --no-config --no-log
```

For the [sparse matrix interface](https://github.com/10XGenomics/loupeR/blob/v1.1.4/man/create_loupe.Rd), replace `--seurat atlas.rds` with the same matrix and annotation arguments used for preparation. You can point them at the checked plain files in `prepared`. The command prepares the sparse object privately before calling the converter. The default timeout is 3,600 seconds. Use `--timeout` with a positive whole number of seconds to adjust it.

**Read `WARNINGS.md`, `analysis-status.json` and `manifest.yaml` first.** SKIP3 means supply the missing files, permitted R installation, required packages or privately configured licensed converter. FAIL2 means check input identifiers, dimensions, counts, coordinate pairs, runtime permissions or the timeout. Correct the problem before retrying in a fresh directory. Raw R output is suppressed to protect private information. Inspect any reported R warnings in a private R session. If export returns success, check `atlas.cloupe` in Loupe Browser. A successful return and a nonempty product cannot establish its internal validity.

## Independent preparation check

Use the [public PBMC3k archive](https://s3-us-west-2.amazonaws.com/10x.files/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz), Python 3.11 or newer, Java and R with Matrix. Supply actual executable paths to the [verification script](louper-export/verify.py).

```sh
python -B docs/literature/louper-export/verify.py --java /absolute/path/to/java --jar omicsmatic-0.4.1.jar --archive pbmc3k_filtered_gene_bc_matrices.tar.gz --rscript /absolute/path/to/Rscript --out comparison.json
```

The check used R 4.6.1 and Matrix 1.7.5. It compared all sparse dimensions, column offsets, row indices and values against the original measured data. The 32,738 features and 2,700 cells contained 2,286,884 nonzero entries totaling 6,390,631 counts. Two synthetic cluster columns and two synthetic projection pairs tested barcode reordering, including literal NA, leading zeros and non-ASCII labels. When the inherited locale cannot read UTF-8, the matrix reader requests a UTF-8 locale inside its R process only. If that fails, configure the locale or omit Rscript. The check excludes licensed execution and does not reproduce the P087 atlas.
