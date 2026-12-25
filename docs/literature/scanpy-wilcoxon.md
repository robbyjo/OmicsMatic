# Rank single-cell markers with Wilcoxon tests

[Select markers after ranking](scanpy-marker-filter.md) using detection fractions or explicit fold-change and P-value cutoffs. The selection audit preserves the reason for each rejection.

Use `scanpy-tools wilcoxon` to rank genes in a prepared expression matrix. The native command runs in Java. The [existing Scanpy workflow](../../src/main/java/org/jlinalg/cli/ScanpyWorkflowCli.java) remains available for ordered operations on original AnnData objects.

**Choose the expression layer before running.** The default expects nonnegative, natural-log `log1p` expression. Do any library normalization and filtering upstream. Pass `--scale as-is` for a different transform, including signed residuals. This leaves the fold change unavailable. Exact numeric equality defines ties. Even rounding a stored expression matrix or changing the order of normalization operations can alter a rank.

**Use these results for exploratory cell markers.** Several cells can come from the same donor. For inference about independent individuals, use a replicate-aware design such as a donor-level pseudobulk analysis.

## Small example

Save the two blocks as tab-separated UTF-8 files. The first file, `expression.tsv`, lists genes in rows.

```tsv
gene	c1	c2	c3	c4	c5	c6
up	2	2	0	0	0	0
down	0	0	2	2	2	2
flat	0	0	0	0	0	0
```

The second file, `cells.tsv`, assigns each cell to a group.

```tsv
cell	group
c1	A
c2	A
c3	B
c4	B
c5	C
c6	C
```

```sh
java -jar omicsmatic-0.4.1.jar scanpy-tools wilcoxon --matrix expression.tsv --cells cells.tsv --group A --tie-correct true --top 1 --out markers
```

Open `markers/results/markers.tsv`. The top gene is `up`, with score 2.236068, raw p-value 0.0253473 and adjusted p-value 0.0380210. The adjustment includes all three genes, even though the command reports only one row. This tiny example demonstrates the arithmetic. Read the small-sample warning.

## Inputs and comparisons

- Dense TSV starts with `gene`, then one column per cell. Cell names must match the metadata exactly. Header order can differ. Both files must have unique identifiers.
- For sparse Matrix Market, add `--genes genes.tsv` with a `gene` column. Supply general coordinate data, real or integer, with one-based row and column indices in gene-file and cell-file order respectively. Unsorted entries are allowed. Repeated coordinates fail, including explicit zeros. Omitted entries are zero. The reader makes two passes, with primitive arrays for stored entries. The coordinate count must fit a Java array. Text inputs can be gzip compressed.
- `--group-by COLUMN` selects another metadata column. By default every group is compared with the rest. `--group A` limits reporting to A while keeping **all** other cells in the complement. `--reference B` reranks each selected non-B group against B alone. The value `rest` is reserved for the complement. Each target and any named reference need at least two cells.
- `--tie-correct true` enables the pooled tie variance adjustment. It is off by default. The test uses midranks, a two-sided normal tail and no continuity correction. A constant contrast returns score zero and p-value one. Use caution when either side has at most 25 cells.
- `--correction benjamini-hochberg` is the default. `bonferroni` is also available. Adjustment uses the complete gene family for each target. `--rankby-abs true` ranks by magnitude and preserves signs. `--top N` limits the rows after adjustment. Equal ranks retain input gene order. Scanpy can return a different order for ties. Omit the limit if it splits a tie.
- `--log-base 2` selects base-2 log1p. The default `--mean-in-log-space true` averages log expression in each population and then inverts that transform. With `false`, each value is back-transformed before averaging. Both modes report the base-2 log ratio after adding 1e-9 to each mean. The output columns `pct_nz_group` and `pct_nz_reference` are fractions between zero and one. The named reference uses that group's fraction. Scores and log fold changes follow Scanpy's float32 output precision. Raw and adjusted p-values retain double precision.

**If no result appears**, read `WARNINGS.md`, `analysis-status.json` and stderr. On `SKIP3`, restore the missing input or leave the analysis skipped. On `FAIL2`, check group sizes, identifiers, matrix dimensions, duplicate coordinates and transform settings. Retry with a new directory. An unavailable external Scanpy environment affects the original workflow and the optional comparison below. The native command needs no Python installation.

## Evidence and limits

The [catalog](catalog-20261224/tool-uses.tsv) records Scanpy in 26 papers. [P062](https://doi.org/10.1038/s41586-026-10964-z) and [P161](https://doi.org/10.1038/s41588-026-02665-0) report Wilcoxon marker comparisons and name Scanpy 1.10.4 and 1.9.1 respectively. [R046](https://doi.org/10.1038/s41586-024-07571-1) reports Wilcoxon ranking without a separate version for that step. No study-specific matrix, downstream gene-set filtering or donor-level result was reproduced here.

[Results and hashes](scanpy-wilcoxon/RESULTS.json) cover the original [1.9.1](https://github.com/scverse/scanpy/blob/1.9.1/scanpy/tools/_rank_genes_groups.py), [1.10.4](https://github.com/scverse/scanpy/blob/1.10.4/src/scanpy/tools/_rank_genes_groups.py) and [1.13.0](https://github.com/scverse/scanpy/blob/1.13.0/src/scanpy/tools/_rank_genes_groups.py) implementations. Each version checks the 240 archived gene-group pairs and 40 synthetic pair, complement and log-base comparisons. Version 1.13.0 also checks eight linear-mean results and 765 genes in the bundled reduced PBMC example, comparing 95 CD19+ B cells with 129 CD14+ monocytes. The PBMC control widens stored raw-layer values to float64 for both implementations. The comparisons reuse controls across versions and formats.

To repeat the checks, run from the repository root in a separate environment for each version. Use the Python and dependency versions in the results file. The generator reads the archived H5AD and bundled software fixture locally. The checker needs only Python's standard library and the Java package. Each destination must be new.

```sh
python tools/literature/scanpy_markers/reference.py --out reference
python tools/literature/scanpy_markers/compare.py --jar build/cli/omicsmatic-0.4.1.jar --reference reference --out checked
```

The [generator](../../tools/literature/scanpy_markers/reference.py) verifies the stored expression values by digest. Older releases can warn about a zero denominator for constant genes before assigning a zero score. The [checker](../../tools/literature/scanpy_markers/compare.py) requires finite outputs, complete keys, monotone scores, identical dense and sparse TSVs and identical adjusted p-value decisions below 0.05. It compares tied rows by group and gene. It also compares against the archived marker export independently of the fresh runs.
