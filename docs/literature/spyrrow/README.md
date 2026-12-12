# Spyrrow cell-neighborhood communication

Use `spyrrow communication` to score ligand–receptor activity between pairs of cells in a spatial expression matrix. The Java command and the upstream Python adapter implement the communication function from Spyrrow 0.1. The P167 study used it on diffuse large B-cell lymphoma tissue. [Study comparison](P167.md) · [Paper](https://doi.org/10.1038/s41588-025-02353-5) · [Original code](https://github.com/liuyunho/Spyrrow/tree/18cf78611c22bfb5ea7a6373a9e1c0bb5bec9b77/spyrrow/commu)

## Run an analysis

Prepare three tab-delimited files. Each may be gzip-compressed.

| Input | Columns | Interpretation |
| --- | --- | --- |
| Expression | `cell`, then one column per gene | One row per cell. Values enter the calculation on the supplied scale. |
| Coordinates | `cell`, `x`, `y` | One position per expression cell, matched by identifier. Use a common coordinate system within each run. |
| Interactions | `ligand`, `receptor` | One row per directed pair. Symbols must match expression column names. Keep the source order. |

Cell IDs must be unique. Reserve `|` for separating cell IDs in the output and `:` for separating ligand and receptor names.

When different specimens have independent coordinates, run each specimen separately. Fields of view with registered global coordinates may share an analysis. Select the radius in the same units as the two coordinate columns.

```sh
python tools/literature/spyrrow_reference.py --out interactions.tsv

java -jar omicsmatic-0.4.1.jar spyrrow communication \
  --expression expression.tsv.gz --coordinates coordinates.tsv.gz \
  --interactions interactions.tsv --distance 200 --out specimen-scores
```

The example uses the original function’s neighborhood rule. For the graph represented in the released P167 score table, add `--graph p167` and use a new output directory. This Java mode includes each cell paired with itself and includes neighboring cells exactly on the cutoff. Its default radius is 200 global pixels. The original function excludes self-pairs and boundary pairs. With the default `--graph source`, omitting `--distance` uses the original function’s default of 0.04 in the input coordinate units. For original Python execution, add `--python /path/to/python` and choose a new output directory. [Dependencies and original module diagnostic](ORIGINAL.md)

For each ligand–receptor interaction, the A-to-B score is `sqrt(ligand expression in A × receptor expression in B)`. The reverse direction exchanges the cells. In the source graph, a row in `scores.tsv.gz` represents a distinct cell pair in expression row order with Euclidean distance strictly below the cutoff. The P167 graph uses the same score calculation for all admitted pairs. The first column is `cell_pair`.

| Column suffix | Value |
| --- | --- |
| `_a2b`, `_b2a` | Each named ligand–receptor interaction, in both directions |
| `_al`, `_ar` | Sum of activity across the partners of each ligand or receptor in the first cell |
| `_bl`, `_br` | Corresponding sums for the second cell |

The native writer streams these rows. The original Python function constructs a dense score table in memory. Native aggregate columns follow 64-bit CPython 3.10.5 with hash seed zero, also selected by the Python adapter. The historical study seed is unknown. Use complete column names and cell IDs for comparisons. [Software controls](ORIGINAL-CONTROLS.json)

## Interaction references

The exporter verifies the upstream file’s SHA-256 and preserves all 4,028 rows. Three rows contain the same HLA-E/CD94 pair, giving 4,026 distinct pairs. An offline export accepts `--input CellChatDB_cellphoneDB_iTALK.pickle`. A custom two-column TSV may be supplied directly to Java. [Reference hashes and overlap counts](REFERENCE.json)

To export the original iTALK human table, run the following command with base R and Python available. It preserves all six source columns, the original row order and all 17 missing receptor symbols, written as `NA`. The optional `--inputs SOURCE_DIR` uses local copies of the pinned source files.

```sh
python tools/literature/spyrrow_sources.py --italk-only --out italk-reference
python tools/literature/spyrrow_sources.py --out interaction-membership
```

The second command writes the complete iTALK table, the Spyrrow interaction TSV, per-row database flags in `membership.tsv`, and counts and source digests in `sources.json`. Among the 4,026 distinct Spyrrow pairs, 2,572 occur in the pinned iTALK resource and 1,975 in Spyrrow’s separate CellChat pair file. The CellPhoneDB v2.0.0 comparison maps UniProt accessions to published HGNC symbols, retains complex names, and reports both orientations and a receptor-flag-directed subset. Across the checked tables, 341 pairs have no exact match. The published combined file has no per-row provenance. [iTALK validation](ITALK-REFERENCE.json) · [CellPhoneDB v2.0.0](https://github.com/ventolab/cellphonedb-data/tree/v2.0.0) · [iTALK source](https://github.com/Coolgenome/iTALK/tree/6d9b3907f00004fcac9514d2726ad68d524a952b)

## Other uses in P167

The authors used `plot_cell_patch` to draw cell boundaries and `plot_RNA_on_cell` to overlay transcripts within selected cell states. Reproducing those panels requires polygon vertices and individual molecule coordinates registered to the same field of view, plus the authors’ cell labels, gene selections and colors. GEO lists polygons, transcript tables and field-of-view metadata for the six RNA slides. These plotting functions remain on the implementation list. [Study visualization methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597830/) · [GEO inputs](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE289194)

## Warnings and recovery

| Status | Action |
| --- | --- |
| Exit 3, skipped | Restore the named TSV, or provide a Python executable with the dependencies listed in the original-runner guide. The native engine requires Java. |
| Exit 2, failed | Read `WARNINGS.md` or the terminal diagnostic. Check identifiers, coordinate units, cutoff, valid expression products and output path. Retry in a new directory. |
| Completed with warnings | Check how many database rows matched expression columns and whether repeated gene names, nonfinite results or the default cutoff affected the result. |

A pair with a negative expression product has no real-valued score. An empty source graph produces an error. The P167 graph can score a singleton against itself. If cells are neighbors but no interaction matches both genes, the output contains pair IDs and a warning. Repeated gene columns use their first match. The manifest records input and output digests, engine, cutoff and completion status.
