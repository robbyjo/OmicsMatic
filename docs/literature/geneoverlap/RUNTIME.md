# GeneOverlap original R runtime

The `geneoverlap original` operation uses Bioconductor’s `newGeneOverlap`, `testGeneOverlap`, `newGOM` and their result accessors. The installed R package performs the one-sided Fisher test and returns R’s conditional maximum-likelihood odds ratio. [Bioconductor package and manual](https://bioconductor.org/packages/release/bioc/html/GeneOverlap.html)

| Requested edition | Runtime provenance |
| --- | --- |
| 1.34.0 | The edition reported by P085, Bioconductor 3.16 release commit `46aaefe2230508a29b3740baf21f713330898001`. Tested with R 4.6.2. |
| 0.99.0 | R046 reports this edition. Both accessible source histories start with 0.99.3. The original package overview also contains a static “0.99.0” description that persisted in later releases. An exact 0.99.0 executable has not been verified. If you request 0.99.0 and the selected library contains another version, the command returns status 3. |
| 0.99.3 | Earliest recovered Bioconductor revision `dd76c5f89539278f437fc63ce759eadfcec30860`. Select it explicitly for a historical comparison. Use R 4.1.3. The original package uses vector-valued conditions that recent R versions reject on multi-gene inputs. |
| 1.50.0 | Bioconductor 3.24 release commit `347939a15a37b1142d5aca428ccc183a50116e0b`. Tested with R 4.6.2. |

The source uses GPL-3. Its runtime dependencies include RColorBrewer and gplots. The adapter uses jsonlite to record runtime details. To install a historical edition into a private R library, use that release's source and the same R interpreter throughout. [Official source](https://git.bioconductor.org/packages/GeneOverlap) · [Author repository](https://github.com/shenlab-sinai/GeneOverlap) · [GeneOverlap reference manual](https://bioconductor.org/packages/release/bioc/manuals/GeneOverlap/man/GeneOverlap.pdf)

```sh
git clone https://git.bioconductor.org/packages/GeneOverlap
git -C GeneOverlap checkout --detach 46aaefe2230508a29b3740baf21f713330898001
mkdir -p R-library
Rscript --vanilla -e 'install.packages(c("gplots","RColorBrewer","jsonlite"),lib="R-library",repos="https://cloud.r-project.org")'
R_LIBS_USER="$PWD/R-library" R CMD INSTALL --library="$PWD/R-library" GeneOverlap
```

## Pair and matrix operations

```sh
java -jar omicsmatic.jar geneoverlap original --mode pair \
  --sets-a first.tsv --sets-b second.tsv --genome-size 18485 \
  --rscript /path/to/Rscript --library /path/to/R-library --edition 1.34.0 --out pair-result

java -jar omicsmatic.jar geneoverlap original --mode matrix \
  --sets-a signatures.tsv --sets-b reference-sets.tsv --genome-size 25000 \
  --adjust BH --heatmap Jaccard --library /path/to/R-library --out matrix-result
```

Each long-format TSV has `set` and `gene` columns. Group order follows first appearance; the original constructor removes repeated identifiers and R missing values while retaining the first occurrence. To represent an R missing value add the optional `missing` column and set it to `true`. With `false` or a blank missing flag, a gene named `NA` and the empty gene string are literal identifiers. A single `missing=true` row can represent an empty set. Pair mode takes exactly one group on each axis. Omitting the second axis in matrix mode requests self-comparison across two or more groups.

The module passes an explicit background size to the R constructor when supplied. With `--spec hg19.gene`, `mm9.gene` or `rn4.gene`, release backgrounds are 25,000, 23,000 and 17,000 respectively. Omitting both uses the original default of 23,000 mouse genes. A union larger than the selected universe is an input error. An odds ratio of infinity can occur for a valid boundary table.

`overlaps.tsv` contains tested pairs in source column-then-row order, including the four contingency counts, intersection and union sizes, odds ratio, Jaccard index and one-sided p-value. `intersections.tsv` lists the shared members in the original gene order. Matrix outputs are `counts.tsv` for intersection size, `union-counts.tsv` for union size, `p-values.tsv`, `odds-ratios.tsv` and `jaccard.tsv`. Self-comparisons use the first through penultimate set for rows and the second through final set for columns. Cells below the displayed diagonal retain the source’s empty-comparison placeholders. The tested-pair outputs omit these placeholders. A singleton row that R simplifies into a vector is written as one labeled TSV row.

`--adjust METHOD` writes `adjusted-p-values.tsv` using R’s `stats::p.adjust`. The comparison family contains the tested entries in the upper triangle of the displayed self matrix, or all entries in a rectangular comparison. `--heatmap odds.ratio|Jaccard` draws `heatmap.pdf` using the installed package’s `drawHeatmap`; the original function supports raw p-values or BH for figure annotations. `--cutoff` defaults to 0.05 and `--log-scale` defaults to false. The original drawing routine needs at least two displayed rows and columns. A graphics or input error returns status 2 and leaves the analysis outputs uncommitted. Runtime or edition problems return status 3, with the required action in the log.

## Reproduce the comparison

The public checker runs synthetic edge cases, rectangular and self matrices, heatmaps and the package’s own human embryonic stem cell histone-mark and RNA-seq demonstration. It compares every tested pair, matched gene, matrix entry and adjustment against an independent direct call to the installed release.

```sh
R_LIBS_USER=/path/to/R-library /path/to/Rscript --vanilla check_original.R /path/to/omicsmatic.jar new-comparison
```
