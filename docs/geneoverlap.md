# GeneOverlap gene-set comparisons

Use `geneoverlap pair` or `geneoverlap matrix` to calculate intersection and union sizes, Jaccard similarity, a one-sided Fisher enrichment P value and a conditional maximum-likelihood odds ratio. The original command runs the selected Bioconductor package and can draw its heatmap. [GeneOverlap](https://bioconductor.org/packages/release/bioc/html/GeneOverlap.html)

```sh
java -jar omicsmatic.jar geneoverlap pair --sets-a module.tsv --sets-b markers.tsv --universe tested.tsv --out pair-result
java -jar omicsmatic.jar geneoverlap matrix --sets-a modules.tsv --sets-b signatures.tsv --genome-size 18485 --adjust BH --out matrix-result
java -jar omicsmatic.jar geneoverlap matrix --sets-a modules.tsv --universe tested.tsv --out module-pairs
java -jar omicsmatic.jar geneoverlap original --mode matrix --sets-a modules.tsv --sets-b signatures.tsv --genome-size 18485 --edition 1.34.0 --adjust BH --heatmap Jaccard --out r-result
```

## Inputs and background

Use UTF-8 tab-separated files with columns `set` and `gene`. Repeat the set name for each gene. Set names and identifiers retain case and first-occurrence order. Write `true` in an optional `missing` column for an R missing value. A set with all rows marked missing represents an empty set. An empty gene field and the literal identifier `NA` are valid when the marker is blank or false.

Supply the genes eligible for testing using `--universe` and a table with a `gene` column. The command counts distinct identifiers and checks that every input gene belongs to the background. Use `--genome-size` when only its size is known. The species presets are `mm9.gene` (23,000), `hg19.gene` (25,000) and `rn4.gene` (17,000). Omitting a background selects the original mouse default and produces a warning. An explicit size takes precedence over a species preset.

## Results

`overlaps.tsv` contains one row per tested pair, with counts in neither set, in A only, in B only and in both (the `intersection` column). `intersections.tsv` lists shared identifiers in A's input order. Positive infinite odds ratios appear as `Inf`.

Matrix rows come from A and columns from B. With one list, each unordered pair is tested once. Three sets A, B and C give rows A and B and columns B and C. The lower-left cell is padding, with P value 1 and other statistics 0. Only tested pairs enter the adjustment. The wide outputs are `counts.tsv`, `union-counts.tsv`, `jaccard.tsv`, `odds-ratios.tsv` and `p-values.tsv`. An explicit `--adjust` writes `adjusted-p-values.tsv`. Methods include BH, BY, Holm, Hochberg, Hommel and Bonferroni.

The brain study used GeneOverlap 1.34.0 for co-expression module similarity and amyloid signatures. The organoid study tested differentially expressed genes against psychiatric susceptibility lists. The gut atlas reports GeneOverlap 0.99.0 and a background of 18,485 genes. Exact-version execution requires a matching installation. [Brain study](https://doi.org/10.1038/s41588-024-01961-x) · [Organoid study](https://doi.org/10.1016/j.ajhg.2025.07.020) · [Gut atlas](https://doi.org/10.1038/s41586-024-07571-1)

**Warnings and errors.** Exit 3 identifies a missing input, runtime or requested edition. Install the named dependency or supply its path. Exit 2 identifies an invalid comparison or upstream failure. Read `WARNINGS.md`, correct the input or option and rerun in a new output directory. The manifest records options and input hashes. [Runtime and edition history](literature/geneoverlap/RUNTIME.md)
