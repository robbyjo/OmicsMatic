# Draw and annotate a phylogenetic tree

Use `ggtree layout` to plot a rectangular tree directly in Java and inspect the coordinates that produced it. Use `ggtree render-original` to draw the tree with the Bioconductor package reported in the two versioned papers, **ggtree 3.2.1**. Both commands accept local files and write to a new output directory.

```sh
java -jar "$JAR" ggtree layout \
  --tree specimens.nwk --metadata specimens.tsv --tip-colour group \
  --tip-label display_name --heatmap traits.tsv --out annotated-tree

java -jar "$JAR" ggtree render-original \
  --tree dated.tree --tree-format beast --layout circular --format pdf \
  --rscript /path/to/Rscript --out dated-tree
```

### Inputs and outputs

- The native command accepts a single Newick tree, optionally gzip-compressed. The original renderer also reads NEXUS. Choose `--tree-format beast` for an annotated BEAST tree. Each tip needs a unique label.
- In the metadata TSV, put the tree label in the first column or use a first column named `node` for ape node IDs. Use distinct names for the annotation columns. The heatmap TSV has tip labels in its first column and one trait per subsequent column. Match identifiers to the tree before interpreting blank tiles. The Java metadata join warns about repeated keys and keeps the first matching row. The original adapter rejects repeated keys. Use unique keys for comparable runs. R determines a column’s type before matching labels, so a text code on an unmatched row can make numeric-looking codes categorical. The native command follows that rule. If every heatmap entry is missing, Java writes a transparent grid and a warning. Original ggtree 3.2.1 reports an empty colour palette for that input.
- For a rectangular plot, `--ladderize` and `--right` control ordering. Use `--branch-length none` for a cladogram. Preserve the source branch units when using lengths. An exceptionally long branch can compress the rest of the tree into a narrow region. Run a second plot with `--branch-length none` to inspect topology and keep the length-based output for quantitative interpretation. The original renderer also supports circular, fan and slanted layouts.
- Java writes an SVG with labeled colour and heatmap scales in `figure.svg`, `nodes.tsv`, `segments.tsv` and, when requested, `heatmap.tsv`. The original renderer writes `tree.pdf`, `tree.svg` or `tree.png`, together with node and layer tables. Open `analysis-status.json` for the exit state. The manifest records the inputs used for the analysis.

### Warnings and required actions

**SKIP3** indicates a missing input, R executable or required package. Restore the input or point `--rscript` at the R installation with ggtree 3.2.1. Use `--r-library` if the packages live in a separate directory. **FAIL2** indicates that processing failed. Read `WARNINGS.md` and the original runtime log when present. Correct the named tree, column or argument and retry with a fresh output directory. [Original runtime and restoration](ORIGINAL.md)

Direct calls to ggtree 3.2.1 and the packaged original command produced identical node and plotting-layer tables in seven comparisons. Five PNGs and one SVG matched byte for byte. The PDF differed only in its creation and modification timestamps. The controls included a 233-tip primate tree, a finch tree with measured traits, and an annotated primate BEAST tree. A separate check of 32 categorical tiles matched all 20 fill colours and the entire PNG. [Original comparisons](ORIGINAL-COMPARISON.json)

For paper-specific evidence and figure comparisons, see the study notes. The authors of P235 and P037 report version 3.2.1. P041 names ggtree in Supplementary Note 7 and gives no version. [Study evidence](PAPERS.md) · [Java implementation checks](NATIVE.md) · [Exact source locations](PAPERS-SOURCE-ROLES.json)
