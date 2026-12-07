# Render a phylogeny with original ggtree 3.2.1

`ggtree render-original` runs the unchanged Bioconductor 3.14 release of Guangchuang Yu and colleagues’ ggtree. It reads a local tree, optional keyed annotations and a trait matrix, then saves the figure, node coordinates and ggplot layer data. P037 and P235 report ggtree 3.2.1. P041 names ggtree without a release. P235 prints “R v.1.4.2”. The tested R interpreter was 4.1.3, with ggplot2 3.3.5 and treeio 1.18.0. [Bioconductor source](https://bioconductor.org/packages/3.14/bioc/src/contrib/ggtree_3.2.1.tar.gz) · [Source revision](https://github.com/bioc/ggtree/tree/d3747e636fe1a6a9e09b56a3a3899208ebd05547) · [Runtime verification](ORIGINAL-RUNTIME.json)

```sh
java -jar "$OMICS_JAR" ggtree render-original \
  --rscript "$HOME/.local/opt/omicsmatic/ggtree/3.2.1/bin/Rscript" \
  --tree mammal.nwk --metadata traits.tsv \
  --tip-colour genus --tip-label display_name --format png --out mammal-figure
```

Use a single Newick or NEXUS tree with distinct tip labels. Gzip input is accepted. Specify `--tree-format beast` for a BEAST-annotated NEXUS tree to preserve fields such as posterior probability and height intervals in `nodes.tsv`. Automatic NEXUS import uses `ape::read.nexus` and warns if it detects such annotations. The tree and TSV inputs must be regular local files.

- `--layout rectangular|slanted|circular|fan` selects the original layout. Rectangular is the default. For a fan, `--open-angle` sets an opening in degrees. Original defaults use branch lengths, ladderize the tree and use `right=FALSE`. Set `--branch-length none` for a cladogram.
- Give a metadata TSV with its lookup key in the first column. A key named `node` joins numeric ggtree node IDs. Any other key joins tree labels. Other column names must be unique and distinct from fields already present in the tree. `--tip-colour FIELD` adds colored tip points. `--tip-label FIELD` adds text from that field. `--tip-labels true` displays original identifiers when no alternate label is specified. The basic tree has no text labels.
- `--heatmap MATRIX.tsv` calls the original `gheatmap`. The first column contains tip IDs and subsequent columns contain measurements or categories. Supply `--offset` in tree-coordinate units and `--width` as a fraction of total tree width. Source rows are ordered by the plotted taxa. Tips without observations retain their missing values. Their cells render with the original scale’s missing-value style.
- Choose `--format pdf|png|svg`. The default PDF figure is 10 by 8 inches. `--figure-width`, `--figure-height` and `--dpi` control the saved image. Large trees with labels may require a larger figure to read every label.
- `tree.FORMAT` is the saved plot. `nodes.tsv` contains source node and parent IDs, layout coordinates, labels and associated traits. `tree-layers.tsv` contains every built ggplot layer including colors and drawing coordinates. `heatmap.tsv` records original tile values and positions when requested. Coordinates in circular and fan figures precede ggplot’s polar transformation. `original-result.json` records the runtime versions, counts and warnings. `runtime.log` contains the original R messages.

Missing runtime components or files produce exit 3 with a recovery message. A malformed tree, duplicate annotation keys, an unknown aesthetic or more than one tree produces exit 2. The failed result directory contains the diagnostic; a successful figure is published only after the original renderer finishes.

## Install the qualified runtime

The tested Linux installation uses 140 conda-forge and Bioconda packages, plus the original Artistic-2.0 ggtree source installed using `R CMD INSTALL`. The lock file records the version, build, source URL and checksums for every package. The audited second installation recovered the same package inventory and passed the original layout check. [Frozen lock](../../../tools/literature/ggtree/original_packages.tsv) · [Runtime installer and audit](../../../tools/literature/ggtree/original_runtime.py)

Download the ggtree 3.2.1 source archive linked above or use the exact-generation restore command in the reference receipt, then run the installer from the repository root. It requires Python 3.11 or later and an existing Micromamba executable.

```sh
python3 tools/literature/ggtree/original_runtime.py restore \
  --prefix "$HOME/.local/opt/omicsmatic/ggtree/3.2.1" \
  --lock tools/literature/ggtree/original_packages.tsv \
  --cache "$PWD/ggtree-install-cache" --micromamba "$MICROMAMBA" \
  --source "$PWD/ggtree_3.2.1.tar.gz"
```

The installer verifies package bytes before the offline install and rejects an existing prefix. Supply `--rscript` to select the resulting interpreter. To use a separately installed source-matched library, pass `--r-library DIR`. [Source and reference generations](ORIGINAL-REFERENCES.json)

## Scientific controls

The geiger example archive contains the Vos primate supertree and 233 matched body-size values. The Darwin finch example contains 14 tips and five measured traits for 13 of them. These original comparisons exercise the complete tree, categorical and continuous color mappings, labels, and the actual partial heatmap. A separate control imports a 12-primate maximum-clade-credibility tree with Bayesian node annotations from a published tutorial posterior. Its reconstruction used BEAST2 2.6.7 TreeAnnotator with 10% burn-in, leaving 901 samples. The direct comparisons run the original R functions independently, then compare every node, layer and tile field with the packaged operation. PNG and SVG comparisons cover the entire files. The PDF comparison excludes the creation and modification timestamps. [Numerical and figure comparison](ORIGINAL-COMPARISON.json) · [Direct R expressions](../../../tools/literature/ggtree/original_figures.R) · [Comparison driver](../../../tools/literature/ggtree/original_compare.py) · [Published tutorial posterior](../treeannotator/ORIGINAL-REFERENCES.json)

A separate categorical heatmap uses the genus and specific epithet of the first 16 taxa in the geiger primate tree. It checks all 32 tile values and coordinates, the original discrete color assignments, and the complete rendered PNG against a direct call to `gheatmap`. [Categorical comparison](ORIGINAL-CATEGORICAL.json) · [Direct R expressions](../../../tools/literature/ggtree/original_categories.R)
