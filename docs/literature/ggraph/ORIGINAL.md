# Original ggraph rendering

The renderer runs R's ggraph 2.1.0. Each result includes a PDF, PNG or SVG, ordered node coordinates, and three tables from the actual ggplot build. The edge table links every sampled curve point to its original directed edge. Node text coordinates describe the label anchors. In the P100 style, ggrepel places the text during drawing, so the finished graphic also matters when comparing labels.

## Source and runtime

The original CRAN archive carries the MIT license with a notice naming Thomas Lin Pedersen. The archived release provides the highschool graph used as a software control. Its 70 anonymized vertices have 506 directed friendship nominations, including 243 from 1957 and 263 from 1958. Loading the original data from the tarball returned exactly the same R object as loading it from each of two independently installed prefixes. The full reference generation, source checksum and restoration command are recorded together. [CRAN release](https://cran.r-project.org/src/contrib/Archive/ggraph/ggraph_2.1.0.tar.gz) · [Reference readback](ORIGINAL-REFERENCES.json) · [Runtime verification](ORIGINAL-RUNTIME.json)

The Linux runtime uses R 4.2.3, igraph 2.0.3 and ggplot2 3.4.4. The lock includes the graphics devices, fonts distributed with the environment, compiled libraries and exact hashes of 144 conda-forge packages. A clean installation downloaded and verified every package before offline linking. Use the installation's own Rscript executable. The PNG, PDF and SVG tests ran on the same host, so their pixel checks apply to that host's font and graphics configuration. [Package lock](ORIGINAL-conda-linux-64.tsv)

```sh
python3 tools/literature/ggraph/original_runtime.py restore \
    "$PWD/ggraph-env" docs/literature/ggraph/ORIGINAL-conda-linux-64.tsv \
    "$PWD/ggraph-package-cache" /path/to/micromamba
"$PWD/ggraph-env/bin/Rscript" --vanilla -e 'packageVersion("ggraph")'
```

## Graph inputs and rendering

The `arc` and `link` styles take a TSV of node names headed `name` and an ordered edge TSV headed `from` and `to`. Both draw the original default edge, node point and text layers. Arc uses a linear layout by default. Link uses the igraph Fruchterman–Reingold layout. Supply `--layout manual --coordinates coordinates.tsv` to fix each node's position with a complete `name,x,y` TSV. The command matches coordinates by name and preserves the input graph's node order. [Command guide](WORKFLOW.md)

```sh
java -jar omicsmatic.jar ggraph render-original --style link \
    --nodes nodes.tsv --edges edges.tsv --seed 7 --format svg \
    --rscript "$PWD/ggraph-env/bin/Rscript" --out new-graph
```

The P032 Figure 3 style reproduces the author's linear directed arcs, gradient limits of −3 to 1.5, widths of 0.5–1.5, open 3 mm arrowheads, 6 mm circular caps and categorical node fills. Figure 4 adds assay linetypes and uses limits of −2.5 to 2.25, widths of 0.7–1.7, 4 mm arrowheads and 5 mm caps. Supply the original width measure after the paper's transformation. Missing and infinite widths pass through to R's scales and are reported. [Author analysis scripts](https://zenodo.org/records/13924126)

P100 Figure 4d uses the original igraph FR layout, edge widths mapped to importance, literal node fills and sizes, and Helvetica text labels placed by ggrepel. Mapping a column named `weight` to drawn width leaves the original unweighted FR calculation intact. The author notebook omitted a random seed. The workflow sets one explicitly for reproducible rendering, and records it along with R and package versions. [Author notebook](https://github.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/blob/85767ada483db0d326477b7b3d5d8d355426664b/single_cell_analysis/LAMs_Functional_analysis.ipynb) · [Study evidence](PAPERS.md)

## Independent comparison

The reference script constructs each ggplot from literal R layer calls. It uses the complete highschool graph for all eight cases and derives continuous and categorical aesthetics from its nomination years and counts solely to exercise the plot styles. Tests cover both normal layout defaults, a fixed seed, and a manually ordered coordinate table whose row order differs from the graph. All 4,465,120 fields matched across the layout, edge paths, node points and text anchors. The comparator decoded the PNGs and rasterized the vector figures. All 3,428,352 corresponding pixels matched. A vector file's metadata can vary while its drawing stays identical. [Literal R plots](../../../tools/literature/ggraph/original_figures.R) · [Complete comparator](../../../tools/literature/ggraph/original_compare.py) · [Numerical and drawing results](ORIGINAL-COMPARISON.json)

```sh
python3 -m pip install PyMuPDF==1.26.5
python3 tools/literature/ggraph/original_compare.py \
    --jar /path/to/omicsmatic.jar --rscript "$PWD/ggraph-env/bin/Rscript" \
    --reference tools/literature/ggraph/original_figures.R \
    --root "$PWD/new-comparison" --out "$PWD/ORIGINAL-COMPARISON.json"
```

The failure control supplies a color the original graphics device cannot draw and compares the literal R error against the packaged diagnostic. A second control requests a missing R executable. Successful figures retain upstream warnings, including guide or layer deprecation messages. [Diagnostic controls](ORIGINAL-DIAGNOSTICS.json)
