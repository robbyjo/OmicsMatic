# CORNETO network plots

[R046, Oliver and colleagues](https://doi.org/10.1038/s41586-024-07571-1) studied inflammatory gut disease. Their [released LIANA+ notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/3.CausalPaths.ipynb#L679) plots signed causal network results with CORNETO 0.9.1a5. These commands start with **already fitted edges**. The native Java command aggregates repeated fits, exports the tables and writes Graphviz DOT. Install [Graphviz](https://graphviz.org/download/) where permitted for SVG and PDF. The graph and plot commands run independently of Python and the solver.

For the preceding stage, [prepare the signed prior and inspect omitted measurements](causal-fit.md). In R046 the authors' plot contains 39 original directed links and one post-fit TFF2 copy. Five printed rows include occurrence fractions. Never infer frequencies from the plot alone.

## Choose the input profile

```sh
java -jar omicsmatic.jar corneto graph --input signed.tsv --profile network --out graph
java -jar omicsmatic.jar corneto plot --input causalpath.csv --profile study \
  --dot /path/to/dot --out figure
java -jar omicsmatic.jar corneto plot --input fits.tsv --profile seeds \
  --dot /path/to/dot --timeout 300 --out ensemble
```

Use a new directory for each run. Supply tab-separated data, or comma-separated data with a `.csv` or `.csv.gz` suffix. The command accepts the unnamed leading CSV index from pandas. Include these headers in any order.

```csv
source,target,edge_pred_val,target_pred_val,source_pred_val,source_type,target_type,edge_type
A,B,1,-1,1,input,output,-1
B,C,-1,1,-1,output,unmeasured,1
```

* **network** takes the eight columns above and optional `occurrence`. Use it for ordinary networks, including data to which study-specific copies have already been added. Preserve row order, as later node declarations can change earlier attributes.
* **study** takes the notebook's aggregated table with `occurrence`. Supply the saved table **before** its TFF2 addition. This profile appends a TFF2 copy of each TFF3 source row, even if TFF2 already occurs.
* **seeds** takes the eight columns plus integer `seed`. Concatenate the 100 fitted tables before filtering. Each seed from 0 to 99 must appear at least once. Keep internal and leading underscores until the command runs. The command drops rows with an underscore anywhere in either endpoint, groups by all eight columns above, sorts in that column order and divides each group size by 100. Repeated rows within one seed count separately, so a value above one warrants review. The command then applies the same TFF2 copy convention as `study`.

Supply finite numbers and plain identifiers using ASCII letters, digits, underscores, spaces, dots, parentheses, plus, slash or hyphen. Remove surrounding spaces. Ports, HTML and embedded quotes are unsupported. Empty fields and common pandas missing tokens such as `NA`, `NaN` and `null` cause row exclusion. The seed grouping checks the eight selected columns. The other two profiles check the entire input row. Preserve a private source table for comparison with the exclusion counts.

## Read the graph

The plotting function drops endpoints beginning with an underscore. It omits an edge with either node prediction equal to zero unless the source type is `input_ligand`. Node predictions above zero are red with light coral fill. Negative nodes are blue with pale blue fill. Zero nodes are unfilled. Inputs use inverted triangles, input ligands use plain text, outputs use squares and other types use circles.

The arrow and its color encode different values. Negative `edge_type` uses a bar, and other types use an arrow. A nonzero type thickens the line. Positive `edge_pred_val` is red and negative is blue. The original plot converts both edge values to integers toward zero before comparing them. It compares node signs without rounding. Occurrence affects neither width nor color.

* `network.tsv` records the selected rows, occurrence if available and a `drawn` flag. In `study` and `seeds` the appended TFF2 rows are display copies. They do not represent additional fits.
* `nodes.tsv` and `edges.tsv` follow the notebook's export order. The tables retain non-dummy zero-sign rows even when the plot hides them. A name with inconsistent signs or types may have multiple entries. Check their order before interpreting a merged Graphviz node.
* `network.dot` contains the complete drawing instructions. `plot` also writes `network.svg`, `network.pdf`, `svg.log` and `pdf.log`. Both formats use the same `dot` executable, with a default 300-second limit per format. Fixed node size can make long labels overflow. Inspect both images and the renderer logs.

**SKIP3** means an input or requested renderer is unavailable. Restore the indicated file, install a permitted renderer, or use `graph` for DOT alone. **FAIL2** means the input, profile, graph or rendering failed. Read `WARNINGS.md`, fix the issue and retry in a fresh directory. Check `analysis-status.json` before using any result. An empty graph fails.

## Independent comparison

The [verifier](corneto/verify.py) uses Python 3.13 with pandas 2.3.3 in the tested setup. Put the following unmodified files in `SOURCE` and provide the same Graphviz executable for both paths.

* [3.CausalPaths.ipynb](https://raw.githubusercontent.com/Teichlab/PanGIAtlas/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/3.CausalPaths.ipynb)
* [CORNETO 0.9.1a5 wheel](https://pypi.org/project/corneto/0.9.1a5/#files) and [Python graphviz 0.20.1 wheel](https://pypi.org/project/graphviz/0.20.1/#files)

```sh
python -I -B docs/literature/corneto/verify.py --java /path/to/java --jar omicsmatic.jar \
  --source SOURCE --dot /path/to/dot --out comparison.json
```

The verifier checks the three source hashes before executing the original three rendering functions and the notebook's selected table operations. All four checks matched the original DOT, the SVG bytes under the same Graphviz 16.1.2 binary and the node and edge table values. Each run also produced a PDF. The comparison checks its file signature only.

| Input | Evidence and limits |
| --- | --- |
| Five rows printed in the notebook | Checked all 45 displayed fields against its HTML table. Five edges plotted. |
| Embedded notebook SVG | Reconstructed the visible topology and styles of 27 nodes and 40 directed edges, then checked those attributes after rendering. Placeholder values preserve the visible signs. The SVG cannot recover hidden rows or edge frequencies. |
| 100 simulated fit tables | Checked the original grouping, sorting, occurrence, copied rows, exported tables and sign filters. Six exported edges, five drawn. |
| Synthetic mixed signs | Checked missing entries, conflicting node declarations, dummy filtering, zero values, quoted identifiers and both arrow types. Six exported edges, five drawn. |

The notebook's embedded SVG identifies Graphviz 2.43.0. The [published environment](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/environment_full.yml) lists Graphviz 2.50.0. Layout and font metrics may vary across systems. The original fitted tables and numerical optimization were outside this comparison.
