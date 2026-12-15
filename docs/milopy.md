# milopy neighbourhood abundance analysis

Milo tests whether the abundance of overlapping cell neighbourhoods changes across biological samples. The `milopy` command supports the Python tool used by the human skeletal and gut atlases. It accepts an existing graph, computes neighbourhood membership and sample counts, and can run the original edgeR-based differential abundance model. The project also provides a separate [miloR integration](milo-tools.md). [Milopy documentation](https://milopy.readthedocs.io/en/latest/milopy_example.html)

## Run an original analysis

```text
java -jar omicsmatic.jar milopy original --edition 0.0.999 --python /path/to/milopy/bin/python --h5ad atlas.h5ad --neighbors-key scvi --stage da --sample-col sampleID --design "~ organ + tissue_fraction + cell_fraction_unified" --model-contrasts organCase-organOther --prop 0.05 --seed 42 --out organ-da
```

Supply the sample column, design and contrast for your own study. The coefficient names in the example require corresponding factor levels in the design. Use `--stage neighborhoods` to stop after graph refinement, or `--stage counts` to get the sample count matrix. The original runtime uses a Scanpy neighbourhood graph, the matching cell embedding and named attributes from the supplied H5AD. Keeping the graph, sample unit and study design together is essential. The gut atlas age and adult organ analyses used different sample identifiers. [Gut atlas](https://doi.org/10.1038/s41586-024-07571-1)

The [runtime guide](milopy-runtime.md) gives installation instructions, the source version checks and the model syntax supported by these revisions.

The original model requires a single design row for each sample. If one sample identifier spans several anatomical regions, preserve that diagnostic. A donor-by-region model changes the observational unit and should be reported separately. A sampled graph row with no neighbours also stops original refinement. If you exclude isolated cells, record the changed axes and donor totals alongside the original outcome.

The two qualified source snapshots report 0.0.999 and 0.1.1 internally. The older snapshot's distribution metadata says 0.0.99. Within 0.1.1 the authors changed how spatial FDR handles partial P-value results. The papers report versions without pinning Git commits. The 0.0.999 code uses the default neighbours object's embedding selection even when a custom graph key is given. The selected 0.1.1 code reads the custom key's embedding selection. [0.0.999 source](https://github.com/emdann/milopy/tree/876df3f97f0784a39f887f2df9d811a3cfdb2655) · [0.1.1 source](https://github.com/emdann/milopy/tree/296b5bfc3b3eabe801fc2641f4575dbbe8a7a447)

## Native Java graph and count commands

```text
java -jar omicsmatic.jar milopy neighborhoods --edition 0.1.1 --cells cells.tsv --embedding coordinates.tsv --connectivities connectivities.mtx --distances distances.mtx --precision float32 --prop 0.1 --seed 42 --out graph
java -jar omicsmatic.jar milopy counts --edition 0.1.1 --membership graph/membership.mtx --cells graph/cells.tsv --neighborhoods graph/neighborhoods.tsv --metadata annotations.tsv --cell-col barcode --sample-col donor --out counts
java -jar omicsmatic.jar milopy spatial-fdr --edition 0.1.1 --table neighborhood-pvalues.tsv --out weighted-fdr
```

| Input | Contents |
| --- | --- |
| `cells.tsv` | Unique cell IDs in matrix order, with header `cell`. |
| `coordinates.tsv` | First column `cell`, followed by the coordinates of the embedding used to build the graph. Cell IDs are joined to the graph order. Set `--precision float32` for a single-precision embedding; the default is `float64`. |
| Connectivity and distance matrices | Square Matrix Market coordinate matrices on the same ordered cells. For a directed graph, refinement uses outgoing neighbours and membership uses the columns of the refined centres. The kth distance is the maximum stored distance in each centre's row. |
| Membership matrix and neighbourhood list | Rows are cells, columns are neighbourhoods. The list must contain a unique `index_cell` for each column. Native or original graph output can be passed directly to `counts`. |
| Sample metadata | Unique cell IDs and the sample field. An empty sample label omits that cell from the sample counts. The literal label `NA` is a sample name. To retain categorical ordering and unused levels, pass `--sample-levels` with a `sample` column. |
| Neighbourhood P-values | A TSV containing `index_cell`, `PValue` and `kth_distance`. Use `--id-col`, `--p-col` or `--distance-col` for other headers. Empty, NA and NaN fields represent missing values. |

When several zero P-values have both zero and positive inverse-distance weights, NumPy builds can order the tied rows differently. The native calculation follows scalar NumPy indirect sorting and reports this case in WARNINGS.md. Preserve the original runtime when you need its exact row-wise result.

The text inputs may be gzip-compressed. Graph output supplies the cell flags, refined index cells, kth distances and sparse membership matrix. Count output supplies `counts.mtx` (neighbourhoods × samples), `neighborhoods.tsv` and `samples.tsv`. Spatial FDR output retains the supplied row order and records each adjusted P-value in `spatial-fdr.tsv`. Spatial FDR uses the upstream revision's neighbourhood-distance weights. The skeletal paper also describes a Benjamini–Hochberg correction; those two adjustments answer different questions. [Skeletal atlas](https://doi.org/10.1038/s41586-024-08189-z)

Native graph refinement uses integer-seeded CPython sampling, rounds the requested sample size to the nearest even integer at a half, and selects the observed neighbour nearest to the coordinate-wise median. The input graph is canonicalized by column within row. A tied or numerically indistinguishable minimum can depend on input order, precision and the linear-algebra backend. Preserve the original H5AD and use `original` when qualifying an archived execution.

The [reproducible comparison](literature/milopy/QUALIFICATION.md) includes a generated graph, direct calls to both milopy revisions, the normal CLI runs and an independent R check of the fitted models.

## Annotate neighbourhoods by cell type

```text
java -jar omicsmatic.jar milopy annotate --edition 0.0.999 --membership graph/membership.mtx --cells graph/cells.tsv --neighborhoods graph/neighborhoods.tsv --metadata annotations.tsv --cell-col barcode --annotation-col celltype --membership-dtype float32 --min-fraction 0.6 --out labels
```

Use `--membership-dtype float32` when the original graph stored single-precision memberships, as in the released atlas comparisons. Matrix Market does not record the original in-memory precision. The default is `integer`. Use `float64` for double-precision memberships. When a row exceeds the exact integer range for its selected floating-point precision, run the original function on the typed membership matrix to retain accumulation order. Each labelled cell contributes its membership to its cell-type total. The proportions use the total labelled membership in each neighbourhood. The largest fraction determines the majority label, with ties following the category order. Provide an ordered `annotation` column in `--annotation-levels` to preserve the original categorical levels. Empty metadata values represent missing annotations. `annotations.tsv` retains the raw winner and winning fraction. `fractions.tsv` gives every category's fraction. When a neighbourhood has no labelled votes, SciPy 1.8.1 and 1.10.1 return missing fractions and no winner. With milopy 0.1.1 and SciPy 1.11.4 the original returns zero fractions and the first category. Milopy 0.0.999 fails on SciPy 1.11.4. The native defaults are 1.8.1 for milopy 0.0.999 and 1.11.4 for 0.1.1. Pass `--scipy-version` to select a checked profile.

The optional cutoff changes only `display_label` to `Mixed` when the winning fraction falls strictly below it. The gut atlas used 0.5 for developmental analyses and 0.6 for adult organ comparisons. The skeletal atlas reports majority voting without a cutoff. [Gut atlas notebooks](https://github.com/Teichlab/PanGIAtlas/tree/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks) · [Skeletal atlas](https://doi.org/10.1038/s41586-024-08189-z)

## Warnings and failed runs

**Exit 3** means an input or required runtime is unavailable. Restore the named file or select the compatible installed Python and R environment. **Exit 2** means input validation or the analysis failed. Check the graph dimensions, sample metadata, design and original diagnostic. Read `WARNINGS.md` and `analysis-status.json`, correct the reported cause and rerun in a fresh directory. The native commands require Java and their listed inputs.
