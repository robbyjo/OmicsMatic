# Convert a directed network for tidygraph

`graph-tables convert` takes a prepared node table and named edge list. It calls
[R igraph](https://r.igraph.org/reference/graph_from_data_frame.html) to build a directed
graph and [tidygraph](https://tidygraph.data-imaginist.com/reference/tbl_graph.html)
to convert it into a `tbl_graph` for plotting or tabular analysis.

## Study scope

In [P100](https://doi.org/10.1038/s41588-025-02407-8), the
[authors' notebook](https://github.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/blob/85767ada483db0d326477b7b3d5d8d355426664b/single_cell_analysis/LAMs_Functional_analysis.ipynb)
calls `tidygraph::as_tbl_graph` on an attributed igraph object before plotting.
See [the archived call in cell 11](igraph/AUTHOR-CODE.json) and the
[existing Figure 4d graph comparison](igraph/STUDIES.md). The source workbook
records directed links from transcription factors to predicted targets, edge
importance and vertex expression attributes. Some vertices have no expression values.

This command covers conversion of a supplied graph. It does not infer a network,
select top edges or draw the original figure. The notebook identifies igraph 2.0.3
and gives no tidygraph version. The synthetic check used igraph 2.3.4 and tidygraph
1.3.1 on R 4.6.1. See [ggraph](ggraph/NATIVE.md) for separate layout operations.

[P032](https://doi.org/10.1038/s41586-024-08314-y) reports influential 2.2.7.
The [figure scripts](igraph/STUDY-ROLES.md) load influential and call the
directed igraph constructor that the package re-exports. See
[influential](influential.md) for the construction check. The additional
centrality measures are package operations with no specific P032 attribution.

## Run

Use an R installation with igraph and tidygraph. Where permitted, install them
in a writable library with
`Rscript --vanilla -e "install.packages(c('igraph','tidygraph'), repos='https://cloud.r-project.org')"`.
If using a private library, set `R_LIBS_USER` before launching Java. The adapter
runs Rscript with `--vanilla` and never installs packages itself.

```sh
java -jar omicsmatic.jar graph-tables convert --nodes nodes.tsv --edges edges.tsv \
  --node-numbers logFC,padj --edge-numbers importance --rscript Rscript --out converted
```

Use UTF-8 tab-delimited files. The following example is synthetic.

`nodes.tsv`

```text
name	logFC	padj	group
001	-0.2	1e-12	target
A	NA	NA	source
B	0.5	0.75	both
NA	NA	NA	isolated
```

`edges.tsv`

```text
from	to	importance	tag
A	001	0.1	NA
A	B	0.6	007
A	B	0.2	label with space
B	A	0.6	reverse
B	B	0.2	loop
```

- Put unique `name` values in the first node column. Begin the edge table with
  `from` and `to` matching those names exactly. Both tables require at least one row.
- Start column names with an ASCII letter. Subsequent characters may be ASCII
  letters, numbers, periods or underscores. Avoid padding, double quotes and
  control characters in values.
- Attributes are text by default. List numeric attributes by name, separated
  by commas. A blank or `NA` in a numeric column becomes a missing value. Other
  numeric entries must be finite. Text values must be nonempty. Text `NA`, `001`
  and `007` stay literal, including in identifiers.

## Read the graph and check diagnostics

`graph.rds` contains the directed `tbl_graph`. The adapter reads it back and
checks every attribute and both endpoint columns before publishing results.
`nodes.tsv` retains the supplied order. **In the exported `edges.tsv`, from and
to use one-based node row numbers.** For example, the first edge above becomes
2 → 1. Keep the original named edge file for tools that require named endpoints.
Parallel links, reversed links, self-loops and isolated nodes survive conversion.

```r
library(tidygraph)
graph <- readRDS("converted/graph.rds")
as_tibble(graph, active = "nodes")
as_tibble(graph, active = "edges")
```

**Check stderr, `analysis-status.json` and any `WARNINGS.md`.** A completed run
can include R diagnostics. Inspect `backend.log` and `versions.tsv`. The manifest
includes input hashes, row counts and output hashes.

| Exit | Required action |
|---|---|
| 3 (SKIP3) | Restore the indicated files or point `--rscript` to R with both packages. If installation is unavailable, keep this analysis skipped. |
| 2 (FAIL2) | Check duplicate names, unknown endpoints, missing attributes, numeric declarations and output permissions. For a timeout, increase `--timeout` from the default 300 seconds. |

Use a new output directory for each attempt. Failed and skipped conversions
publish no partial graphs or tables.

## Verify

```sh
python -I -B docs/literature/graph-tables/verify.py --java /path/to/java \
  --jar /path/to/omicsmatic.jar --rscript /path/to/Rscript \
  --work new-work --receipt new-receipt.json
```

Use Python 3.11 or newer. The verifier checks the ordered TSVs and compares
the saved object's active node and edge tables to a [separate R construction](graph-tables/reference.R)
using explicit integer endpoints and attribute vectors. It tests missing R,
an unknown endpoint and a duplicate node. No study data are required.
