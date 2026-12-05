# Original igraph Louvain community detection

`igraph louvain` takes an ordered, undirected graph and calls `cluster_louvain()` from R igraph 2.1.1. The source study applied this operation to a Jaccard shared-nearest-neighbor graph built from principal components. The graph's vertex order, edge order, weights, RNG seed and resolution sequence are all inputs to a reproducible run. [Upstream method](https://r.igraph.org/reference/cluster_louvain.html) · [Study](https://doi.org/10.1038/s41586-025-09807-0)

```sh
java -jar omicsmatic.jar igraph louvain --edges snn.tsv --vertices cells.tsv \
  --weights auto --seed 2718 --resolutions 0.5,1,2 \
  --rscript /path/to/R-4.4.3/bin/Rscript --library /path/to/igraph-2.1.1-library \
  --out new-louvain-run
```

Use `from` and `to` as the first two edge column names. An optional vertex table starts with `name` and retains isolated vertices and their order. Use the graph constructor's UTF-8 escaped TSV format. Under `--weights auto`, a numeric `weight` column supplies weights when present. `--weights none` assigns unit weights. A named third or later edge column selects its numeric values. The R release handles parallel edges and loops. Supply an undirected graph at this entry point. Confirm graph direction from the source and preserve each original edge record. When the vertex table is omitted, the original R constructor derives the order from the endpoints. [Graph input format](NATIVE.md)

The command sets R's Mersenne-Twister seed once, then runs resolutions in the given order. Each line in `results/membership.tsv` records the run index, resolution, vertex name and original community label. `results/summary.tsv` records graph size, number of communities and original modularity for each run. `manifest.yaml` records the options and input checksums. Choose an explicit seed for a new analysis. The example's seed and resolutions are reconstruction choices.

### Install and check the original

Use a private R library and the archived igraph 2.1.1 source. The complete archive is 4,989,066 bytes with SHA-256 `c4831c306e80c28b5851d8d4bc5b1827f04cea8b9d628e1b747d2783bc65d2d3`. Install with the same R executable and compiler environment used for the analysis. This comparison used R 4.4.3 and the release's original GPL-licensed source. The linker requires the development libraries for its selected features, including zlib. [CRAN source archive](https://cran.r-project.org/src/contrib/Archive/igraph/igraph_2.1.1.tar.gz)

```sh
R CMD INSTALL --library="$IGRAPH_LIBRARY" igraph_2.1.1.tar.gz
Rscript --vanilla tools/literature/igraph/original_louvain_controls.R "$IGRAPH_LIBRARY" "$WORK/original"
python3 tools/literature/igraph/compare_louvain.py --jar "$JAR" --library "$IGRAPH_LIBRARY" \
  --controls "$WORK/original" --out "$WORK/packaged"
```

Put the qualified R installation on `PATH` when running these comparisons. Five successful cases matched every original output byte. They include the 34-vertex, 78-edge Zachary karate-club graph, isolated vertices, loops and parallel edges, unit weights, automatic weights and a named alternate weight field. Repeated resolutions exercise the RNG sequence. The two failure cases cover a missing original library and upstream rejection of negative edge weights. [Complete test receipt](LOUVAIN-CONTROLS.json)

**Warnings and required action.** Exit 3 skips analysis when R or the original release is unavailable. Install the exact edition where permitted and select its interpreter and library. Exit 2 marks an invalid graph, failed R process, timeout or conflicting output. Inspect `WARNINGS.md` and `igraph.log` when available. An older igraph build on R 4.6.2 loaded its namespace but crashed on the original named-graph control. The R 4.4.3 build passed that control and the complete comparisons. Verify a new installation with the numerical controls before using it on study data.
