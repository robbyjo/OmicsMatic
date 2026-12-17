# Directed networks with influential 2.2.7

## What the paper used

[Arce et al., Nature (P032)](https://doi.org/10.1038/s41586-024-08314-y) name influential 2.2.7 and ggraph for network visualization. In their [Zenodo archive](https://doi.org/10.5281/zenodo.13924126), both directed-network scripts load influential and use the unqualified `graph_from_data_frame` constructor with `directed = TRUE`.

| File within `Main_figure_scripts.zip` | Load | Constructor calls | Vertex list |
| --- | --- | --- | --- |
| `Main_Fig3b-c_pseudobulk_directed_network_plots_regualtors.R` | 8 | 63 and 168 | Explicit |
| `Main_Fig4d_directed_network_plots_MED_rnaseq.R` | 5 | 69 | Inferred from endpoints |

The [archived package](https://cran.r-project.org/src/contrib/Archive/influential/influential_2.2.7.tar.gz) re-exports that function from igraph. The verifier checks that the two R functions are identical. The study scripts establish the constructor calls. They contain no direct IVI, centrality or `cent_network.vis` call. The Java score analysis is an additional capability of the named version. See the [existing figure table comparison](igraph/P032.md), [script hashes and restoration details](igraph/P032-PUBLIC-REFERENCES.json) and [ggraph figure work](ggraph/PAPERS.md).

## Run in Java

```sh
java -jar "$JAR" influential construct --edges edges.tsv --vertices vertices.tsv --out graph
java -jar "$JAR" influential directed --edges edges.tsv --distance 2 --out scores
```

Use one directed network per run. Provide tab-separated text with `from` and `to` as the first columns. The optional vertex table begins with `name` and determines vertex order, including isolates. Without it the order is the first appearance among sources followed by previously unseen targets. Use the existing igraph escaped TSV convention with `\t`, `\n`, `\r`, `\\` and `\N` for missing values. Review any missing-name warning because the constructor can merge missing identifiers with a literal `NA`.

Both operations use the native igraph constructor and write `vertices.tsv`, `edges.tsv` and `degree.tsv`. Attributes, loops and repeated edges are retained by `construct`. The `directed` operation accepts simple, unweighted networks of at least two named vertices. It rejects a `weight` column and ignores additional attributes for scoring. The default distance is three directed steps. Supply a positive integer to change it.

`centrality.tsv` follows vertex order. It contains outgoing degree, H-index, local H-index including the focal vertex, mean successor out-degree, directed ClusterRank, unnormalized directed betweenness, collective influence at the specified shortest-path distance, and both unscaled and scaled Integrated Value of Influence (IVI). The Java implementation calculates betweenness using Brandes' algorithm and reuses each search for the collective influence distance shell. Processing all sources can take considerable time on large graphs. No study-specific causal interpretation follows from these scores.

**Numerical warnings.** ClusterRank is `NaN` with fewer than two successors. Version 2.2.7 replaces missing components with zero before integrating them. It rescales each component with at least one positive value to 1–100, even for `ivi_unscaled`. A constant positive component leads to division by zero. The command preserves the resulting undefined IVI and flags it. Review individual components instead. Collective influence can be negative in a directed graph. A component without positive values passes through without rescaling.

**SKIP3** means an input is unavailable. Restore it and retry with a fresh output path. **FAIL2** means the request or graph was invalid or arithmetic failed. Inspect stderr and `WARNINGS.md` when present. For loops, duplicate directed edges or weights, use `construct` to inspect the graph before deciding how to analyze it. Neither command needs R or an internet connection.

## Independent comparison

[verify.py](influential/verify.py) uses Python 3.11+, R and the original package only for testing. The comparison used R 4.6.1, influential 2.2.7 (GPL-3) and igraph 2.3.4. The CRAN tarball SHA-256 is `b5b14601fa77a325998cf0fd1cd0caf7034ca13468beea6cb9b7ef1c190c0aa6`. Install that release in an isolated R library with its declared imports. Pass the library to the verifier so the single-worker R subprocesses can load the same packages.

```sh
python3 -B docs/literature/influential/verify.py --java java --jar "$JAR" \
  --rscript Rscript --r-lib "$RLIB" --out comparison.json
```

Four synthetic graphs check the original constructor against all emitted vertex and edge fields. Three also exercise `degree`, `h_index`, `lh_index`, `neighborhood.connectivity`, `clusterRank`, `betweenness`, `collective.influence`, `ivi.from.indices` and `ivi`. The checks compare 162 entries, including undefined results on a regular cycle, with absolute and relative tolerances of 1e-11. The comparison covers prepared statistical graphs only.
