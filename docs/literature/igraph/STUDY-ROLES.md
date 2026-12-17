# Graph construction and network analysis in four studies

Three papers explicitly named R igraph in their article text. A fourth study identified igraph in its deposited figure code. The catalog credits igraph once for the native constructors and degree calculation. Its original R Louvain stage runs separately on a supplied graph. [Native commands](NATIVE.md) · [Original Louvain controls](LOUVAIN-CONTROLS.json) · [Primary-source census](SOURCE-ROLES.json)

| Paper | Graph operation | Source and validation scope |
| --- | --- | --- |
| P032, human T cells | The authors constructed directed graphs, supplied vertex attributes for Figure 3 and exported an igraph edge table. | The R figure scripts establish igraph use. They omit its version. The published figure tables were compared with R igraph 2.3.1 and the packaged command. [Five-panel comparison](P032.md) |
| P051, spatial transcriptomics | The authors used igraph for spot-grid connectivity, Louvain clustering, and a spatial proximity graph. | Three separate paragraphs describe different inputs and versions. [Study inputs and reconstruction](P051.md) |
| P055, mouse brain | igraph 1.2.7 constructed a bipartite gene–region graph, pruned edges with weight below 1.3 and calculated unweighted degree. | The degree threshold was strictly greater than 18. Table 9 rounds the published correlations. [Original and packaged comparisons](STUDIES.md) |
| P100, human liver | igraph 2.0.3 constructed a directed graph with edge importance and named vertex attributes. | The notebook orders the upstream adjacency selection, graph construction, tidygraph conversion and ggraph rendering. The workbook supplies the selected edges. [Notebook and graph comparison](STUDIES.md) |

### P051 uses three distinct graphs or graph stages

1. In the mouse spatial model analysis, the authors computed distances between spot coordinates with `stats::dist` and used `igraph::graph` 2.1.4 to connect immediate neighbors on the two-dimensional grid. The article leaves the exact grid-distance cutoff unspecified.
2. In human lung spatial transcriptomics, scran constructed a Jaccard shared-nearest-neighbor graph from PCA. igraph 2.1.1 applied `cluster_louvain` to that graph at multiple resolutions. On a reconstruction from the deposited human slide, direct and packaged Louvain produced identical memberships at three test resolutions. The released sample does not specify the precise historical PCA, final SNN, resolutions or random state.
3. In the separate neighborhood analysis, RANN 2.6.2 found six neighbors from spatial coordinates. The authors excluded edges beyond 250 Euclidean units and created an undirected igraph weighted by physical distance. This paragraph gives no igraph version. First-order neighborhood frequencies and hub composition were calculated downstream. [P051 Methods](https://doi.org/10.1038/s41586-025-09807-0) · [Deposited human sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9021740)

### Other directly used packages

| Package | Paper evidence | Remaining work |
| --- | --- | --- |
| ggraph | P032 and P100 used version 2.1.0 for network plots. P100 requests an igraph Fruchterman–Reingold layout and maps edge width to importance. | Qualify rendering with the study settings and establish the layout state needed to reproduce coordinates. |
| [influential](../influential.md) | P032 reports version 2.2.7 and loads it in both directed figure scripts. The constructor is re-exported from igraph. | Graph construction was checked with and without supplied vertices. No specific centrality calculation is attributed to P032. |
| RANN | P051 specifies version 2.6.2 for finding spatial nearest neighbors. | Qualify the original nearest-neighbor operation separately from construction of the resulting graph. |
| tidygraph | In P100 the authors explicitly call `tidygraph::as_tbl_graph` on the attributed igraph before drawing it. The notebook gives no version. | Qualify the conversion and attribute preservation. |

The source review checked all 250 frozen articles for the five package labels. It retains four ordinary uses of “influential” as exclusions, including two titles in reference lists. The P032 igraph and P100 tidygraph observations are anchored to author code. [Author-code provenance](AUTHOR-CODE.json) · [P032 article](https://doi.org/10.1038/s41586-024-08314-y) · [P100 article](https://doi.org/10.1038/s41588-025-02407-8)
