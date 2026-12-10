# Build a spatial neighborhood graph

For a self-query, RANN returns the focal spot among its nearest candidates. This example requests six ranks, removes a hit when its spot ID equals the focal ID, applies an inclusive distance cutoff and collapses reciprocal neighbor pairs into one undirected edge. Distinct spots at identical coordinates can still share a zero-weight edge. The resulting graph retains isolated spots.

```sh
java -jar omicsmatic.jar rann nn2 --data xy.tsv --k 6 --out six-ranks
java -jar omicsmatic.jar rann graph --data xy.tsv --neighbors six-ranks/neighbors.tsv \
  --max-distance 250 --self drop --reciprocal collapse --out spatial-graph
```

Supply a tab-separated coordinate file with a unique `id` followed by numeric axes. The graph command reads the entire self-query. It verifies rank order, reference indices, spot IDs, dimensions through the input table, and Euclidean distances. Use a new output directory for each run. Both `nn2` and `nn2-original` produce the required neighbor table. A radius search may leave unfilled ranks. Only the documented RANN sentinel is accepted for a missing hit.

`vertices.tsv` contains the complete spot list. `edges.tsv` contains `from`, `to` and `weight`, in the units of the input coordinates. `degree.tsv` gives each spot’s degree as computed by the project’s igraph constructor. The manifest records the number of missing, over-cutoff, discarded self and collapsed reciprocal hits. Set `--self keep` to retain loops or `--reciprocal keep` to retain parallel edges. Degrees count each retained loop twice. Under the default policy, at most five nonself neighbors originate from a query whose own ID occupies one of six ranks. Incoming neighbors can increase its undirected degree.

The upstream graph control compared the exported endpoints, weights and every vertex degree with igraph 2.3.1 on the same RANN 2.6.2 neighbors. All four choices of self and reciprocal handling matched, including coincident points, isolates and the exact cutoff. [Original igraph comparison](GRAPH-IGRAPH.json)

The human lung study specifies six neighbors and exclusion of edges longer than 250 units. Its source paragraph leaves the self and reciprocal conventions open. To examine the interpretation of six *other* spots when each location is unique, use seven ranks and drop self. The deposited cell centroids are in full-resolution image pixels. On this slide, 250 pixels spans 55.164 µm. Converting another slide requires its own scale factor. [Paper and source data](PAPERS.md) · [Coordinate verification](STUDY-COORDINATES.json)

**FAIL2** indicates an invalid graph input or option. Read `WARNINGS.md`, use the same coordinate table for both searches and the graph, and retry in a new directory. For a missing required file, **SKIP3** identifies the path to restore. [Native search](NATIVE.md) · [Original R runtime](ORIGINAL.md)
