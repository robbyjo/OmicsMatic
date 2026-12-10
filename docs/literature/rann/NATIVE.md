# RANN nearest neighbors

`rann nn2` finds Euclidean neighbors for each query row in a table of numeric coordinates. It uses the sliding-midpoint kd-tree or the bd-tree with simple box shrinking from the ANN algorithm underlying RANN 2.6.2. All axes use the units supplied in the input. The two tables must have an `id` column followed by the same named numeric columns in the same order. Each file needs at least one row, finite coordinates and unique, nonblank IDs.

For the six-neighbor search described in P051, supply one tissue section at a time and keep its coordinates on the reported scale.

```sh
java -jar omicsmatic.jar rann nn2 --data section.tsv --k 6 --out section-neighbors
```

With no query file, every data point is also a query, including itself. The default `k` is the smaller of 10 and the data row count. The paper describes removing distances greater than 250 before graph construction. Applying that cutoff to the ranked output is a separate step. At coincident coordinates, a different point can rank ahead of the query itself.

```sh
java -jar omicsmatic.jar rann nn2 --data reference.tsv --query query.tsv \
    --k 5 --treetype bd --searchtype radius --radius 250 --eps 0 --out within250
```

| Option | Behavior |
| --- | --- |
| `--treetype kd\|bd` | The default is kd. Tree geometry and input row order affect which equidistant neighbor is encountered first. Use kd for repeated coordinate tuples. The BD guard identifies the first repeated location. |
| `--searchtype standard\|priority\|radius` | Standard visits the nearer child first. Priority visits deferred regions using their distance bounds. Radius returns up to k neighbors within the specified distance, including boundary points in exact mode. |
| `--eps E` | Zero gives exact neighbors. Positive values permit more pruning. For ordinary and priority searches the returned kth distance is bounded by `(1+E)` times the exact kth distance, within representable arithmetic. Approximate radius search may omit points near the cutoff. |
| `--radius R` | A nonnegative Euclidean radius. The radius default is zero. Standard and priority modes ignore a supplied radius and record a warning. |
| `--out NEW` | Creates a new directory with `neighbors.tsv`, input digests, parameter values and run status. |

The output columns are `query_id`, `rank`, `index`, `neighbor_id` and `distance`. Query order follows the query table. Rank and input-table index start at 1. An unfilled rank has index 0, ID `NA` and distance `sqrt(Double.MAX_VALUE)`, approximately `1.34078079299426e154`. Use the index to identify unfilled rows. If squared distances or tree bounds exceed the representable range, the command asks for centered or rescaled coordinates. Invalid data produce exit 2 and a missing input file produces exit 3. The output directory must be new for each run.

## Reference implementation and attribution

RANN 2.6.2 credits Samuel E. Kemp and Gregory Jefferis for its R package, licensed under GPL version 3 or later. Its bundled ANN 1.1.3 credits Sunil Arya, David Mount and the University of Maryland, copyright 1997–2010, under LGPL version 2.1 or later. The Java search implements the published tree partitions, shrinking, distance bounds and encounter-order tie rules. The author notice and complete LGPL 2.1 terms are included in the JAR under `org/jlinalg/cli/rann`. The ANN method is described by Arya et al., *An optimal algorithm for approximate nearest neighbor searching in fixed dimensions*, JACM 45 (1998), 891–923. [Paper](https://doi.org/10.1145/293347.293348) · [RANN 2.6.2 source](https://github.com/cran/RANN/tree/2.6.2) · [ANN author notice](https://github.com/cran/RANN/blob/2.6.2/inst/COPYRIGHT)

The native qualification driver compares every ordered row against unmodified RANN 2.6.2 and 2.6.3 and independently computes exhaustive Euclidean distances. It includes tied lattices, one-dimensional points, mixed-scale clusters, coincident points, separate query sets, approximate pruning and unfilled radius ranks. Study-specific graph construction and measured spatial results have their own evidence.
