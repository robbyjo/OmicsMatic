# Native ggraph layouts and edge paths

The Java commands reproduce the noncircular coordinates used by ggraph 2.1.0 for ordered linear layouts, Fruchterman–Reingold layouts and the arc and link geometries in P032 and P100. Each graph has a UTF-8 tab-delimited vertex table with a unique `name` and an ordered edge table with `from` and `to` containing those names. Keep parallel edges and reciprocal edges in their original order. A vertex may have no incident edges. Each row may carry additional columns. Gzip-compressed tables are accepted.

## Layout

```text
ggraph layout --nodes vertices.tsv --edges interactions.tsv --algorithm linear --out linear
ggraph layout --nodes vertices.tsv --edges interactions.tsv --algorithm fr --seed 47 --out force
```

`nodes.tsv` contains the original vertex names, positions `x,y` and vertex attributes. The default noncircular linear layout numbers vertices in input order from 1 and places them at y=0. To recreate an R plot whose author provided a deliberate vertex order, pass that order in the vertex table.

The FR layout implements the two-dimensional pairwise algorithm from R igraph 2.0.3, including its weakly disconnected-graph force, R Mersenne–Twister draws, random initial positions, per-iteration displacement jitter and linear cooling. The default is 500 iterations with initial temperature equal to the square root of the vertex count. `--iterations 0` gives the initialized coordinates. Supply an explicit seed. The original P100 ggraph notebook does not record a plot seed, so a seeded reconstruction has its own reproducible orientation and coordinates. Above 1,000 vertices the original default switches to a grid algorithm. Use the original renderer for that case. [igraph 2.0.3 source](https://cran.r-project.org/src/contrib/Archive/igraph/igraph_2.0.3.tar.gz)

Each edge has unit attraction by default. To reproduce an original weighted igraph layout, pass `--weights COLUMN` with the corresponding strictly positive numeric weights, including when the original igraph object has a `weight` attribute. This explicit choice lets P100 supply importance for display width while keeping unit attraction as in the notebook.

## Edge coordinates

```text
ggraph edge-paths --nodes linear/nodes.tsv --edges interactions.tsv --geometry arc --points 100 --width-column weight --width-min 0.5 --width-max 1.5 --out arcs
ggraph edge-paths --nodes force/nodes.tsv --edges interactions.tsv --geometry link --width-column importance --width-min 0.2 --width-max 1 --out links
```

The commands accept a supplied `name,x,y` layout with finite coordinates. `edges.tsv` retains every original edge in order, with one-based vertex indices, endpoint coordinates and attributes prefixed by `node1.` and `node2.`. `paths.tsv` gives the original one-based `edge.id`, one-based `point`, normalized `index`, position and `edge_width`. For `arc`, `control-points.tsv` gives all four cubic Bézier control points for each plotted edge. `--strength` defaults to 1. `--fold true` folds the two internal control-point y coordinates to the sign of the strength, as ggraph does. The shape of a reciprocal edge therefore depends on direction.

Arcs and interpolated links omit an edge whenever its two endpoint coordinates coincide, including edges between differently named vertices. The raw edge table retains these rows. `link0` exposes the two endpoints of each original straight segment, including coincident endpoints. Other paths use 100 points by default and accept `--points` of at least two. Width scales train on the edges retained by the geometry. Unmapped width is 0.5. Mapped finite widths range from 1 to 6 by default, and a constant finite domain maps to the midpoint. With a varying finite domain, source `NA`, `Inf` and `-Inf` retain their respective values in the coordinate table. Geometry is reported before device-space caps, arrows, clipping or label repulsion. The original renderer applies those operations and handles final device behavior for missing or infinite widths. [ggraph 2.1.0](https://cran.r-project.org/src/contrib/Archive/ggraph/ggraph_2.1.0.tar.gz) · [ggforce 0.4.1](https://cran.r-project.org/src/contrib/Archive/ggforce/ggforce_0.4.1.tar.gz)

## Verification

Run the source oracle with ggraph 2.1.0, igraph 2.0.3, ggforce 0.4.1, ggplot2 3.4.4 and scales 1.3.0. It computes original layout tables, short edge data, arc control points and the plotting-layer vertices on the complete 1957–58 highschool network supplied by ggraph. Additional graphs test explicit attraction weights, negative folded arcs, coincident coordinates, repeated edges and nonfinite widths. The comparison uses the normal packaged Java commands and checks every selected field in order.

```text
Rscript --vanilla tools/literature/ggraph/native_original.R oracle
python tools/literature/ggraph/native_compare.py --oracle oracle --jar omicsmatic.jar --out compared --receipt native-comparison.json
```
