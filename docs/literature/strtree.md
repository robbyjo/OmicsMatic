# STRtree assignment of RNA molecules to segmented human cells

[R021, Methods, Image-based ISS decoding](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) reports STRtree version 2.0.6 for molecule assignment and retains cells with **more than four** RNA molecules. The Java implementation starts from segmented polygons and decoded molecule points. It produces a sparse count table suitable for downstream analysis. Image processing, segmentation, decoding and AnnData construction remain separate steps.

The paper does not specify which spatial predicate was used, how shared boundaries were handled or how competing matches were resolved. This command follows [Shapely 2.0.6 STRtree](https://shapely.readthedocs.io/en/2.0.6/strtree.html) for geometric comparisons. The following assignment choices are explicit project defaults.

- Query cell polygons with each point. The default `within` excludes outer edges, vertices and hole boundaries. Use `--predicate covered_by` to include all of those boundaries. A point inside a hole matches neither predicate.
- Count a molecule only when exactly one polygon satisfies the chosen predicate. Keep every candidate for inspection. If two cells match, neither receives the count.
- Keep a cell in the gene counts only when at least five molecules were assigned uniquely. Distinct molecules at the same position count separately. This threshold applies to molecules across all genes.

## Example

```sh
java -jar omicsmatic.jar strtree assign --cells vertices.tsv --molecules points.tsv --out new-counts
```

No external runtime is required. Use the same coordinate system and units in both files. Supply finite planar coordinates and unique IDs within each image section. Different sections can reuse IDs. Include the headers in both TSVs.

In `vertices.tsv`, give one polygon per cell. Ring 0 is the exterior. Positive integer ring IDs denote holes. Preserve vertex order within each ring. The first vertex may be repeated at the end. The command closes open rings automatically. Each ring must be simple and have at least three distinct vertices. Holes must lie strictly inside the polygon and cannot touch, nest or overlap. Cell polygons may overlap each other. Disconnected multipolygons and touching holes require separate preparation.

```tsv
section	cell	ring	x	y
S1	A	0	0	0
S1	A	0	4	0
S1	A	0	4	4
S1	A	0	0	4
S1	B	0	3	1
S1	B	0	6	1
S1	B	0	6	3
S1	B	0	3	3
```

In `points.tsv`, give one row per decoded molecule. Section names must occur in the polygon file.

```tsv
section	molecule	gene	x	y
S1	M1	G1	1	1
S1	M2	G1	1	2
S1	M3	G1	1	3
S1	M4	G2	2	1
S1	M5	G2	2	2
S1	M6	G2	3.5	2
S1	M7	G1	0	1
S1	M8	G1	7	1
```

Cell A receives three counts for G1 and two for G2. M6 is ambiguous, M7 lies on the boundary and M8 is outside. Cell B receives no unique molecules.

## Check the results

| File | Contents |
| --- | --- |
| `hits.tsv` | All interior and boundary hits with a flag for whether each matches the predicate. |
| `assignments.tsv` | Every input point, match count and status. A cell ID appears only for a unique match. |
| `cells.tsv` | Every cell, including zeros, with its assigned total and retention flag. |
| `counts.tsv` | Positive gene counts for retained cells only. |

**Review WARNINGS.md and analysis-status.json.** If no cells pass, the counts table contains only its header. Check the coordinates, section IDs and overlap policy before interpreting low coverage. SKIP3 means a required file needs restoring. FAIL2 indicates inconsistent IDs, invalid polygons, bad coordinates or invalid options. Correct the reported issue and retry in a fresh directory.

## Verification

The [comparison](strtree/verify.py) requires Shapely 2.0.6. It queries the original spatial index in each section for both predicates, then independently calculates ownership, omitted points, retained cells and gene counts. The Java implementation uses a packed sort-tile-recursive tree and a point-in-ring test with exact arithmetic for uncertain orientation signs. Results are compared by ID regardless of traversal order.

```sh
python -m pip install shapely==2.0.6 numpy==1.26.4
python -B docs/literature/strtree/verify.py --java java --jar omicsmatic.jar --work fresh-check --receipt comparison.json
```

Synthetic checks covered 2,432 points in three sections with 151 cells, including holes, a concave polygon, overlaps, slanted edges and points immediately to either side of a boundary. Both predicates matched the Shapely-based comparison for all 818 interior or boundary contacts, all point statuses and all counts. The default retained 94 cells and covered_by retained 96. Missing input and duplicate molecule checks confirmed exits 3 and 2. These comparisons do not establish the original atlas's ownership policy or replicate its biological results.
