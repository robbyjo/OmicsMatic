# Explore shared genes across enriched Gene Ontology terms

`term-network` builds an undirected graph from ranked term memberships. The native Java command works offline and includes terms with no links. Open **network.html** to search for a term, select it and inspect its neighbors. Use **network.svg** for a static view. Both files work without an installed Cytoscape runtime.

**Check WARNINGS.md and summary.tsv before interpreting a plot.** A term overlap measures shared membership. It cannot establish a physical interaction or regulatory direction. The circular layout encodes cluster membership. Distances between circles are for readability.

## Run a network

Provide a plain or gzip-compressed TSV with a unique header and literal tab separators. The [existing DAVID extraction](../../tools/literature/david_p098_extract.py) generates a compatible terms.tsv. A smaller input can include just these columns.

| Column | Meaning |
| --- | --- |
| cluster | Positive rank supplied by the analysis, starting at one. The command includes ranks up to `--clusters`. |
| Term | A GO identifier with seven digits, a tilde and a description, such as `GO:0048856~anatomical structure development`. |
| Count | Number of distinct submitted genes in that term. |
| Genes | Comma-separated IDs. Spaces around individual IDs are trimmed. Case is preserved. Avoid aliases, blanks and repeated IDs. |
| Benjamini, Bonferroni or FDR | Supply the column chosen with `--adjusted`. Store positive adjusted probabilities at most one. Resolve rounded zeros and percentages upstream. |

The first example follows the [medulloblastoma study](https://doi.org/10.1038/s41588-026-02745-1) in selecting the leading ten clusters and requiring Jaccard similarity strictly greater than 0.5. The authors did not identify the adjustment column in their network methods. We chose Benjamini for this comparison. The second example includes pairs exactly at one half by lowering the threshold slightly. The third expands the graph to all 53 released clusters.

```sh
java -jar omicsmatic.jar term-network --input terms.tsv --clusters 10 --threshold 0.5 --adjusted Benjamini --out primary
java -jar omicsmatic.jar term-network --input terms.tsv --clusters 10 --threshold 0.49999999999999999999 --adjusted Benjamini --out boundary
java -jar omicsmatic.jar term-network --input terms.tsv --clusters 53 --threshold 0.5 --adjusted Benjamini --out all
```

**A repeated term has one node.** The description, gene membership and selected probability must agree across selected clusters. The graph preserves all ranks and uses the smallest rank for color. Duplicate terms within one cluster fail. IDs have a stable order. A single shared gene can count toward several different pairs but counts once within each pair.

## Interpret the output

- The Jaccard value is the number of shared genes divided by the size of the union. The comparison uses the two integer counts and the exact decimal threshold. The printed ratio never determines inclusion. Line width is four times Jaccard.
- Node area increases linearly with −log₁₀ of the supplied adjusted probability, from an 18-unit diameter at P = 1 to 44 at the smallest P. An all-one input uses 18 throughout. The legend names the leading term in each color group. Colors repeat after ten ranks. Inspect node titles for full names and ranks.
- `nodes.tsv` contains ranks, adjusted probability, gene count, degree, diameter, color and position. `edges.tsv` contains the two term IDs, intersection, union, Jaccard and width. Read these as tab-separated files with standard double-quote handling.
- `network.cyjs` uses [Cytoscape.js elements and preset coordinates](https://js.cytoscape.org/#notation/elements-json) and includes mappings for color, diameter and width. The import check below uses Cytoscape.js 3.33.1. It does not run desktop Cytoscape 3.9 or recover an original session.
- The manifest records the input hash and options. Exit 3 means an input or the selected terms are unavailable. Restore the input or check the requested ranks. Exit 2 indicates incorrect settings or data. Resolve the named error and use a new output directory. Failed runs publish no partial network.

## Validate the study data

**The released terms and published figure differ.** The 72 distinct terms in the ten leading clusters yield 351 links among 2,556 pairs. One term is isolated and six pairs are exactly at 0.5. An independent audit of [the published figure](https://www.nature.com/articles/s41588-026-02745-1/figures/2) found 74 circles and 365 link strokes in Figure 2k. The two additional circles have no individual GO identifiers. The command preserves the released data and does not invent the missing terms or links.

The lowered cutoff gives 357 links. Using all clusters gives 362 terms and 1,155 links. A separate control sets the threshold to one, retaining all 72 terms with zero links. The adjusted column, size range, circle ordering and layout are explicit choices for this display. The calculation starts with reported memberships and probabilities. It does not rerun the retired DAVID service.

For the public workbook, download the exact [supplementary tables](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-026-02745-1/MediaObjects/41588_2026_2745_MOESM4_ESM.xlsx), save it as supplement.xlsx and run the following commands from the project root. The [cell extractor](../../tools/literature/cytoscape/workbook_cells.py) checks SHA-256 `7870835088d62e7d892d8915eb975b8e3c646c932dc3bee0d2406218162f5870` before reading Table 6. If you already have the verified cell export you can skip the first line. Use Java 17+ and Python 3.11+ to [rebuild the exact comparison input and verify all graph controls](../../tools/literature/cytoscape/verify_terms.py).

```sh
python tools/literature/cytoscape/workbook_cells.py --workbook supplement.xlsx --out Supplementary-Table-6-cells.tsv
python tools/literature/cytoscape/verify_terms.py --cells Supplementary-Table-6-cells.tsv --prepare terms.tsv
python tools/literature/cytoscape/verify_terms.py --cells Supplementary-Table-6-cells.tsv --jar omicsmatic.jar --out comparison.json
```

For the optional [import check](../../tools/literature/cytoscape/check_import.cjs), obtain the MIT [Cytoscape.js 3.33.1 distribution](https://registry.npmjs.org/cytoscape/-/cytoscape-3.33.1.tgz) and extract package/dist/cytoscape.cjs.js unchanged. After creating primary above, use Node.js to verify the file hash and compare all loaded nodes, links, positions and visual mappings with the tables.

```sh
node tools/literature/cytoscape/check_import.cjs package/dist/cytoscape.cjs.js primary
```

Skip the import check if the optional runtime or matching bundle is unavailable. See [other uses of Cytoscape](../cytoscape-studies.md) for separate workflows and limits.
