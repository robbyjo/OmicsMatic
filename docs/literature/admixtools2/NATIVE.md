# Native graph constraints

`admixtools2 graph-constraints` checks whether a proposed graph meets per-population bounds on the number of admixture events. It reads a directed graph and works without R or genotype data. This is useful after fitting a graph or searching several topologies. The score and uncertainty of a fitted model come from the separate original R commands. [Original fit and search commands](ORIGINAL.md)

## Run a check

Supply a tab-separated edge list with `from` and `to` columns, oriented from ancestor to descendant. Node names must form a directed acyclic graph with a single root. Extra columns, including a fitted edge weight, can remain in the table. To impose bounds, provide a second TSV with `pop`, `min` and `max`. A zero minimum and maximum require every path from the root to that population to contain zero admixture events. Missing bounds permit an open end of the range.

```bash
java -jar "$JAR" admixtools2 graph-constraints \
    --graph graph.tsv --admix-constraints bounds.tsv --out graph-check
```

For each leaf, the command counts vertices with more than one incoming edge on every directed path from the root and reports the largest count. An admixed leaf itself counts as one event. The Java code computes the maximum in topological order. In `results.tsv`, `nadmix` is the maximum for the named leaf. Every matched bound is inclusive. `constraint-checks.tsv` records each supplied bound and its status, and `constraints.json` reports whether any matched bound was violated. An unrecognized population receives an `unmatched` row and a warning. As in the original R function, it contributes no violation. Omitting the bounds file still produces the leaf depths. [Native implementation](../../../src/main/java/org/jlinalg/genetics/AdmixtureGraphDepth.java) · [Upstream calculations](https://github.com/uqrmaie1/admixtools/blob/b9be65b5e62144c94467ac7868b754a6a00b0e68/R/toposearch.R)

## Scientific comparisons

The independent oracle called the unmodified `admixtools::summarize_numadmix` and `admixtools::satisfies_numadmix` from R package 2.0.0. The comparator matched each population by name, checked its integer depth and compared the overall constraint decision. It also checked the warning and row status for a bound naming an absent population. [R oracle](../../../tools/literature/admixtools2/graph_constraint_oracle.R) · [Packaged comparison](../../../tools/literature/admixtools2/compare_graph_constraints.py)

- **Original source examples.** The graph distributed as `example_graph` and all 205 candidates in `example_opt` supplied 1,442 leaf depths. All matched original R. Each graph was also tested with an absent name and open-ended bounds. Alternating a one-event increase to a lower bound gave 103 accepted and 103 rejected cases in both implementations. These bounds were chosen to test the calculation. [Reference archive](REFERENCES.json)
- **Published figure topologies.** Six graphs transcribed from published figures supplied 55 leaf depths. The four Shimao Figure S9 panels had maximum depths of 0, 1, 2 and 3. Each met the zero-event restrictions on Mbuti, Tianyuan, sEastAsia_EN and Ust-Ishim. The Armenian Figure 5 topology had eight leaves and maximum depth five, and its scaffold had seven leaves and maximum depth four. The Armenian cases supplied no bound. Linux and Windows returned the same per-leaf depths and decisions against the original R oracle. The Windows results repeat the same six inputs. [Comparison by panel](NATIVE-GRAPH-COMPARISON.json)
- **Independently selected study topologies.** The nine unconstrained winners span zero through eight admixture events. Four constrained winners span zero through three. Java and R agreed on all 130 named leaf depths, all 16 zero-event bounds, and all 13 decisions. The unconstrained three-event winner has three vertices with multiple parents, and every root-to-leaf path passes through at most one of them. The eight-event winner has maximum depth four. [Independent Shimao searches](SHIMAO-COMPARISON.json) · [Search and depth results](NATIVE-GRAPH-COMPARISON.json)

To reproduce the source examples with the private R runtime, use new output directories.

```bash
R="$HOME/.local/opt/omicsmatic/admixtools2/2.0.0/bin/Rscript"
TOOLS=tools/literature/admixtools2
"$R" --vanilla "$TOOLS/graph_constraint_oracle.R" examples oracle
python3 "$TOOLS/compare_graph_constraints.py" "$JAR" oracle native
```

For named figure or winner inputs, prepare a TSV with `label`, `graph` and `bounds` columns. Supply the exact edge-table and bound-table paths, or `-` for an empty bounds table. Invoke the oracle as `graph_constraint_oracle.R table oracle named-graphs.tsv`, then run the same comparator. A matching leaf depth measures ancestry-path structure only. The separate demographic analyses quantify agreement with the genetic data. [Scientific comparisons](ORIGINAL-COMPARISON.json)
