# Haplotype painting, regional calibration and population structure

The Australian and Armenian papers used ChromoPainter to estimate haplotype copying, ChromoCombine to pool chromosome-level outputs, and fineSTRUCTURE to infer population clusters. The Australian study reported fineSTRUCTURE 4.0.1 and the Armenian study reported 4.1.1. The Armenian methods explicitly identify ChromoPainter version 2. The Australian supplementary methods identify the painter and combiner by name. [Paper evidence and published figures](PAPERS.md) · [Australian study](https://doi.org/10.1038/s41586-023-06831-w) · [Armenian study](https://doi.org/10.1016/j.ajhg.2024.10.022)

| Analysis | OmicsMatic command | Required input |
| --- | --- | --- |
| Paint haplotypes or estimate painting parameters | `finestructure paint-original` | Phased haplotypes, identities and a recombination map for linked painting |
| Combine chunk counts, lengths and regional moments | `finestructure combine-original` | List of original painting prefixes with their five matrix files |
| Estimate the regional correction factor in Java | `finestructure calibration-factor` | List of original painting prefixes with regional counts and squared counts |
| Cluster individuals and infer a tree | `finestructure mcmc-original`, then `tree-original` | Labeled, calibrated all-against-all counts and a saved chain for the tree |
| Extract original posterior or relative copying output with release 0.0.2 | `finestructure extract-original` | Counts and saved MCMC or tree file |
| Calculate posterior co-clustering or relative copying in Java | `finestructure coincidence`, `copying-matrix` | Counts and saved partitions |
| Count published population labels through a tree in Java | `finestructure clade-counts` | Rooted Newick tree and counts for each terminal group |

Use `java -jar omicsmatic.jar` before the command and choose a new directory with `--out`. External workflows require a separate installation. The adapter distinguishes standalone ChromoPainter v2, standalone ChromoCombine 0.0.4, standalone fineSTRUCTURE 0.0.2 and the releases bundled with fineSTRUCTURE 4.x. Each original command records its executable identity. [Runtime setup, flags and examples](ADAPTER.md) · [Native commands](NATIVE.md)

**Check warnings before using results.** Exit 3 identifies an unavailable runtime or input. Restore the named input or install the indicated release under its applicable terms. Exit 2 identifies invalid inputs, an unsuccessful program or unusable outputs. Inspect `WARNINGS.md`, `analysis-status.json` and the external program’s `runtime.log` where present. A completed original run may also emit a warning. ChromoCombine 0.0.4 writes the last donor incorrectly in each of its two regional output tables. Use the original painting files for downstream regional analyses. [Calibration checks](CHROMOCOMBINE.md) · [Tested failure cases](ADAPTER-DIAGNOSTICS.json)

The public East Asian example provides the original copying matrix, chain, tree and published CSVs for comparison. The two study figures supply separate aggregate checks. Individual records and licensed executables remain outside the project repository. [Historical replay and published discrepancy](ORIGINAL.md) · [Study reference versions and restoration](STUDY-REFERENCES.json)

An independent analysis of all 36 available Armenian genomes used the four published calibration chromosomes, compared every fixed-parameter painting and paired clustering output, and measured the difference from the published Sasun terminal. [Four-chromosome study results](P180-FOUR-CHROMOSOMES.md)
