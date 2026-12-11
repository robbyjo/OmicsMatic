# Native NS-Forest marker selection and fixed-panel scoring

The P096 human temporal cortex study selected marker combinations for annotated cell types separately in pediatric and adult nuclei. Its released Python classifier fits a one-versus-rest random forest for each target, ranks positive-median candidates by their cross-cluster expression, and evaluates conjunctions of one-gene decision stumps. The Java commands operate on an expression table with the same labeled cells used in the source analysis. [Human study](https://doi.org/10.1038/s41588-024-01990-6) · [Authors’ scripts 14–15](https://zenodo.org/records/13321265) · [Matching upstream v3.9 function bodies](https://github.com/NLM-DIR/NSForest/blob/f0b7bb8cdde3b1f6c5822ba594a7c78e0a4d5c76/nsforest/nsforest.py)

## Inputs and commands

```sh
java -jar omicsmatic.jar nsforest select --expression cells.tsv.gz --ranks rf-ranks.tsv --out selected
java -jar omicsmatic.jar nsforest score --expression cells.tsv.gz --panels panels.tsv --out scored
```

| Input | Required TSV columns | Meaning |
| --- | --- | --- |
| Expression | `cell_id`, `cluster`, gene columns | Each cell has a unique ID and a cluster. Candidate genes contain finite expression values in the source units. The expression matrix may contain additional genes. |
| RF ranks | `cluster`, `rank`, `gene`, `importance` | One-based contiguous ranks within each target, with nonincreasing forest importance. An optional `binary_rank` supplies the positive genes’ exact tie order from the original calculation. Its value may be blank for excluded genes. |
| Fixed panels | `cluster`, `gene` | One row per gene in each cluster’s specified conjunction. Gene order is preserved. |

Inputs may be gzip compressed. Keep every expression cluster when analyzing a subset of target clusters. The binary score uses all expression clusters in its denominator, and the one-versus-rest scores use all expression cells. To generate ranks, use the original classifier or supply its exported ordered candidates. Preserve the target labels, gene identifiers, normalized values, cell population and matrix precision.

## What the commands compute

`select` takes the first `--top-genes` ranked genes (default 15), then retains genes whose target-cluster median is strictly positive. For each retained gene it averages the positive part of one minus the comparison-cluster median divided by the target median, using the number of expression clusters minus one as the denominator. It writes up to `--binary-genes` (default 10) ranked candidates in `binary.tsv`. It evaluates all nonempty combinations of the best `--evaluate-genes` candidates (default six, 63 combinations). Java supports up to 15 evaluation candidates. An optional source binary rank determines the order of tied positive genes. Without it the command retains RF rank within a tie and emits a warning.

Each one-gene decision stump uses the lowest weighted Gini impurity available to a two-leaf CART tree, with expression coerced to float32 for split selection. As in the authors’ script, the leaf above the fitted threshold contributes a positive binary call. An intersection keeps cells positive for every constituent marker. In-sample F-beta, positive predictive value and the four confusion counts are computed for each combination. The first maximum is retained in increasing combination size and the ordered candidate sequence. The default `--beta` is 0.5. `stumps.tsv` gives every fitted threshold, `combinations.tsv` reports every tested conjunction, and `markers.tsv` lists each selected gene. `results.tsv` contains one row per evaluated cluster.

`score` fits the same stumps to every gene in each specified panel and evaluates exactly that conjunction. It writes `results.tsv` and `stumps.tsv`. Use this operation for published panels, including panels that contain a gene with zero median in the reconstructed source population. Retain the sample/cluster population and compare the complete confusion counts when checking a manuscript score.

**Warnings and errors.** Restore missing inputs and rerun after exit code 3. Exit code 2 identifies invalid rows, a rank discontinuity, an unavailable cluster, incompatible input dimensions or a gene lacking a usable two-leaf split. A one-node tree gives the authors’ leaf-index expression a value of −1 and prevents ordinary binary scoring. A target without any positive median is skipped by `select`. Inspect `WARNINGS.md` and `analysis-status.json` before interpreting results.


## Real human cell controls

On the 700-cell human peripheral blood dataset bundled with Scanpy 1.9.8, the authors’ unchanged functions supplied 64-tree forest rankings for all ten cell categories. Java recovered all 22 ordered marker assignments, 94 reported candidate rows and 60 CART thresholds. It agreed with all 630 original conjunctions on TP, FP, TN and FN. The largest selected F0.5 difference was 1.11 × 10⁻¹⁶. The fixed-panel command also reproduced the confusion counts for each complete selected panel. The public blood-cell control used all 765 source expression features when fitting the original forests. Candidate export then retained the 129 genes required for native selection. [Scanpy public blood-cell dataset](https://scanpy.readthedocs.io/en/1.9.x/generated/scanpy.datasets.pbmc68k_reduced.html) · [Native control and source hashes](NATIVE-VALIDATION.json)


The three cortical checks used the study’s deposited expression and cell identities. The 144-nucleus slice included six donors, three 48-cell subtypes and 234 published-panel genes. With the source’s 1,000-tree upstream profile, native selection recovered four markers across three subtypes and all 157 tested conjunctions. With the authors’ 30,000-tree setting for the astrocyte subtype, it recovered the same one-marker solution and all 63 conjunctions. All 23 fitted thresholds across those two runs matched exactly. [Original study data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280569) · [Native comparisons](NATIVE-VALIDATION.json)

The full-pediatric check used all 28,026 downsampled nuclei, all 75 background cell types and all 32,037 genes in the original 24-tree forest fit. Native selection for `Astro L1-6 FGFR3 SLC14A1` recovered `ADGRV1` and `SLC1A3`, with F0.5 of 0.857516. The original and native classifiers each gave 2,033 true positives, 315 false positives, 429 false negatives and 25,249 true negatives. Every one of its six CART thresholds and all 63 conjunctions agreed. The resulting thresholds and combination scores are preserved together in the private study archive. [Per-case inputs, score differences and denominators](NATIVE-VALIDATION.json) · [Portable study archive verification](NATIVE-STUDY-ARCHIVE.json)

To rerun these checks, `native_reference.py` creates the independent blood-cell reference, or can refit the original decision stumps for a cortical candidate export. `verify_native.py` runs both packaged operations and checks every ranked candidate, selected marker, supplied fixed panel, optional stump and optional enumerated conjunction against the source tables. [Reference preparation](../../../tools/literature/ns-forest/native_reference.py) · [Packaged comparison](../../../tools/literature/ns-forest/verify_native.py)
