# Evaluating cell annotations on the popV 0.2.2 ontology

`popv evaluate-ontology` compares predicted labels with the same cells' reference annotations. Supply a tab-separated table with unique `cell_id` values, `predicted` and `truth`, plus the versioned Cell Ontology OBO. Use the source's term names and capitalization. Plain or gzip-compressed input is supported.

```sh
java -jar omicsmatic.jar popv evaluate-ontology \
  --ontology cl.obo --labels heldout.tsv --out evaluated
```

`relationships.tsv` preserves input order and gives three different measurements from the original release.

| Column | Interpretation |
|---|---|
| `absolute` | Equality after converting both labels to lowercase. |
| `relationship` | Case-sensitive exact match, then a shared immediate parent, then a direct parent or child, then no match. Parent and child describe the prediction relative to the reference label. In a graph with multiple inheritance, the sibling test takes precedence. |
| `fine_distance` | Equal labels give 0. A predicted ancestor gives the shortest directed path in edges minus one. A predicted descendant gives the negative of that value. Either direct parent or direct child therefore gives 0. Other connected pairs report the shortest undirected distance followed by `_sib`. Such a pair may be several edges apart. |

The OBO parser follows `make_ontology_dag` in the 0.2.2 source. It keeps named, nonobsolete `CL:` terms and `is_a` edges. Each child can have multiple parents. When a name occurs more than once, the source name-to-ID dictionary uses the last ID. Cyclic inputs and missing referenced CL parents produce diagnostics. [Original accuracy functions](https://github.com/YosefLab/popV/blob/1aed0ffaf2464b1af7e2abd508e4f144262ed82a/popv/reproducibility/_accuracy.py) · [Original graph construction](https://github.com/YosefLab/popV/blob/1aed0ffaf2464b1af7e2abd508e4f144262ed82a/popv/_utils.py)

The two case-sensitive source functions test equality before looking up nodes. Identical nonempty names outside the ontology therefore receive an exact match and are flagged. The default mode rejects unmatched unknown names and disconnected fine-distance requests. Use `--unknown report` to retain these cells with explicit status and unavailable fields. A case-insensitive spelling agreement can coexist with an unresolved ontology relationship. `summary.tsv` records counts and the denominator including these rows.

## Independent mouse qualification

The popV team published held-out predictions and independently annotated query cells for Tabula Muris Senis Smart-seq2 spleen, lung and bone marrow. These deposits identify their predictor version as 0.6.0. This comparison evaluates their labels with the three original **0.2.2** functions and the study-era ontology. The deposited predictor outputs serve as inputs to both evaluators. All 2,349 query cell identifiers matched the manual annotation axis, and the classifier input labeled every query cell unassigned. Recalculation recovered all 495 published per-class F1 entries at their reported precision. The F1 calculation includes both false positives and false negatives. [Spleen release](https://huggingface.co/popV/tabula_muris_Spleen_Smart-seq2/tree/56561cb5aa9388a1517dd13a47b329854f8ee4fe) · [Lung release](https://huggingface.co/popV/tabula_muris_Lung_Smart-seq2/tree/d86a573352dc385ffe071dec578270bc5134843c) · [Bone marrow release](https://huggingface.co/popV/tabula_muris_Bone_Marrow_Smart-seq2/tree/e7222fdba8cba0a2647ccf50f0f2fdb303db69e5)

Eight classifiers and three supplied consensus or parent labels produced 25,839 cell-by-method comparisons. The study-era ontology contains 2,659 names, 3,726 edges and 925 nodes with multiple parents. The original evaluator returned 22,013 exact, 1,428 child, 952 parent, 280 sibling and 1,031 no-match classifications. Those counts include 214 exact labels outside the historical graph. Another 135 comparisons contain unequal unknown labels. Their direct case-insensitive string result remains available. The aggregate includes repeated predictions for each biological cell. The released ontology consensus gave 2,289 exact matches among the 2,349 cells. In the deposited full OnClass column, 1,419 predictions were immediate children and 716 were immediate parents of the reference annotation. Reporting only exact matches obscures this difference. [Numerical verification](REVIEW-COMPARISON.json) · [Versioned mouse references](REVIEW-REFERENCES.json) · [Scientific readback](REVIEW-RETENTION.json)

The corrected release replayed all three evaluation profiles. Both successful profiles reproduced both scientific tables byte for byte, and strict mode returned the same diagnostic on unknown labels. [Corrected release qualification](REVIEW-RELEASE.json)
