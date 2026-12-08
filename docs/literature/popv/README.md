# popV cell-type annotation

popV transfers cell-type labels from a reference to a query and reports how many classifiers agree. OmicsMatic can run the original 0.2.2 ensemble and apply its voting, ontology evaluation, calibrated SVM and random forest prediction rules in Java. [Study guide](PAPERS.md) · [Upstream project](https://github.com/YosefLab/popV) · [Original runtime setup](ORIGINAL.md)

## Annotate cells and reproduce an existing vote

```sh
omicsmatic popv original --reference reference.h5ad --query query.h5ad \
  --reference-label cell_type --reference-batch donor --out fitted

omicsmatic popv consensus --predictions method-calls.tsv.gz \
  --methods popv_rf_prediction,popv_svm_prediction --out majority
```

The native commands consume a tab-separated table with one row per cell and one column per classifier. Use the method list saved with the original fit. `--cell-column` defaults to `cell_id`. Preserve the original method order. OnClass emits separate full-ontology and seen-label predictions. popV uses the seen-label column for the plain majority and the full prediction for its ontology vote.

`consensus` reproduces NumPy's most frequent label and its count. Ties choose the first label in Unicode code-point order. A score of six means six supplied classifiers selected the label. Literal strings such as `unknown` participate in voting. An empty field marks a missing prediction and makes the ordinary string majority unavailable for that row.

## Vote with Cell Ontology

```sh
omicsmatic popv ontology-vote --predictions full-calls.tsv.gz --ontology cl.obo \
  --methods popv_rf_prediction,popv_onclass_prediction,popv_svm_prediction --out vote

omicsmatic popv ontology-parent --predictions full-calls.tsv.gz --ontology cl.obo \
  --methods popv_rf_prediction,popv_onclass_prediction,popv_svm_prediction \
  --allowed-errors 2 --out parent
```

Use the same ontology and exact case-sensitive cell-type names as the fitted model. In the first operation each classifier votes for its predicted term. OnClass also votes for every ancestral term. A tie favors greater depth, measured in nodes along the shortest path to `cell`. `popv_prediction_onclass_relative_depth` subtracts the selected term's depth from the OnClass term's depth. Supply `--onclass-column` if that full prediction column was renamed.

In the common-parent operation every classifier votes for its term and ancestors. The original caps support at the number of supplied classifiers minus `--allowed-errors`, then ranks by capped support, greater depth and direct votes. The historical Python implementation uses insertion order for remaining ties. Tied ancestors introduced together can depend on Python set order. For exact replay, export that order *in the original environment with the original hash seed*. Pass the file with `--ancestor-order`. A missing historical order is reported when it can change the winning label. [Ancestor exporter](../../../tools/literature/popv/export_ancestor_order.py)

The output file is `predictions.tsv`. The ontology commands use the original column names. `evaluate-ontology` compares predictions with a truth column and records exact matches and hierarchical relationships. [Evaluation inputs and rules](REVIEW.md)

## Apply an existing fitted SVM or forest

Export the numerical model from the environment that holds your trained popV classifier. The feature file contains one original gene name per line in fitted order. Only load a pickle that you trust.

```sh
python tools/literature/popv/export_classifier.py --trusted-pickle svm_classifier.pkl \
  --features fitted-genes.txt --out svm.json.gz
omicsmatic popv predict-svm --model svm.json.gz --expression query-expression.tsv.gz --out svm-calls
```

For a fitted random forest, export `rf_classifier.pkl` with the same script and run `predict-forest`. The query expression table must use the same normalization and features as the training data. Java finds features by exact header name, so input columns may be reordered. Raw counts require the original preprocessing. Output includes each class probability, the predicted class and its maximum probability.

The study notebook's CPU classifiers encode labels as integer category codes. For these models add `--class-labels fitted-categories.txt` to the exporter. Supply every original category, including unused levels, one per line in the exact fitted order. The exporter decodes each model class through its stored code and rejects an incomplete mapping. [Notebook model comparison](NOTEBOOK-CLASSIFIERS.json)

The SVM applies each fitted LinearSVC fold's sigmoid calibration, places each calibrated margin on its original class axis, normalizes the fold, and averages probabilities across folds. A multiclass fold can contain fewer classes than the full model. Its absent classes start with zero probability. The forest casts each split feature to float32, applies its stored threshold, normalizes the reached leaf's class weights, and averages across trees. Both use fitted class order for ties.

**Warnings and recovery.** Read standard error and `WARNINGS.md` in the output directory. Exit 3 identifies a missing runtime, file or required historical tie order. Exit 2 identifies invalid input or an unsuccessful analysis. Correct the reported cause and retry in a fresh output directory. [Runtime setup](ORIGINAL.md) · [Numerical checks](NATIVE-COMPARISON.json)

## Validation on mouse data

The 0.2.2 tests used measured cortex and hippocampal expression from GSE60361. Independent binary and four-class fits and a third model pair from the original popV pipeline gave 3,162 matching SVM and forest labels. Across 11,660 class probabilities the largest difference from scikit-learn was 2.22 × 10⁻¹⁶. A separate check fitted both classifiers from the notebook submodule with integer class codes 0, 2, 3 and 4. All 802 labels matched, and the maximum discrepancy across 3,208 probabilities was 2.22 × 10⁻¹⁶. An additional 302-cell SVM comparison included calibration folds with three, two and four locally fitted classes. All predictions and all 1,208 class probabilities matched within 2.22 × 10⁻¹⁶. These comparisons test prediction equivalence on the supplied models. [Mouse expression study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60361) · [Release comparison](NATIVE-COMPARISON.json) · [Notebook comparison](NOTEBOOK-CLASSIFIERS.json)

Across three Tabula Muris Senis panels the original 0.2.2 functions and Java returned the same 11,321 voting rows, including ordinary majority votes and three error thresholds for the common-parent analysis. The ordinary vote covered all 2,349 cells. The historical ontology could resolve every classifier label in 2,243 cells. The remaining 106 lung cells appear in the retained unresolved-label table. The deposited classifier calls came from later trained models, and both implementations recomputed votes on those same calls. [Mouse data and ontology provenance](REVIEW-REFERENCES.json) · [Local build and focused tests](BUILD.json)
