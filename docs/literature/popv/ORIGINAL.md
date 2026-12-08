# Run the published popV 0.2.2 annotation ensemble

`popv original` trains classifiers from labeled reference cells and annotates a query AnnData object. The adapter invokes the released Python package's `Process_Query` and `annotate_data`. The P093 reproducibility environment lists popV 0.2.2. Its annotation notebook imports a separately pinned repository checkout, and the paper archives another snapshot in Zenodo. The runtime audit compares the installed scientific modules with each source. [PyPI release](https://pypi.org/project/popv/0.2.2/) · [Paper environment](https://github.com/YosefLab/popv-reproducibility/blob/ca25e36b916c2b0b04380d7d9c93bb8a9fe95d26/reproducibility.yml) · [Notebook submodule](https://github.com/YosefLab/PopV/tree/47b42f52e303d97e9bf16ba19787851cf44e1dc5) · [Archived software](https://doi.org/10.5281/zenodo.12561242)

## Retrain and annotate

Supply raw nonnegative integer RNA counts in `.X` and distinct, unique cell identifiers across reference and query. The release aligns genes by name. `--reference-label` names the reference `.obs` class column. Batch columns are optional. A query raw-count layer can be selected with `--query-layer`. The query needs no class labels.

```sh
java -jar omicsmatic.jar popv original \
  --reference cortex.h5ad --reference-label cell_type --reference-batch tissue \
  --query hippocampus.h5ad --query-batch tissue --mode retrain \
  --methods knn_on_scvi,scanvi,rf,svm,knn_on_scanorama,knn_on_bbknn,celltypist \
  --hvg 320 --cells-per-label 80 --epochs 2 --cores 1 --seed 13 --out mouse-retrain
```

Two epochs are used in the software qualification. For a new dataset choose and assess an appropriate training budget. Omitting `--epochs` uses each model's release defaults. `--onclass-epochs` controls the separate OnClass training budget. `--hvg 0` keeps shared genes. The default selects up to 4,000 highly variable genes. Raw cell counts, class balance and subjects represented in the reference affect the annotation.

With `--ontology DIR`, supply compatible `cl.obo`, `cl.ontology` and `cl.ontology.nlp.emb` and use exact Cell Ontology class names in the reference. Omitting `--methods` selects the release ensemble in its original order, including OnClass when ontology files are supplied. The eight released methods are CellTypist, kNN on BBKNN, kNN on Scanorama, kNN on scVI, OnClass, random forest, scANVI and SVM. The fitted CellTypist model is loaded locally from the training output. This prevents CellTypist 1.6.0 from downloading its unrelated registry when loading an absolute model path.

## Query with a trained reference

```sh
java -jar omicsmatic.jar popv original \
  --mode fast --query new.h5ad --trained-models mouse-retrain/models \
  --methods knn_on_scvi,scanvi,svm,rf,celltypist --cores 1 --out fast-run
```

Use only trusted model files. The historical release deserializes Python pickle and Torch objects. Fast mode always loads `scvi/model.pt` to recover the exact gene order, even if only SVM or RF is selected. The query must contain every trained gene. For `--mode inference`, also supply a reference with the training labels and batch definitions. The release unconditionally checks trained scVI, scANVI and OnClass feature sets. A partial training directory can therefore run some fast predictions while still being insufficient for inference.

**Fast OnClass requires a different mode in this release.** Its predictor writes `onclass_seen` while the consensus operation requests `popv_onclass_seen`. Choose ordinary inference or retraining for ontology voting. For fast plain predictions omit `--ontology` and OnClass.

## Outputs and warnings

- `predictions.tsv` contains retained query cells and the original classifier outputs. The majority and ontology agreement scores are counts of agreeing methods. Probability columns, when supplied, belong to the individual classifier.
- `methods.tsv` records method order and both ordinary and reference-seen prediction keys. For OnClass, ordinary and seen labels can differ. Plain majority voting consumes the seen labels. Ontology voting consumes the ordinary labels.
- `query-status.tsv` accounts for every submitted query cell. The original retrain/inference preprocessing excludes batches containing at most eight cells and removes cells with fewer than 30 total counts after gene alignment. Use this table to check losses. The release's internal low-count diagnostic records a different threshold of ten.
- `models/` contains the original trained model files from retraining. `runtime.tsv`, `caller.log`, the manifest and any `WARNINGS.md` document the environment and actual run. Both alignment and prediction logs can contain cell identifiers.
- **SKIP3** identifies missing inputs, models or runtime dependencies. Restore the named resource and choose a new output directory. **FAIL2** covers invalid count data, inconsistent labels, unsupported fast ontology inference and failed analyses. Inspect the diagnostic and `caller.log`. A failed or partial run publishes no prediction table.

The release's no-ontology preprocessing tries to use Boolean `True` as a context manager. For plain voting, the adapter gives preprocessing a temporary empty file solely for the release's file-existence check, then disables the three stored ontology fields before classification. No ontology file contents enter this mode. The adapter also calls `annotate_data(save_path=None)` and exports the returned fields because the release's built-in CSV exporter requests `popv_parent` even when plain voting has not produced a parent label. [Source preprocessing](https://github.com/YosefLab/PopV/blob/1aed0ffaf2464b1af7e2abd508e4f144262ed82a/popv/preprocessing.py) · [Source annotation](https://github.com/YosefLab/PopV/blob/1aed0ffaf2464b1af7e2abd508e4f144262ed82a/popv/annotation.py)

## Restore and verify

The adapter defaults to `$HOME/.local/opt/omicsmatic/popv/0.2.2/bin/python` when present. Otherwise select the interpreter with `--python`. Installation requires Linux x86-64, an available Python 3.9 interpreter with venv, and working C/C++ compilers and linker. The scientific release carries the MIT license. The original import eagerly loads specialist libraries even for a two-classifier analysis. The pinned CPU runtime includes scVI-tools, TensorFlow, PyTorch, OnClass, Scanpy, CellTypist and the historical scikit-learn. [Installation script](../../../tools/literature/popv/original_install.py) · [CPU package lock](../../../tools/literature/popv/original_requirements.txt) · [Runtime audit](ORIGINAL-RUNTIME.json)

```sh
python3 tools/literature/popv/original_install.py \
  --python39 /path/to/python3.9 --prefix "$HOME/.local/opt/omicsmatic/popv/0.2.2" \
  --stage /path/to/new/install-staging
```

The independent biological benchmark transfers labels from somatosensory cortex to hippocampal CA1 in the public Zeisel mouse atlas. Its four prespecified labels are interneuron, oligodendrocyte, microglial cell and pyramidal neuron. The final label pools the two tissue-specific source pyramidal subclasses. Selection uses original cell IDs within each class, capped at 80 reference and 40 query cells. The reference has 320 cells and the query has 134. Four feature rows with repeated names are excluded. The source records identify tissue, while individual animal assignments are unavailable for this split. The test compares the original methods, consensus outputs and uncertainty columns on the same observations. [Mouse atlas](https://doi.org/10.1126/science.aaa1934) · [GEO raw counts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60361) · [Reference restore commands](ORIGINAL-REFERENCES.json) · [Direct comparison](ORIGINAL-COMPARISON.json) · [Failure controls](ORIGINAL-DIAGNOSTICS.json)

All 14,204 per-cell fields across seven configurations matched the direct package output. The eight-method ontology ensemble assigned the original class to 129 of 134 query cells. In this same run, OnClass's ordinary label differed from its reference-seen label in every query cell. All 134 output rows and the two fitted classifiers also reproduced after restoration to a clean Python prefix. [Direct comparison](ORIGINAL-COMPARISON.json) · [Clean-install recovery](ORIGINAL-RESTORE.json)
