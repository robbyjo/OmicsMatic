# TOSICA cell type annotation benchmark

**Use independent, held-out query profiles.** Check patient and study separation before interpreting any score. The [original training code](https://github.com/JackieHanLab/TOSICA/blob/6720058799889e7bbd5d253b2858d54d658cb4aa/TOSICA/train.py) resamples classes with replacement and takes the full balanced array from both split objects. Its internal validation accuracy therefore includes training examples. Only the separate query labels are used for the reported F1 and accuracy.

[R027, Cell type annotation benchmarking](https://pmc.ncbi.nlm.nih.gov/articles/PMC11864978/) identifies TOSICA 1.0.0 and the demo. The authors trained separate classifiers for kidney, PBMC CITE-seq and multi-study comparisons and evaluated F1 by study and cell type. Prepare the reference and test populations separately for each task. The command does not infer study exclusions, sample weights, ontology mappings or the exact checkpoint used in that paper.

## Run the benchmark

```
java -jar omicsmatic-<version>.jar tosica benchmark --reference train.h5ad --query heldout.h5ad --study dataset --pathways pathways.gmt --python /path/to/python --out benchmark
```

* Supply trusted local H5AD files with prepared human cell-by-gene expression in X. This command neither normalizes nor transforms the input. Use the same preprocessing and identifiers for both matrices. Use unique gene names, distinct study-qualified cell IDs and at least two cells per file. The query may contain extra genes. Every reference gene must occur in the query, which is reordered to match the reference.
* Supply string labels in the obs column selected by `--label` (default `Celltype`) for both files. Avoid labels parsed by pandas as numbers, Booleans or missing values. The reserved prediction `Unknown` cannot serve as a truth label. If `--study` is omitted all query cells form a single study. The example uses the query obs column `dataset`. Query truth labels never enter the model.
* Provide a matching tab-separated GMT with unique pathway names, description and gene IDs. The [demo](https://github.com/JackieHanLab/TOSICA/blob/6720058799889e7bbd5d253b2858d54d658cb4aa/test/tutorial.ipynb) uses the package’s human GO biological process collection. Supply the corresponding GMT for that setting. Each input line may contain at most 300 genes to enter the source mask. A minimum overlap of five distinct genes is needed. TOSICA adds a fully connected token and retains at most 300 tokens. At least one supplied pathway must pass the filters.
* The CPU adapter fits a new model for each task with the original seed of 1 and batch size of eight. Provide at least two classes and a balanced population large enough for one full batch. The defaults `--epochs 3 --checkpoint 0 --cutoff 0.1` follow the tutorial's three training epochs and first saved model plus the [prediction routine](https://github.com/JackieHanLab/TOSICA/blob/6720058799889e7bbd5d253b2858d54d658cb4aa/TOSICA/pre.py) threshold. Choose a zero-based checkpoint below the training epoch count. Below the cutoff, assignments become Unknown.
* Allow enough RAM and disk. Training densifies expression and may create several full copies. The query is read into memory and prediction runs on blocks of at most 10,000 cells, with numeric temporary IDs for the original AnnData constructor. Boundaries avoid a final one-cell block and the source's multi-block remainder issue. Original IDs are restored in order. Only checkpoints created in this run can be loaded. Temporary weights and logs are discarded. Increase `--timeout` from 3,600 seconds for long jobs.

**Warnings and failures.** Read WARNINGS.md and analysis-status.json. SKIP3 means a file, Python executable, package or dependency is unavailable. Restore the named prerequisite or install it if permitted, otherwise skip training. FAIL2 means check the pinned package source, input labels, gene overlap, sample separation and runtime messages before retrying in a new directory. Failed analyses publish no partial result tables.

## Inspect or recompute the statistics

```
java -jar omicsmatic-<version>.jar tosica metrics --input benchmark/predictions.tsv --out scores
```

This command runs entirely in Java. Supply one tab-separated row per cell with `cell_id`, `study`, `truth` and `prediction`. A cell ID may appear only once within a study. The benchmark also reports the maximum softmax score in `probability`. Treat it as a model score. It has no demonstrated probability calibration.

* `fit.tsv` records sample and feature counts, selected checkpoint, threshold and runtime versions. It is written by benchmark only.
* `metrics.tsv` reports one row for each observed truth label per study. F1 equals twice the number of true positives divided by the sum of observed and predicted counts. When a truth label has zero predictions its precision is NA and its F1 is zero.
* `accuracy.tsv` uses all query cells as the denominator, including unassigned predictions. `confusion.tsv` counts observed truth and prediction combinations and includes prediction-only labels. Unknown counts as a miss.

## Install and verify

The comparator uses the [MIT-licensed source](https://github.com/JackieHanLab/TOSICA/blob/6720058799889e7bbd5d253b2858d54d658cb4aa/LICENSE) at the [v1.0.0 tag](https://github.com/JackieHanLab/TOSICA/tree/6720058799889e7bbd5d253b2858d54d658cb4aa). Use an isolated environment. The [historical setup](https://github.com/JackieHanLab/TOSICA/blob/6720058799889e7bbd5d253b2858d54d658cb4aa/setup.cfg) pins earlier versions of Torch and NumPy. The example installs the original TOSICA code without those legacy dependency pins, using the [tested Windows environment](tosica/requirements.txt) with Python 3.11.8 and Torch 2.6.0 CPU. An upstream pandas.value_counts deprecation warning was observed during fitting.

Download the pinned source and preserve the original Python file bytes. Use the directory containing setup.py in the third command.

```
uv venv --python 3.11.8 tosica-env
uv pip install --python tosica-env/Scripts/python.exe -r docs/literature/tosica/requirements.txt
uv pip install --python tosica-env/Scripts/python.exe --no-deps --no-build-isolation /path/to/TOSICA-source
tosica-env/Scripts/python.exe -I -B -X utf8 docs/literature/tosica/verify.py --jar omicsmatic-<version>.jar --out verification.json
```

[verify.py](tosica/verify.py) trains the upstream classifier directly and compares it with a separate run through the JAR. It uses 96 synthetic training profiles, 51 held-out queries, 30 features, three synthetic gene sets and two test studies. The JAR receives a sparse query with reversed gene columns. All 51 predicted labels and model scores matched in the tested environment. All six F1 comparisons agreed with scikit-learn within 1e-12. The checks cover method behavior on controlled inputs. The paper’s original human cohorts and reported accuracies were not reproduced.
