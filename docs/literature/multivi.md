# MultiVI joint RNA and ATAC embedding

**Check the software version first.** [R021](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) reports a MultiVI embedding of paired snRNA and chromatin accessibility measurements via scVI 0.6.8. The [scvi 0.6.8 Python wheel](https://pypi.org/project/scvi/0.6.8/#files) contains no MultiVI implementation. The inspected [authors’ repository](https://github.com/Teichlab/skeletal_dev_atlas/tree/b1d827db1cbafc193843b28b0b5e378f439bf1ef) gives no executable MultiVI training recipe. The historical runtime, exact feature selection, batch design and fitting settings remain unresolved.

This adapter trains the original [scvi-tools 1.4.0 MULTIVI model](https://docs.scvi-tools.org/en/1.4.0/api/reference/scvi.model.MULTIVI.html) on prepared paired data. This is a separate operation from [ATAC-only BBKNN](bbknn/R021.md) and scVI expression models. The settings below illustrate how to run the command. They cannot establish equivalence to the published study embedding.

## Installation and diagnostics

**SKIP3** means a prerequisite is missing or incompatible. Restore the named file, layer or batch field. If software installation is permitted, use the [pinned environment](multivi/requirements.txt). Otherwise skip the analysis. **FAIL2** means invalid input, a model error or a failed output check. Check the reported issue before retrying with a fresh output folder. Inspect stderr, WARNINGS.md and analysis-status.json. Failed fits publish no partial embeddings.

The tested environment is Windows x86-64 with CPython 3.11.8, CPU PyTorch 2.8.0 and 79 pinned distributions. Use a trusted virtual environment. The command never installs packages.

```powershell
py -3.11 -m venv .multivi
.multivi\Scripts\python.exe -m pip install -r docs/literature/multivi/requirements.txt
.multivi\Scripts\python.exe -m pip check
```

## Prepare the inputs

Supply two distinct trusted H5AD files with cells in rows and features in columns. Each matrix must contain nonnegative integer counts. The command accepts dense or canonical sparse matrices. Use `--rna-layer` or `--atac-layer` to select named count layers when X contains normalized data. The command cannot detect every transformation that preserves integer values.

* Use unique, nonblank cell and feature IDs. Every cell must occur exactly once in each matrix and have positive total counts in both modalities. The command never intersects cell sets, imputes missing modalities or drops cells.
* Ordered matching is the default. Use `--align by-id` only after confirming that the cell names identify the same nuclei. It reorders ATAC rows to the RNA order. Review the one-based row mapping in cells.tsv.
* Supply `--batch-key` to use a complete categorical column of **RNA obs** as the batch. If omitted, all paired cells form one batch. The study's ATAC-only correction choices do not establish its MultiVI batch design.
* Select the features and perform quality review before fitting. Both inputs are loaded into memory and the selected matrices are converted to float32 CSR. Account for network dimensions, training batches and total features when sizing memory. Atlas-scale memory and run time were not tested.

```powershell
java -jar omicsmatic-0.4.1.jar multivi embed --rna rna.h5ad --atac atac.h5ad --rna-layer counts --batch-key batch --python .multivi\Scripts\python.exe --epochs 100 --latent 16 --batch-size 128 --seed 13 --timeout 10800 --out fit
```

## Interpret the output

The adapter uses MuData, `fully_paired=True`, a fixed number of training epochs, all cells in training, no early stopping, one CPU thread and deterministic trainer settings. Model architecture and likelihood choices otherwise follow scvi-tools 1.4.0. The seed defaults to 0, minibatch size to 128 and timeout to 3,600 seconds. Specify both `--epochs` and `--latent`.

* joint.tsv and variance.tsv contain the joint latent posterior mean and variance for each cell and latent component. Java checks agreement with the cell map, ordered dimensions, finite entries and positive variances.
* cells.tsv records source row numbers and the counts of nonzero features per cell. history.tsv records one training loss per epoch. These losses do not measure held-out performance.
* Check versions.tsv and runtime.log for runtime versions and original library warnings. Runs shorter than the default 50-epoch KL warm-up warrant special care. Check fit stability across runs and batch choices. Outputs cover embeddings and diagnostics only. Reusable model checkpoints and query projection are outside this command.

## Reproduce the software comparison

Run [verify.py](multivi/verify.py) inside the same Python environment. It compares an independent direct MULTIVI fit with a packaged run using a named sparse RNA layer, two batches and a reordered sparse ATAC matrix. The controlled example uses 80 synthetic cells, 18 genes, 36 regions, four latent dimensions and two epochs. The verifier checks 80 pairings, 320 means, 320 variances and two training losses. It also rejects mismatched order and fractional counts, checks missing-layer skips, and confirms that rejected fits publish no result tables. The initial CPU harness comparison matched the direct fit exactly for all checked numbers. The short run tests software behavior only. No human study matrix is used.

```powershell
.multivi\Scripts\python.exe -I -B docs/literature/multivi/verify.py --jar omicsmatic-0.4.1.jar --out checked.json
```
