# Run SysVI on the public mouse and human pancreas benchmark

The scvi-tools tutorial integrates pancreatic islet single-cell expression from mouse and human. Its H5AD contains 10,000 cells and 1,768 expression features. Use the normalized matrix in `X`, species (`system`) as the main batch, and the within-species `batch` column as a categorical covariate. Use the [pinned dataset](https://github.com/theislab/cross_system_integration/tree/e2958d3f18aa2971d1cb9dd7e191e998d0969678/tutorials/data) and the [upstream tutorial](https://docs.scvi-tools.org/en/stable/tutorials/notebooks/scrna/sysVI.html).

## Reproduce the benchmark

Set `PY` to the Python interpreter in the qualified scvi-tools 1.3.0 environment and `JAR` to the OmicsMatic executable JAR. The model uses the tutorial's five-component VampPrior, 200 epochs, validation every epoch and cycle-consistency loss weight 5. This benchmark fixes seed 0 and two CPU threads for both independent fits. The upstream tutorial has been run with other software versions. [Environment setup](ORIGINAL.md) · [Dataset checksum and generation](TUTORIAL-REFERENCE.json)

```sh
"$PY" tools/literature/sysvi_tutorial_reference.py --out inputs
DATA=inputs/mouse-human_pancreas_subset10000.h5ad
"$PY" tools/literature/sysvi_tutorial_direct.py --input "$DATA" --out original --threads 2
"$PY" tools/literature/sysvi_tutorial_package.py --input "$DATA" --out packaged \
  --jar "$JAR" --python "$PY" --threads 2
"$PY" tools/literature/sysvi_tutorial_compare.py --input "$DATA" --jar "$JAR" \
  --direct original --fit packaged/fit --restored packaged/restored \
  --encoded packaged/encoded --out comparison.json
```

The independent fit calls the upstream Python API directly. The second fit calls the same release through the packaged CLI, saves the original model and exports its encoder. The comparison matches the ordered cell identifiers and all 15 posterior means per cell. It also checks predictions from the reloaded original model and from Java. Each run needs a new output directory. [Packaged checks](PACKAGED-VALIDATION.json) · [Java encoder](NATIVE.md)

The neighborhood summaries use 15 nearest neighbors per cell in normalized-expression PCA space or in the latent representation. Pairs contribute only when both cells have a deposited cell-type annotation. The two measures report the fraction of pairs sharing a cell type and the fraction crossing species. These descriptive fractions depend on the benchmark's cell composition.

**If a run stops**, read `WARNINGS.md` in its output directory. For exit 3, supply the missing input, Python environment or requested device. For exit 2, inspect the input and the original training diagnostic. Rerun with a new output directory after correcting the reported problem. For Python-free prediction, supply the exported `encoder.h5` and expression for every selected training gene.

## Results

The qualified fit included 9,000 training and 1,000 validation cells. All 10,000 cells were embedded. Across 150,000 coordinates, the largest absolute difference from independent scvi-tools training was 5e-09. Reloading the packaged model differed from its fit by 0, and the native Java encoder differed by 3.34e-06. The epoch-level comparison covers 14 training and validation metrics. [Full comparison](TUTORIAL-RESULTS.json) · [Verified results archive](TUTORIAL-ARCHIVE.json)

Of the 10,000 cells, 10,000 had a cell-type label. In PCA space, 94.3% of eligible neighbor pairs shared a cell type and 0.2% crossed species. In the SysVI space those fractions were 94.3% and 22.6%. [Pair counts and joint fractions](TUTORIAL-RESULTS.json)
