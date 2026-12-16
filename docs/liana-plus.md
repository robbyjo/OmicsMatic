# LIANA+ signaling programs in the human gut atlas

The [R046 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) used LIANA+ 1.0.4 on remapped small-intestine measurements. The commands below implement the [pooled cell-pair analysis](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/2.CCC.ipynb#L184-L405) and [factorization](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/9_Cell_cell_Communication_analysis/3_LIANA%2B/2.CCC.ipynb#L438-L562). They estimate expression-based interaction scores. They cannot demonstrate physical contact or causal signaling.

**SKIP3** means a file, Python executable or provider is missing or incompatible. Restore the indicated file or install the [tested packages](literature/liana-plus/requirements.txt) in an isolated Python 3.11 environment where permitted. **FAIL2** means the inputs or run failed validation. Fix the reported issue and retry in a new output directory. Read `analysis-status.json`, `WARNINGS.md` when present and the successful provider run's `engine.log`. Keep cell barcodes and input files in approved storage.

## Infer pooled interactions

Use a trusted H5AD with curated small-intestine cells and unique barcodes. Filter samples, condition groups and doublets upstream. Include human gene symbols as unique feature names, untransformed counts in `layers["raw"]`, and complete observation fields `donorID_unified`, `disease_simple` and `level_3_annot`. Ensure the labels match the study categories exactly. Ampersands are reserved as separators. Retain cell order and categorical levels for reproducible sampling.

```sh
java -jar omicsmatic-0.4.1.jar liana-plus infer --h5ad counts.h5ad \
  --python /path/to/env/bin/python --out communication
```

The released notebook refines the article's donor grouping by disease. Each unique cell type, donor and disease combination contributes up to 50 cells, sampled without replacement using seed 1337. Scanpy normalizes to 10,000 counts per cell and applies the natural log of one plus that value. The analysis pools selected cells across donors and diseases. It does not test a difference between conditions.

A directed pair qualifies when its source is `Mucous_gland_neck` or its target is `Mucous_gland_neck` or `Epithelial_stem`. This includes self-pairs. The installed [LIANA+ provider](https://pypi.org/project/liana/1.0.4/) applies consensus rank aggregation with its bundled human resource, minimum five cells per identity, 5% expression threshold and 1,000 permutations. The adapter uses one worker instead of the notebook's 40. Allow extra time on large datasets with `--timeout SECONDS` (default 7200 per operation).

Check `cells.tsv` and `requested_pairs.tsv` against the label distribution. Review resource overlap and excluded groups in the log. The full provider scores are in `interactions.tsv`. An absent interaction may reflect filtering. Package versions and the bundled resource checksum are in `versions.tsv`.

## Fit programs

```sh
java -jar omicsmatic-0.4.1.jar liana-plus programs \
  --interactions communication/interactions.tsv --python /path/to/env/bin/python --out programs
```

The native Java pivot uses `source` and `target` for rows and `ligand_complex` and `receptor_complex` for columns. Each present cell-pair and molecular-pair combination needs one nonnegative finite `lr_means`. Absent combinations are zero-filled. Duplicate combinations fail. The factorization uses the mean expression matrix in the original float32 precision. To generate only this matrix from a tab-separated table, run without Python.

```sh
java -jar omicsmatic-0.4.1.jar liana-plus matrix \
  --interactions communication/interactions.tsv --out pivot
```

LIANA+ tests ranks 1 through 40 with a 1,000-iteration limit and seed 1337. Inspect mean absolute reconstruction errors in `errors.tsv` and the estimated knee in `rank.txt`. `factor_scores.tsv` gives each directed cell pair's scores, while `factor_loadings.tsv` describes the ligand–receptor pairs in each factor. Check for convergence warnings, ranks exceeding matrix dimensions and unstable factors before interpretation. The workflow ends with these programs. Pathway scoring with decoupler and differential expression require separate analyses.

[Reproduce the software checks](literature/liana-plus/README.md)
