# Hierarchical human cell labels with snapseed

The [R020 Nature atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/) used preliminary marker-based labels for integration. This native Java command implements the AUROC hierarchy for a supplied clustering and expression table. It accepts the authors’ [Supplementary Data 1 hierarchy](https://raw.githubusercontent.com/theislab/neural_organoid_atlas/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/supplemental_files/Data_S1_snapseed_markers.yaml).

**The scoring rule matters.** The [study notebook](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig1_HNOCA_establishment/02_preprocessing_and_integration.ipynb) calls `annotate_hierarchy` with equal weights, maxima and no detection cutoff. The [original Python scorer](https://github.com/devsystemslab/snapseed/blob/1aab64bff950f7770d6edaf2f1c904820da73e73/snapseed/auroc.py) takes a weighted average, while the article describes a product. These rules can select different classes. The command defaults to `--rule notebook`. Choose `--rule product` for the article formula. Report the rule used.

## Run

```text
java -jar omicsmatic-<version>.jar snapseed annotate --expression cells.tsv --markers Data_S1_snapseed_markers.yaml --rule notebook --min-expr 0 --out labels
```

* Supply a tab-separated table with a header, one row per cell, unique `cell` identifiers, string `cluster` labels and a column per measured marker named exactly as in the hierarchy. Expression values must be finite and nonnegative. Use the same expression scale for all cells. The command expects the clustering and normalization to be complete.
* Supply a UTF-8 YAML mapping of class names. Each class has a nonempty `marker_genes` list and optionally a nested `subtypes` mapping. Quote strings with special YAML meanings. Lists are deduplicated within each type. The reader allows at most 32 hierarchy levels and one million code points, and rejects duplicate keys and collection aliases.
* Use a fresh output directory. No Python or GPU is required to run the command.

## Interpretation

At each [recursive step](https://github.com/devsystemslab/snapseed/blob/1aab64bff950f7770d6edaf2f1c904820da73e73/snapseed/annotate.py), each cluster is compared with the other cells routed into the same branch. Java stores nonzero float32 values by marker and computes tied midranks, including implicit zeros. This gives the cluster-versus-rest AUROC. Detection is the within-cluster fraction above zero. Compute the maximum AUROC and maximum detection independently across the measured markers of each candidate. The two maxima can come from different genes. A higher combined score wins. Exact ties go to the first sorted class. Small differences in float32 reduction order can affect near ties.

| File | Contents |
| --- | --- |
| `metrics.tsv` | Winning class, combined score, AUROC, detection, tie count and cluster size at each visited level, before masking. |
| `assignments.tsv` | One row per cluster with a separate label for each level. A blank means the branch ended or the detection threshold masked that label. All clusters remain visible for auditing, even those entirely masked. |
| `cells.tsv` | One row per input cell in the original order. Each level carries forward the last visible label if the next one is absent, following the notebook. |
| `missing-markers.tsv` | Requested markers missing from the expression header. |

The `--min-expr` value is between 0 and 1. Zero disables masking as in the notebook. A positive cutoff retains only detection strictly above that value, compared at the original float32 precision. Masking occurs after recursion. The standalone Python function has a different default of 0.1.

**Inspect WARNINGS.md and analysis-status.json before using labels.** A single-cluster branch has no comparison cells. The release returns NaN for AUROC and score and selects the first sorted class. Treat such labels and descendants as unsupported. A candidate without any measured markers receives zero maxima where AUROC is defined. Check marker identifiers and review ties before interpretation. SKIP3 means restore a missing input or skip the analysis. FAIL2 means correct invalid data or supply matching markers for every visited branch and retry in a fresh directory.

## Source comparison

[verify.py](snapseed/verify.py) runs the unmodified [snapseed source](https://github.com/devsystemslab/snapseed/tree/1aab64bff950f7770d6edaf2f1c904820da73e73) with synthetic measurements. It checks the published hierarchy and source files by SHA-256. Supply a checkout of the indicated commit as `--source`. Use the linked Supplementary Data 1 file as `--markers`. The reference environment used Python 3.11.18 with these packages.

```sh
python3.11 -m venv reference
reference/bin/python -m pip install jax==0.4.23 jaxlib==0.4.23 numba==0.60.0 numpy==1.26.4 scipy==1.11.4 scanpy==1.9.8 scikit-learn==1.4.2 pandas==1.5.3 anndata==0.9.2 matplotlib==3.8.4 pyyaml==6.0.2 umap-learn==0.5.5
python3.11 docs/literature/snapseed/verify.py --source snapseed-checkout --markers Data_S1_snapseed_markers.yaml --python reference/bin/python --java /path/to/java --jar omicsmatic.jar --work comparison --receipt report.json
```

On Windows use `reference\Scripts\python.exe`. Both output paths must be new. The comparison includes 912 synthetic cells in 76 clusters, all 60 distinct markers, and all 250 visited cluster-level assignments across five levels. It checks numeric scores within 0.000002, raw and carried labels, cutoff equality, conflicting score rules and failure handling. The original study expression matrix, clustering, atlas integration and benchmark were not rerun.
