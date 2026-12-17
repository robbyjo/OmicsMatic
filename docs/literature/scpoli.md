# scPoli and HNOCA-tools

Use `scpoli fit` to integrate batches with hierarchical annotations. Use `scpoli map` for the first partial adaptation and second-level label transfer in [R020](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/). The command combines the original model and mapper with exact CPU neighbor search and Java scoring.

**Check before running**

- Only load trusted scPoli checkpoints. Upstream pickle and Torch deserialization can execute code. Keep models, logs and cell identifiers private.
- Mapping requires explicit `--neighbors exact`. The [released CPU path](https://github.com/devsystemslab/HNOCA-tools/blob/fe38c52cf02f123efd6cb4ec13a8174979d9c1de/hnoca/map/wknn.py) takes indices from the second tuple element, where PyNNDescent supplies distances. A direct CPU run failed with a negative column index. Exact Euclidean search replaces neighbor selection. Ties and the GPU graph can give different predictions.
- Check RAM. The dense float32 reference takes about 12 GB per million cells before training overhead, copies and graph storage. Check convergence in `training.log`. Atlas-scale runtime is unverified.

## Runtime and input

Use a separate Python 3.11 environment. The comparison used 3.11.8 on Windows with [pinned dependencies](scpoli/requirements.txt) including scArches 0.6.1. The notebooks do not pin an exact build. The command uses plural arguments for conditions and embedding dimensions.

```text
python -m venv env
PYTHON -m pip install -r docs/literature/scpoli/requirements.txt
```

Replace PYTHON with the environment executable, such as `env/Scripts/python.exe`. For mapping, obtain the five unmodified Python files in [hnoca/map at fe38c52](https://github.com/devsystemslab/HNOCA-tools/tree/fe38c52cf02f123efd6cb4ec13a8174979d9c1de/hnoca/map) as a directory called MAP. Keep the original bytes. The command checks SHA-256 before importing them.

Use H5AD with unique text cell and gene identifiers, complete string `obs.batch` values and finite nonnegative prepared counts in `X`. Use distinct reference and query cell IDs and disjoint batch names. Prepare upstream quality control and normalization separately.

1. Prepare 3,000 ordered reference features with `snapseed_pca_rss_level_1`, `snapseed_pca_rss_level_12` and `snapseed_pca_rss_level_123` in `obs`. The [integration notebook](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig1_HNOCA_establishment/02_preprocessing_and_integration.ipynb) uses prepared length-normalized reference counts. The command fits 1,024 hidden units, 10 latent dimensions and five batch dimensions over seven epochs including five pretraining epochs.
2. For mapping, use the same reference with `obs.annot_level_2` and at least 100 cells. Supply the full prepared query before subsetting genes. The command adds a minimum of 200 detected genes before intersecting features. It discards extra features and uses the mapper helper to zero-fill absent genes. The notebook assumes the selected features exist. Inspect `filter.tsv` and `features.tsv`.
3. The [extension notebook](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig6_HNOCA-extended/hnoca_extended.ipynb) first adapts with 10 epochs including nine pretraining epochs. This is the supported stage. Its later sequential 20/18 adaptation and final joint reconstruction with the separate length-normalized layer are outside this command. All means here use X.

```text
java -jar JAR scpoli fit --python PYTHON --reference ref.h5ad --out fit
java -jar JAR scpoli map --python PYTHON --reference ref.h5ad --query query.h5ad --trusted-model fit/model --mapper MAP --neighbors exact --out mapped
```

Use fresh directories. Both modes write a model, posterior means in `latent.tsv` and condition embeddings in `batches.tsv`. Defaults are `--seed 333` and `--timeout-seconds 7200`.

Mapping also writes reference means, sampled latent coordinates and zero-based neighbor indices in reference row order. For each query, take its 100 closest reference cells in sampled coordinates. Weight each by the squared Jaccard similarity of the two 100-neighbor sets, including the reference cell itself in its search. Sum by label. `scores.tsv` lists nonzero, unnormalized scores. `predictions.tsv` includes the winner, score and tie indicator. The first maximum in `labels.txt` order wins.

**SKIP3** means a dependency is unavailable. Check the environment, versions and mapper files. Install only where permitted. Otherwise skip this analysis. **FAIL2** means the run failed. Check fields, model provenance, mapper bytes, memory and the explicit neighbor choice. Correct the cause and use a fresh directory. Use only exit 0 results after reviewing warnings.

## Reproduction check

Download the published [feature order](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/supplemental_files/scpoli_model_params/var_names.csv) and [sample embedding](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/supplemental_files/organoids_scpoli_herarchical123_sample_embedding.h5ad). Set `PYTHONHASHSEED=0` before starting Python.

```text
PYTHON -s -B -X utf8 docs/literature/scpoli/verify.py --java JAVA --jar JAR --mapper MAP --genes var_names.csv --batches organoids_scpoli_herarchical123_sample_embedding.h5ad --out verification.json
```

The verifier checks hashes, 3,000 gene names and the 396 × 5 public sample embedding. Independent fits on 576 synthetic reference and 321 synthetic query cells check embeddings, filtering at 199 and 200 genes, reversed order and 12 missing features. Exhaustive distances check 89,600 neighbor IDs. Supplying those IDs to the original weighting and transfer functions checks 1,280 scores and 320 predictions. No study cell profiles, pretrained checkpoint or original atlas labels were evaluated.
