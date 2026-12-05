# scE2G v1.3 model provenance and validation

The native scorer includes the ordinary `multiome_powerlaw_v3` and `scATAC_powerlaw_v3` logistic models from scE2G release 1.3, commit `754ce2af985d201cf1a2e3e692aed09d233a16f1`. Each model bundle contains its six ordered coefficients, intercept and 10,000-point score calibration. The redistribution includes the original Engreitz and Andersson Labs MIT license. [Source release](https://doi.org/10.5281/zenodo.18320555) · [Original model files](https://github.com/EngreitzLab/scE2G/tree/754ce2af985d201cf1a2e3e692aed09d233a16f1/models) · [Author license](https://github.com/EngreitzLab/scE2G/blob/754ce2af985d201cf1a2e3e692aed09d233a16f1/LICENSE.txt)

| Released model | Final input feature | Expression filter used for its released B-cell predictions | Published score cutoff |
| --- | --- | --- | ---: |
| Multiome power law | `ARC.E2G.Score` | Keep the normalized score when `RNA_pseudobulkTPM >= 1` | 0.177 |
| ATAC power law | `ABC.Score` | Disabled, including when the input has an RNA column | 0.174 |

Both models begin with `numTSSEnhGene`, `normalizedATAC_prom`, `numNearbyEnhancers`, `ubiqExpressed` and `numCandidateEnhGene` in that order. The original model’s class labels are 0 and 1. Its positive-class probability is the raw score. The original pipeline reads the score and expression cutoffs from marker filenames in each model directory. [Multiome release](https://github.com/EngreitzLab/scE2G/tree/754ce2af985d201cf1a2e3e692aed09d233a16f1/models/multiome_powerlaw_v3) · [ATAC release](https://github.com/EngreitzLab/scE2G/tree/754ce2af985d201cf1a2e3e692aed09d233a16f1/models/scATAC_powerlaw_v3) · [Threshold reader in the pinned dependency](https://github.com/EngreitzLab/ENCODE_rE2G/blob/ab8cc1d513331331a2825f5ea904227e132bca68/workflow/rules/utils.smk)

## Reproducing the portable models and software controls

`export_models.py` checks the six release files against their SHA-256 digests before opening either trained model. It verifies the estimator type, binary classes, feature names and order against the author’s feature table. It uses the author environment’s pandas decimal parser for the released quantile data, then checks that every exported quantile and score reads back to exactly the same binary64 value. The Java process reads JSON and gzip-compressed TSV resources. [Exporter](../../../tools/literature/sce2g/export_models.py)

Use the scikit-learn 1.2.1, pandas 1.5.3, NumPy 1.21.6 and SciPy 1.10.1 environment for upstream validation. In `original/`, place `run_e2g_cv.py` and the two directories bearing the released model names. Each directory requires `feature_table.tsv`, `model.pkl` and `qnorm_reference.tsv.gz`. Run the following in new output directories.

```sh
python tools/literature/sce2g/export_models.py original portable-models
python tools/literature/sce2g/score_controls.py original software-controls omicsmatic.jar
```

Ten deterministic software controls use the unmodified author functions as the numerical reference. They cover saturated zero and one probabilities, tied ranks, signed features, missing and infinite features, a missing TPM column, a disabled expression cutoff, equality at the cutoff, interleaved groups, and a singleton. Both models matched every finite score exactly and retained every nonfinite state in the same output row. In the singleton controls the raw score is finite and the normalized score is missing because the rank denominator is zero. [Upstream scoring code](https://github.com/EngreitzLab/scE2G/blob/754ce2af985d201cf1a2e3e692aed09d233a16f1/workflow/scripts/model_application/run_e2g_cv.py) · [Comparison program](../../../tools/literature/sce2g/score_controls.py) · [Software-control results](SOFTWARE-COMPARISON.json)

## Replaying the public B-cell data

The authors deposited separate complete B-cell candidate tables for ATAC and Multiome. Start with the six named predictors of the relevant published table. Each expression threshold and score cutoff in the table above applies to its own model. To retain the authors’ rank denominator, include the entire released table for that cell type. The program excludes the deposited scores from model inputs and preserves the original row order. The comparison checks original versus deposited, native versus original, and native versus deposited scores, including every cutoff decision. [Public B-cell predictions](https://data.broadinstitute.org/scE2Gpredictions/PBMC_9_Cell_Types/scE2G/) · [Multiome and source-code recovery](P153-BCELL-REFERENCES.json) · [ATAC recovery](P153-ATAC-REFERENCES.json)

Within the `original/` directory, name the complete released tables `PBMC_ATAC_17_B.tsv.gz` and `PBMC_multiome_17_B.tsv.gz`. The Multiome receipt calls the latter object `PBMC_17_B.tsv.gz`. Use either model alias in the commands below. Keep the generated tables and `study-comparison.private.json` in the approved private results location.

```sh
python tools/literature/sce2g/score_study.py original private/atac atac original
python tools/literature/sce2g/score_study.py original private/atac atac native --jar omicsmatic.jar
python tools/literature/sce2g/score_study.py original private/atac atac compare --jar omicsmatic.jar
```

These commands start from previously quantified candidate pairs. The public [GWAS handover](GWAS-BENCHMARK.md) describes the separate study-level benchmarking operations.
