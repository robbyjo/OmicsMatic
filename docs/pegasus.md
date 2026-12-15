# Pegasus single-cell RNA analysis

Use `java -jar omicsmatic.jar pegasus --help` to list the available commands. Choose a new output directory with `--out`.

## Java normalization from 10x counts

```sh
java -jar omicsmatic.jar pegasus log-norm --matrix matrix.mtx.gz --features features.tsv.gz --barcodes barcodes.tsv.gz --percent-cells 0.05 --norm-count 100000 --out normalized
```

Supply a genes-by-cells Matrix Market coordinate matrix with feature and barcode tables in matching order. Typed 10x features select Gene Expression. The command writes `matrix.mtx`, `features.tsv`, `barcodes.tsv`, `gene-qc.tsv` and `cell-scales.tsv`. Keep the input separately for raw counts. The default robust-gene threshold is 0.05 percent of cells and the target count is 100,000.

## Commands using the original Python library

Each command takes `--input FILE.h5ad` containing one RNA modality. A successful run writes `data.h5ad`, `summary.json`, `analysis-status.json` and `runtime.log`. The summary records the versions of Pegasus and PegasusIO, matrix dimensions, ordered axis hashes and operation-specific results. `--python` selects an interpreter, `--expected-version` checks the Pegasus release and `--timeout` sets the maximum runtime in seconds (default 3600).

| Operation | Input and result |
| --- | --- |
| `qc-original` | Supply counts. Pegasus calculates cellular gene and UMI counts and QC flags. Use `--min-genes`, `--max-genes`, `--min-umis`, `--max-umis`, `--mito-prefix` and `--percent-mito` for thresholds. Gene and UMI minima are inclusive and maxima are exclusive. `--select-singlets true` applies the upstream singlet selection using `demux_type`; `--filter true` retains the passing cells. The default keeps cells with their QC annotations. |
| `normalize-original` | Supply counts. Calls `identify_robust_genes` with `--percent-cells`, then `log_norm` with `--norm-count`. Defaults are 0.05 percent and 100,000. Matrix storage and raw backup follow the installed release. |
| `pca-original` | Supply normalized expression and a Boolean feature mask. The default mask is `highly_variable_features`. Select another with `--features FIELD` or every feature with `--features all`. `--components` defaults to 50. Read PCs from `obsm["X_pca"]`. |
| `signature-original` | Supply normalized expression with human gene symbols. `--signature` selects `cell_cycle_human`, `mitochondrial_genes_human` or `ribosomal_genes_human`. The upstream package supplies the corresponding gene sets and reports scores in `obs`. `--bins` defaults to 50. |
| `doublets-original` | Uses upstream `infer_doublets`. Supply a processed H5AD with the raw-count matrix required by the release. Pegasus 1.7.0 expects `raw.X`. `--channel-attr FIELD` runs groups separately and `--clust-attr FIELD` tests cluster enrichment. Set `--mark true` to additionally call `mark_doublets` and write `obs["demux_type"]`. Small groups below `--min-cells` (default 100) retain upstream zero scores and are recorded in the summary. |
| `atlas-original` | P021 used normalized expression with a feature mask, numeric `n_counts`, `percent_mito`, `cycle_diff`, and the batch column `Source`. Optionally supply the upstream-selected feature IDs via `--feature-list ids.txt[.gz]` (one exact ID per line). The command sets the Boolean mask by index membership in input feature order and reports the matched count. The authors selected 6,000 HVGs upstream using Scanpy. Pegasus calculates 30 PCs by default. The authors’ elbow rule chooses the number passed to Harmony, neighbors and UMAP. Regression removes the three covariates before Harmony integration across Source batches. The L2 graph and UMAP request 100 neighbors by default. The summary field `details.neighbors` gives the requested K. Pegasus can reduce the number stored for small datasets. |
| `cluster-original` | Supply counts from one sample and choose `--method leiden` or `--method louvain`. The Pegasus 1.5.0 `cluster` CLI performs QC, robust-gene normalization, feature selection, PCA, graph construction and clustering. Set QC bounds, `--components`, `--neighbors`, `--resolution` and `--top-features` for the input. `--no-hvf true` requests the upstream option to skip HVF selection. |
| `r045-original` | Start with one normalized singlet H5AD after the R045 authors’ QC, gene exclusions, Scrublet and DoubletDetection. `--hvf-mode published` passes their exact `consider_batch=True` keyword. Pegasus 1.5.0 rejects it. `--hvf-mode channel` explicitly requests the available `batch="Channel"` API and records the change. The remaining steps call PCA, Harmony, full-speed neighbors, Leiden and full-speed UMAP. The receipt records the representation returned by Harmony, including its same-batch PCA fallback. This command ends at clustering and embedding. |

QC, normalization, standalone PCA and doublet inference default to Pegasus 1.7.0. Atlas integration defaults to 1.10.1, the version named when importing the 6,000 selected features. Signature scoring defaults to 1.8.1. Both single-sample clustering commands require 1.5.0. Choose component and neighbor counts suitable for the input. The original full-speed neighbor search can vary with threading.

```sh
java -jar omicsmatic.jar pegasus qc-original --input counts.h5ad --python /path/to/pegasus/bin/python --min-genes 200 --mito-prefix MT- --percent-mito 15 --filter true --out qc
java -jar omicsmatic.jar pegasus normalize-original --input qc/data.h5ad --python /path/to/pegasus/bin/python --out normalized-h5ad
java -jar omicsmatic.jar pegasus pca-original --input normalized-h5ad/data.h5ad --python /path/to/pegasus/bin/python --components 30 --out pca
```

P024 Methods describe default Pegasus normalization. The released script calls Scanpy normalization with its default target, then `log1p`. P024’s doublet script groups by `Channel`, tests the resolution-specific Leiden labels and calls `mark_doublets`. A subsequent `qc-original --select-singlets true --filter true` applies the singlet filter. P104 lists Pegasus and Scanpy together for downstream processing. P021 reports separate Pegasus versions for integrated analysis and QC/signature calculations. R045’s per-sample script calls the Python API. R027 explicitly names `infer_doublets` and leaves the Pegasus version unspecified. [P024 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/) · [P104 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649572/) · [P021 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600939/) · [P024 doublet workflow](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/2_taxonomy/PsychAD_pegasus_end2end_4_scrublet.py#L47-L70) · [P021 atlas source](https://github.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/blob/cf7eb72b1391ce8ad53cc0da62203d14df56d629/visualizations/calculate_UMAP.py#L113-L127) · [R045 single-sample source](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/RNA/onesample_clustering.py#L112-L123)

## Warnings and recovery

**SKIP3** means an input file or required runtime is unavailable. Read `WARNINGS.md` for the missing prerequisite. Install `pegasuspy` at the requested version in an allowed environment, add its compatible dependencies and rerun with that environment’s `--python`. Harmony integration uses `harmony-pytorch`. The clustering backends use `leidenalg` or `louvain`. If installation is unavailable, keep the skip report. [Upstream installation and usage](https://pegasus.readthedocs.io/en/release/)

**FAIL2** means invalid options or data, a failed upstream call or failed output validation. Correct the reported cause and use a new output directory. Failed and skipped runs publish diagnostics. Successful runs may include upstream warnings in `WARNINGS.md`; review them before interpreting the result.
