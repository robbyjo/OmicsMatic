# Pegasus validation on measured human PBMC counts

The public OmicsMatic 0.4.1 JAR with SHA-256 `6bc0d88953d551b3d6fa84b177be3145458a4e7ad661f821e54de1456de3a214` produced **27 H5AD files identical byte for byte** to independent calls to Pegasus. The comparisons exercised eight original-runtime commands across four Pegasus releases. Seeds and thread counts were fixed. [Portable comparison program](../../../tools/literature/pegasus_upstream_validation.py)

| Use | Cells and genes examined | Result |
|---|---|---|
| QC and count normalization, 1.7.0 and 1.8.1 | All 2,700 cells and 32,738 genes in PBMC3k | A 300-gene minimum, 2,000-gene upper bound and 8% mitochondrial threshold retained 2,669 cells. Normalization kept 16,634 expressed genes, identified 14,702 robust genes and used a target count of 100,000. |
| Cell-cycle, mitochondrial and ribosomal gene signatures, 1.7.0 and 1.8.1 | 512 cells from two libraries | Both editions matched their own upstream cell-level scores, background matrices, and cell-cycle classifications. |
| Doublet inference and singlet filtering, 1.7.0 and 1.10.1 | 256 measured cells from each library | Both editions predicted five doublets and retained 507 singlets. Raising the minimum to 300 cells per library skipped both groups and produced Pegasus's zero-score placeholders with a warning. |
| P021-style PCA, regression, Harmony, graph and UMAP, 1.7.0 and 1.10.1 | 512 cells, 12,985 expressed genes, two real library labels | Every PCA loading, regressed coordinate, corrected embedding, sparse graph and UMAP coordinate agreed. In 1.10.1, the elbow selected seven components with all robust genes and four with a measured 6,000-gene selection. A shuffled list containing those 6,000 genes and one absent ID preserved source order and reported the unmatched ID. |
| Single-sample graph clustering, 1.5.0 | All 2,700 PBMC3k barcodes | With the original CLI filters and 500 selected features, Leiden and Louvain each found 11 clusters in 2,482 retained cells. Both matched their own original labels. |
| R045 analysis suffix, 1.5.0 | The 512-cell, two-library panel | The published HVF keyword produced the original incompatibility. Explicitly choosing `--hvf-mode channel` allowed the upstream PCA, Harmony, graph, Leiden and UMAP calls to complete. This benchmark used independent blood-cell data. The separate paper-data replay covered all 7,596 nuclei from deposited sample MS0007NN and matched all 14 cluster labels and both embeddings. [Study inputs and scope](STUDIES.md) |

The two 10x libraries contain cells from the same healthy donor. For the smaller workflow comparisons, 256 rows were selected at evenly spaced indices in each library. Every reference feature and its original order were retained before Pegasus filtering. Gene symbols provided the analysis axis and Ensembl identifiers remained in the feature table. Each edition received its own normalized upstream inputs. The P021-style feature-list check used HVGs computed on these public blood measurements. The requested neighborhood size was 100, and Pegasus 1.10.1 stored 21 neighbor indices per cell on this panel. [PBMC3k source and licence](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0) · [PBMC6k source and licence](https://www.10xgenomics.com/datasets/6-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0)

## Warnings and corrective action

- **SKIP3.** Missing Python, a mismatched Pegasus version and a missing H5AD each generated a warning and left the output H5AD absent. Use `--python` to select an interpreter that imports the requested `pegasuspy` version and provide an existing H5AD.
- **FAIL2.** Malformed HDF5, a QC filter removing all cells, an absent PCA feature mask, a feature list with no matches, and an unknown doublet channel each produced a warning and left the output H5AD absent. Check the file and the observation or feature identifiers named by the warning.
- **R045 source incompatibility.** The authors passed `consider_batch=True` to `highly_variable_features`. The original PyPI 1.5.0 function rejects this keyword. The published mode reports FAIL2. The explicit channel mode uses the supported `batch="Channel"` argument and records the substitution. A single Channel can cause upstream Harmony to return uncorrected PCA.
- A group below `--min-cells` has unestimated doublets. Use the emitted group counts and warnings when interpreting zero scores. Missing IDs in a partly matched atlas feature list also generate a warning.

## Reproduce

Use an isolated environment containing the chosen Pegasus release. The verified stack used Python 3.9.7, NumPy 1.23.5, pandas 1.5.3, SciPy 1.10.1 and scikit-learn 1.2.2. Pegasus 1.5.0, 1.7.0, 1.8.1 and 1.10.1 used PegasusIO 0.5.1, 0.6.0, 0.7.1 and 0.9.1, respectively. Harmony comparisons used harmony-pytorch 0.1.8 and CPU Torch 2.0.1. Original graph workflows used hnswlib 0.7.0, Leiden 0.8.10, Louvain 0.7.1 and igraph 0.9.10.

Acquire the two original Cell Ranger 1.1.0 archives. The program verifies their SHA-256 digests before reading the matrices. For the R045 study sample, use the 1.5.0 interpreter and replace the two PBMC archive arguments with `--r045-counts counts.h5ad` from the deposited MS0007NN sample. Run each edition in a fresh output directory. The optional `--cases` switch accepts comma-separated case names, for example `normalize` under 1.7.0 or `atlas-feature-list` under 1.10.1. The output contains direct and packaged H5ADs, per-case logs and `comparison.json`. [PBMC3k archive](https://s3-us-west-2.amazonaws.com/10x.files/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz) · [PBMC6k archive](https://s3-us-west-2.amazonaws.com/10x.files/samples/cell-exp/1.1.0/pbmc6k/pbmc6k_filtered_gene_bc_matrices.tar.gz)

```bash
"$PEGASUS_PYTHON" tools/literature/pegasus_upstream_validation.py \
  --jar "$OMICS_JAR" \
  --pbmc3k pbmc3k_filtered_gene_bc_matrices.tar.gz \
  --pbmc6k pbmc6k_filtered_gene_bc_matrices.tar.gz \
  --out comparison-1.7.0
```
