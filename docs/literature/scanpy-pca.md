# Scanpy PCA in Java

`scanpy-tools pca` takes a prepared expression layer, fits centered principal components on the chosen genes and writes scores for every cell. The command runs inside the JAR without Python. Use the [original Scanpy workflow](SCANPY_CATALOG_INTEGRATION.md) for direct H5AD input or to replay specific Python operations.

**Check the layer and mask before fitting.** Normalize, transform, regress and scale as appropriate for the analysis first. This command centers columns. It does not standardize their variance, select genes automatically or correct batch effects. In Scanpy a feature mask can come from AnnData metadata. Supply it explicitly here. Omitting `--mask` includes every gene.

## Try a masked fit

Save these three tab-separated files. The matrix cell order differs from the metadata order, and the high-variance feature D is excluded.

**expression.tsv**

```text
gene	e	c	a	b	d
A	5	5	0	5	5
D	0	0	500	0	0
B	0	0	1	4	0
C	0	3	1	1	0
```

**cells.tsv**

```text
cell
a
b
c
d
e
```

**features.tsv**

```text
gene	highly_variable
C	true
A	true
B	true
D	false
```

Replace `omicsmatic.jar` with the executable JAR path and use a new output directory.

```sh
java -jar omicsmatic.jar scanpy-tools pca --matrix expression.tsv --cells cells.tsv --mask features.tsv --mask-column highly_variable --components 2 --dtype float64 --exclude-pcs 1 --out fit
```

Cell a has PC1 score −4. Cell b has PC2 score 3. The PC variances are 5 and 3, and the selected genes have total variance 9.5. PC1 accounts for 52.63% of the variation and PC2 for 31.58%. The full fit retains both PCs. The downstream table keeps PC2 under its original name. D has two zero loadings.

## Inputs

- Dense expression TSV has a `gene` header followed by unique cell IDs. `--cells` has a unique `cell` column. Cells must agree exactly. Scores follow metadata order.
- For coordinate Matrix Market use `--matrix matrix.mtx --genes genes.tsv --cells cells.tsv`. Supply a real or integer general matrix with genes in rows and cells in columns. The `gene` and `cell` columns give axis order. Absent coordinates are zero. Duplicate coordinates, nonfinite values and duplicate IDs fail. Dense TSV and Matrix Market may be gzip compressed.
- Use `--mask genes-to-use.tsv` for an exact one-column `gene` roster. With `--mask-column NAME`, provide a complete table containing `gene` and one true/false or 1/0 value for every input gene. Rows can be reordered. Unknown and duplicate IDs fail. Selected genes follow expression order.
- Set `--components K` below both the cell count and selected gene count. The default is the smaller of 50 and the smaller dimension minus one. At least two cells, two selected genes and positive total variance are required.

## Results and selection

| File under `results/` | Interpretation |
|---|---|
| `gene-mask.tsv` | One row per input gene with its inclusion flag |
| `loadings.tsv` | Full gene axis with zero rows for genes outside the fit |
| `scores.tsv` | All fitted components, in cell metadata order |
| `variance.tsv` | Sample variance, fraction of total selected-gene variance, cumulative fraction and downstream retention |
| `selected-scores.tsv` | Only retained columns, keeping the original PC numbers |

Use `--variance-target 0.50` to keep the shortest prefix reaching at least half of total variance within 1e−12. Increase `--components` if the target is unreachable in the fitted range. Then `--exclude-pcs 1,3` removes the specified one-based components from that prefix. The variance target applies **before** exclusions. Neither option changes the fitted axes. Removing every component fails. See the retained fraction in the manifest.

## Study-specific choices

The [11 paper notes](scanpy-pca/paper-uses.tsv) link to primary full texts and record zero-based paragraph numbers in document order under `./body//p`. Each row separates the reported workflow from choices the article leaves unspecified.

- [P021](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600939/) reports 50% variance in the replication analysis. The prefix rule here is explicit. The exact boundary convention is unknown.
- [P031](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872457/) used the most highly expressed genes. Supply the expression-ranked roster for that analysis.
- [P094](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649600/) excluded PC1 in a specific Stereo-seq analysis. Use the downstream table only for the branch that needs it.
- [P100](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695644/) and [P123](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553293/) describe Harmony-adjusted graph inputs. Run the intended correction between PCA and graph construction.

## Numerical settings

The dense path uses a full double-precision SVD. The sparse path iterates on centered covariance products and checks the eigenvector residual relative to the largest eigenvalue at 1e−12. One extra axis helps detect ties at the requested boundary. The implicit path can operate without constructing a dense cell-by-gene matrix.

`--solver auto` uses dense SVD for at most two million entries and a smaller dimension at most 256. Otherwise it uses the iterative path, optionally caching the gene covariance when there are at most 1,600 features and at most 300 million within-cell entry pairs. `--solver dense` enforces the small-matrix bounds. `--solver sparse` always uses implicit products. These are Java algorithms. Original ARPACK iterations and random seeds are separate.

`--orientation feature` makes the largest absolute loading positive. `--orientation sample` uses the largest absolute cell score and flips the corresponding loading as well. The latter is appropriate for the tested Scanpy 1.9.1 and scikit-learn 1.3.2 combination. Tied pivots or repeated eigenvalues can change signs or rotate the basis. Compare subspaces in that situation. `--dtype float32` rounds only the scores after fitting, as in the current Scanpy default. Choose `float64` to retain double scores.

**Warnings and recovery.** Read stderr, `analysis-status.json` and `WARNINGS.md` when present. SKIP3 means restore the named input and retry, or leave the analysis skipped. FAIL2 means no result is admitted. Check ID matching, the exact feature mask, variance, memory and solver diagnostics. For a convergence failure review preprocessing, reduce the requested component count if scientifically appropriate or run the original workflow. Use a new output path.

## Repeat the comparisons

The [validation summary](scanpy-pca/RESULTS.json) records package versions, source hashes and per-case errors. The [checker](../../tools/literature/scanpy_pca/check.py) compares signed scores and loadings directly, without realigning their signs. It also checks full feature order, zero rows, variance denominators and downstream selection. It reads the original archived H5AD reference from the scaled X layer, executes each tested Scanpy version on synthetic inputs, and tests the reduced PBMC data bundled with 1.13.0 using a deterministic example mask. These are software comparisons. The study-specific matrices and author environments remain unverified.

Use a separate environment for each tested pair. The [1.9.1](https://github.com/scverse/scanpy/blob/1.9.1/scanpy/preprocessing/_pca.py), [1.10.4](https://github.com/scverse/scanpy/blob/1.10.4/src/scanpy/preprocessing/_pca.py) and [1.13.0](https://github.com/scverse/scanpy/blob/1.13.0/src/scanpy/preprocessing/_pca/__init__.py) implementations have different mask interfaces. Use the recorded scikit-learn versions and Scanpy's v1 settings. Run from the repository, with a different output file per environment.

```sh
python -B tools/literature/scanpy_pca/check.py --java JAVA_EXE --jar JAR --out comparison.json
```
