# Harmony-PyTorch

`harmony-pytorch integrate` corrects batch effects in a cell-by-principal-component matrix in Java. `original` runs the PyTorch implementation on the same TSVs or an AnnData file. Both papers identify edition **0.1.7**. The command also supports 0.1.8. The existing `cell-embedding` Harmony engines run harmonypy and R Harmony. [Upstream project](https://github.com/lilab-bcb/harmony-pytorch) · [Release 0.1.7](https://pypi.org/project/harmony-pytorch/0.1.7/)

## Correct an embedding

```sh
java -jar omicsmatic.jar harmony-pytorch integrate --edition 0.1.7 --embedding pcs.tsv --metadata cells.tsv --batch-cols donor --out java-result
java -jar omicsmatic.jar harmony-pytorch original --edition 0.1.7 --h5ad atlas.h5ad --use-rep X_pca --batch-cols donor --python /path/to/python --out torch-result
```

The coordinate TSV starts with a unique `cell` identifier followed by numeric component columns. Metadata must supply each selected cell and the named batch columns. Use `--cell-col` for a different metadata identifier. Metadata may be reordered. For two batch terms use `--batch-cols donor,technology`. The upstream function joins the batch terms with a comma. Java warns if distinct tuples collapse to the same label. Gzip-compressed TSVs are supported.

Both engines write `corrected.tsv` in the input cell and component order. The native implementation uses float32, KMeans initialization, soft-cluster diversity penalties, shuffled block updates and alternating ridge corrections. It writes the objective sequence to `objectives.tsv` and the cluster count, iteration counts and convergence flag to the manifest.

| Option | Default | Meaning |
|---|---:|---|
| `--n-clusters` | floor(min(100, cells/30)) | Number of centroids. Choose a positive count for fewer than 30 cells. |
| `--theta`, `--tau` | 2, 0 | Diversity penalty and batch-size adjustment. |
| `--sigma`, `--ridge-lambda` | 0.1, 1 | Soft-assignment width and ridge regularization. |
| `--block-proportion` | 0.05 | Fraction of cells per update. The integer block size must be at least one. |
| `--max-iter-harmony`, `--max-iter-clustering` | 10, 200 | Outer correction and inner clustering iteration limits. |
| `--tol-harmony`, `--tol-clustering` | 0.0001, 0.00001 | Convergence tolerances. |
| `--random-state` | 0 | Seed for initialization and shuffled updates. |
| `--correction-method` | fast | `fast` or `original` ridge solution. |

The native `--kmeans-profile legacy` selects the earlier scikit-learn first-center sampling rule. `weighted` selects the later probability-weighted first draw. These rules consume different random numbers. The original runtime uses its installed scikit-learn and PyTorch versions. Record them along with your seed, batch columns and input PCs.

## Apply the optional popV classifier

P093 describes a Harmony expert beyond the eight algorithms in its reported consensus. It integrates reference and query cells jointly and trains on labelled reference cells. Its CPU pipeline requests 15 approximate neighbors from PyNNDescent and uses scikit-learn’s default **five voting neighbors** on the resulting distances. The program passes 15 directly to the separate GPU classifier. The saved lung and thymus consensus notebooks omit the expert. [Paper](https://doi.org/10.1038/s41588-024-01993-3) · [Pinned CPU and GPU code](https://github.com/YosefLab/popV/blob/47b42f52e303d97e9bf16ba19787851cf44e1dc5/popv/algorithms/_harmony.py#L59-L98)

```sh
java -jar omicsmatic.jar harmony-pytorch original --edition 0.1.7 --embedding pcs.tsv --metadata cells.tsv --batch-cols batch --reference reference.tsv --levels levels.tsv --python /path/to/python --out expert
java -jar omicsmatic.jar harmony-pytorch popv-vote --neighbors expert/neighbors.tsv --reference reference.tsv --levels levels.tsv --out votes
```

When the original result includes `probability-neighbors.tsv`, add `--probability-neighbors expert/probability-neighbors.tsv` to the vote command.

The reference TSV has `cell` and `label` columns for labelled training cells. The levels TSV has one `label` column in pandas categorical order. The native vote command accepts `cell`, `reference_cell` and `distance` columns grouped by query. Supply at least five distinct references per query in the source graph’s tie order. The result `predictions.tsv` gives the predicted category and largest class vote probability. The default is uniform voting. `--weights distance` uses inverse distances and gives precedence to exact matches. Tied class votes use the lowest category code. The original CPU expert performs separate approximate searches for labels and probabilities. When it emits a separate probability graph, supply its path with `--probability-neighbors`. Omitting the option computes both quantities from the first graph.

## Warnings and study scope

**SKIP3** means a required input or runtime is unavailable. Open `WARNINGS.md`, restore the named input or select a compatible Python with `--python`, and rerun to a new directory. **FAIL2** identifies invalid input or a failed analysis. Check the IDs, batch columns, stored neighbors, cluster count or block size in the diagnostic. Native integration reaching its outer iteration limit retains the coordinates and reports the convergence warning.

The R046 gut atlas corrected 30 PCs using donor identity and saved the coordinates for its integration benchmark. The article says Harmony; its reporting form and released import identify the PyTorch distribution. [Gut atlas](https://doi.org/10.1038/s41586-024-07571-1) · [Released notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/1_QC_and_integration/2_Integration_benchmarking/02_Harmony_run.ipynb#L560-L561)

[Runtime setup](literature/harmony-pytorch/RUNTIME.md) · [Numerical and study comparisons](literature/harmony-pytorch/QUALIFICATION.md)
