# CellRank developmental potential and transitions

Use `cellrank cytotrace` to estimate developmental potential from a prepared AnnData H5AD. Higher scores indicate greater estimated potential. Pseudotime is one minus the score. With `--transition true`, the command uses pseudotime to direct transitions on the supplied neighbor graph. The Python adapter runs the installed CellRank release. [CellRank CytoTRACE kernel](https://github.com/theislab/cellrank/blob/v2.0.2/src/cellrank/kernels/_cytotrace_kernel.py)

## Input and commands

Supply unique cell and gene names, expression in `X`, and an aggregation layer. The default layer `Ms` usually contains first-order moments prepared with scVelo. Use `--layer X` to aggregate the main matrix explicitly. Detection uses `X` by default or `raw/X` with `--use-raw true`. The command matches genes by identifier. Transitions need a square, finite, nonnegative matrix aligned with the cell axis, normally in `obsp["connectivities"]`. Select another slot with `--graph KEY`. The original kernel initializes its neighbor graph even for a score-only run.

```sh
java -jar omicsmatic.jar cellrank cytotrace --input cells.h5ad --out scores
java -jar omicsmatic.jar cellrank cytotrace --input cells.h5ad --transition true --out hard-graph
java -jar omicsmatic.jar cellrank cytotrace --input cells.h5ad --transition true --threshold-scheme soft --nu 0.5 --out soft-graph
java -jar omicsmatic.jar cellrank cytotrace-original --input cells.h5ad --python /path/to/python --expected-version 2.0.1 --transition true --threshold-scheme soft --nu 0.5 --out upstream-graph
```

The commands count positively expressed genes per cell, correlate the counts with each gene, and select up to `--n-genes 200` shared genes by default. Selected expression values are aggregated per cell and scaled to the observed range. Choose `--aggregation mean` (default), `median`, `gmean` or `hmean`. For the default mean, Java preserves the source floating precision during aggregation and scoring. Float32 roundoff can separate two apparently equal scores and hence change whether an edge points backward. Native selection follows the two pandas descending sorts, including NumPy 1.24.3 indirect quicksort ties. [Scoring source](https://github.com/theislab/cellrank/blob/v2.0.2/src/cellrank/kernels/_cytotrace_kernel.py)

Hard thresholding keeps the strongest `--frac-to-keep 0.3` fraction of each cell’s stored edges, rounded down and capped at 30. Other edges survive when the neighbor has equal or later pseudotime. Soft thresholding downweights earlier neighbors according to the pseudotime difference, with defaults `--b 10 --nu 0.5`. Each row must retain positive mass. [Threshold schemes](https://github.com/theislab/cellrank/blob/v2.0.2/src/cellrank/kernels/utils/_pseudotime_scheme.py)

| Product | Contents |
| --- | --- |
| `cells.tsv` | Cell ID, number of expressed genes, score and pseudotime for CytoTRACE |
| `genes.tsv` | Gene ID, correlation and inclusion in the selected set |
| `transition.mtx` | Sparse, one-based Matrix Market coordinates. Both axes follow the order of `cells.tsv` |
| `analysis-status.json` and `WARNINGS.md` | Completion state and any warnings or corrective action |
| `runtime.json` | Original-runtime versions, fitted settings and output checksums |

## Velocity commands

`cellrank velocity` fits deterministic forward transitions from aligned state and displacement vectors (`--xkey Ms --vkey velocity` by default) and their neighbor graph. Use the `--attr layers` default for expression layers or `--attr obsm` for paired embedding vectors. Select `--similarity correlation`, `cosine` or `dot_product`. The Python adapter also supports stochastic and Monte Carlo models in an environment with their required dependencies. [CellRank velocity source](https://github.com/theislab/cellrank/blob/v2.0.2/src/cellrank/kernels/_velocity_kernel.py)

```sh
java -jar omicsmatic.jar cellrank velocity --input velocity.h5ad --out deterministic
java -jar omicsmatic.jar cellrank velocity-original --input velocity.h5ad --model stochastic --python /path/to/python --expected-version 2.0.2 --out stochastic
```

## Study scope

The craniofacial atlas (P094) authors’ code computes CellRank CytoTRACE scores and transitions and leaves the release unspecified. The fetal skeletal atlas (R021) names CellRank 2.0.2 for noncycling osteogenic cells. Reproducing these results requires the study’s cell subset, expression preprocessing and prepared neighbor graph. [P094 author script](https://github.com/TBouderlique/human_face_development/blob/ea1a5fcc81495d889c3d4252f62d658ce53df0b2/RNA/scFates-all-more-clusters.py#L276-L316) · [R021 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/)

On prepared human inputs, all 1,526 P094 panel scores and all 11,009 R021 scores and pseudotimes matched CellRank 2.0.2 exactly. Both R021 transition graphs retained the same edges. The maximum absolute probability difference was 5.55 × 10⁻¹⁷ for hard thresholding and 5.39 × 10⁻⁸ for soft thresholding. These counts refer to the validated subsets.

The PanGI atlas (R046) notebook runs the 2.0.1 CytoTRACE kernel on 20,765 cells and 10,845 genes with a soft threshold and `nu=0.5`. [Author notebook](https://raw.githubusercontent.com/Teichlab/PanGIAtlas/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/7_Trajectory_analysis/CellRank_Analysis.pdf#page=23) · [Study audit](literature/cytotrace/R046.md)

## Warnings and recovery

Every run needs a new output directory. Exit **3** means a prerequisite is missing. Supply the indicated H5AD matrix or select an interpreter with the expected CellRank release and compatible AnnData, Scanpy and scVelo packages. The original adapter defaults to 2.0.2 and checks the installed release against `--expected-version`. Exit **2** indicates invalid input or a failed calculation. For undefined correlations, check count variation and the requested gene count. For a zero outgoing row, inspect the affected cell’s neighbors, pseudotime and threshold. A native score-only fit with a constant aggregate warns and reports NaN. The transition command and original adapter require finite scores. On a skip or failure, read `WARNINGS.md`, correct the reported condition, and retry in a new directory. [CellRank 2.0.1 distribution](https://pypi.org/project/cellrank/2.0.1/) · [CellRank 2.0.2 distribution](https://pypi.org/project/cellrank/2.0.2/)
