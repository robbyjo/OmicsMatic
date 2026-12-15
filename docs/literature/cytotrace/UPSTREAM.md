# CellRank CytoTRACE score and transition validation

CellRank computes a differentiation-potential score and orients a cell-neighbor graph using its complement, `ct_pseudotime`. The native command reads a prepared H5AD. The original command runs the selected CellRank Python environment. Use the version reported by the paper when available. The study guide records the inputs and qualifications for each paper. [Study guide](STUDIES.md)

| Quantity | Meaning in the original kernel |
|---|---|
| `ct_num_exp_genes` | Number of positive expression values per cell in `X` with default settings |
| `ct_gene_corr`, `ct_correlates` | Feature correlations with that count and membership in the selected gene set |
| `ct_score` | Aggregated expression of the top correlated genes, rescaled across the input cells |
| `ct_pseudotime` | One minus the score. Larger values indicate lower inferred differentiation potential |
| `transition.mtx` | Row-stochastic cell-to-cell transition probabilities in the input cell order |

The default score uses up to 200 genes, mean expression from the `Ms` layer and the main matrix for correlations. Hard thresholding retains up to 30 strongest neighbors per cell, using the floor of 30% of the stored row degree. It also retains other neighbors whose pseudotime is at least that of the source cell. Soft thresholding penalizes backward edges. Equal or nearly equal pseudotime can make the choice of floating-point reduction consequential. [Scoring source](https://github.com/scverse/cellrank/blob/c11a86bbf3dd34f5c2b72f87c52ed6da4920f5a8/src/cellrank/kernels/_cytotrace_kernel.py) · [Threshold functions](https://github.com/scverse/cellrank/blob/c11a86bbf3dd34f5c2b72f87c52ed6da4920f5a8/src/cellrank/kernels/utils/_pseudotime_scheme.py)

## Original software

The original comparator used Python 3.9.7, NumPy 1.24.3, SciPy 1.11.1, AnnData 0.9.2, Scanpy 1.9.3 and scVelo 0.3.2. Separate environments loaded CellRank 2.0.1 and 2.0.2. Both report BSD-3-Clause licensing. The 2.0.1 wheel SHA-256 is `eac397acefe9e51dfe598477a02e8a2bd33008efda3d3fae941a952546e37292`. The two wheels’ CytoTRACE kernel, Pseudotime kernel and threshold function source files have identical SHA-256 digests. [CellRank 2.0.1 on PyPI](https://pypi.org/project/cellrank/2.0.1/) · [CellRank 2.0.2 on PyPI](https://pypi.org/project/cellrank/2.0.2/)

## Measured comparisons

The public and cumulative JARs were checked against direct CellRank 2.0.2 on these prepared human datasets. Both packages wrote byte-identical scientific output files for each shared operation. The original adapter matched every input-axis entry, cell score, feature correlation and transition probability. Native Java selected the same 200 features, produced identical per-cell detected-gene counts, scores and pseudotimes, and retained the same edges in each graph.

| Prepared human input | Cells × genes | Scheme | Nonzero transitions | Maximum absolute native probability difference |
|---|---:|---|---:|---:|
| P094, two complete public jaw specimens | 1,526 × 21,237 | Hard | 39,847 | 2.78 × 10⁻¹⁷ |
| R021, intramembranous osteogenic lineage, G1 | 11,009 × 33,949 | Hard | 118,958 | 5.55 × 10⁻¹⁷ |
| R021, same lineage and preparation | 11,009 × 33,949 | Soft | 186,370 | 5.39 × 10⁻⁸ |

P094 used published measured expression and the released code’s sequence of neighbor and moment calculations. R021 used a documented reconstruction of missing preprocessing intermediates. The fresh R021 hard transition had zero differing entries against a separately retained earlier direct run. These comparisons establish software agreement on the prepared data. The corresponding study guide describes the limits of figure-level biological reproduction. [Study guide](STUDIES.md)

A separate 48-cell synthetic control used twenty intentionally unsorted neighbors per row with equal or mixed connection strengths. Across seven combinations of moment storage and element precision, the hard transition support and probabilities matched exactly. The float32 CSR soft control produced the same support with maximum absolute probability difference 2.13 × 10⁻⁸. Changing the moment representation changed the direct original fit itself in this control. [Machine-readable comparisons](UPSTREAM-VALIDATION.json)

## Reproduce an independent comparison

Run the commands below in the pinned CellRank environment. Use a new directory for each output. The verifier checks input hashes, axis order, detected gene counts, selected gene positions and undefined correlations. It compares every cell score, feature correlation and transition probability, the sparse pattern and row sums. [Verifier](../../../tools/literature/cellrank/cytotrace_transition_check.py)

```shell
check=tools/literature/cellrank/cytotrace_transition_check.py
python "$check" direct --input prepared.h5ad --version 2.0.2 --scheme hard --out direct-hard
python "$check" verify --input prepared.h5ad --reference direct-hard --jar omicsmatic.jar --operation cytotrace-original --out original-hard
python "$check" verify --input prepared.h5ad --reference direct-hard --jar omicsmatic.jar --operation cytotrace --out native-hard
```

For soft thresholding, repeat the direct call with `--scheme soft` in a new directory and use it as the reference for the two package calls. The default `Ms` run invokes the score function without arguments. To study main-matrix sensitivity, explicitly add `--layer X` to the direct call. The verifier propagates that choice to both package commands. An unsorted, symmetric CSR graph with twenty equal or partly equal neighbor weights per cell is available through `tie-fixture --out NEW`. Its `--moment-storage` and `--moment-dtype` options vary dense and sparse storage and element precision.

Missing moments or a missing or mismatched original runtime produce a skipped analysis with exit code 3. Restore the requested layer, point `--python` at the matching CellRank environment, or select an explicitly justified aggregation layer. Constant scores or a graph with a zero-total transition row produce exit code 2. Check expression variation and the neighbor graph before retrying in a new output directory. Both routes write `WARNINGS.md` and `analysis-status.json` for these cases and leave no scientific result tables. On the constant-layer control the direct original emitted nonfinite scores yet still produced a hard transition matrix. OmicsMatic rejected the nonfinite scores.
