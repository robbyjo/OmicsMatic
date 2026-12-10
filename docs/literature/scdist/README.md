# scDist 1.1.5

scDist estimates the size of an expression difference between conditions within each annotated cell type. Supply already normalized gene expression, cell-to-sample membership and the condition of interest. The first fixed-effect coefficient is the contrast being estimated. Biological replicates can enter as random intercepts. [Original software](https://github.com/phillipnicol/scDist/releases/tag/v1.1.5)

| Command | When to use it | Guide |
| --- | --- | --- |
| `scdist fit-original` | Start with a normalized gene-by-cell matrix and fit the original fixed- or mixed-effects model. Exports the retained PC coefficients, gene effects and original R fit. | [Original model and installation](ORIGINAL.md) |
| `scdist summarize-pcs` | Start with fitted PC coefficients, standard errors and degrees of freedom. Native Java calculates posterior distance intervals and simulation-based tests. Named loadings also yield signed gene effects. | [Native operations](NATIVE.md) |
| `scdist dist-genes` | Start with signed gene effects for a cell type. Reproduce the original ordering, tail labels and endpoint annotations as tables. | [Signed gene rankings](NATIVE.md) |
| `scdist compare-original` | Compare condition distances within cell types with pairwise distances between cell types. | [Pairwise models and outputs](COMPARISON.md) |

**Check the design and warnings before interpreting a result.** Cells from one sample share its replicate ID. Choose the condition reference explicitly when interpreting signed effects. Inspect omitted cell types in `cluster-status.tsv` and review `WARNINGS.md` for upstream model warnings. When reproducing an analysis, preserve the cell order, factor levels, software version and seed.

**SKIP3** means an input or runtime prerequisite is unavailable. Restore the file named in the warning or install the pinned package and select its R library. **FAIL2** means the input or model failed. Correct the reported issue and retry in a new output directory. The two native commands run with Java alone. [Original runtime recovery](ORIGINAL-REFERENCES.json)

In the developing-cortex study, the authors compared each of two conditions with a shared control, using batch as a fixed effect and sample identity as a random intercept. The public supplementary table reports eight cell types per contrast. All 16 distances and 32 interval endpoints agree with Figure 3d to its plotting precision. Extended Data Figure 5c displays twelve expression UMAPs, while its caption describes a feature-importance plot. The deposited code calls `distGenes()` for signed gene effects. [Figure comparison](STUDY-FIGURE.json) · [Authors’ code audit](STUDY-CODE.json) · [Public study measurements](STUDY-INPUTS.json)
