# Score expression signatures in Java

`scanpy-tools score-genes` computes a score for each cell or spot by subtracting the mean expression of matched control genes from the mean of the signature genes. It can also summarize scores by sample or calculate S and G2M scores and cell-cycle phase. It uses the prepared expression layer as supplied.

**Check the layer and the control genes.** Raw counts, normalized expression and scaled data can produce different rankings and controls. Choose the same layer, ordered pool, seed, version and control policy as the original analysis. Read `WARNINGS.md` and inspect `results/targets.tsv` and `results/controls.tsv`. These scores are descriptive. A score by itself provides no significance test or independent evidence of a biological effect.

## Example with two samples

Save these three tab-separated UTF-8 files. The expression matrix has one gene per row. Each gene in this example has the same mean, so the four genes fall in a single bin.

**expression.tsv**

```tsv
gene	a	b	c	d
t1	3	2	0	1
t2	3	0	2	1
u	1	1	2	2
v	1	3	2	0
```

**cells.tsv**

```tsv
cell	sample
a	A
b	A
c	B
d	B
```

**sets.tsv**

```tsv
set	gene
example	t1
example	t2
```

```sh
java -jar omicsmatic-0.4.1.jar scanpy-tools score-genes --matrix expression.tsv --cells cells.tsv --sets sets.tsv --aggregate-by sample --n-bins 2 --ctrl-as-ref false --out scores
```

The controls are `u` and `v`. The four scores in `scores/results/scores.tsv` are 2, −1, −1 and 0. The medians in `scores/results/medians.tsv` are 0.5 for A and −0.5 for B. Medians use the individual scores after subtraction. Each group receives its own cell count.

## Inputs and control selection

- The dense header is `gene` followed by the exact set of cell IDs. The order in `--cells` determines output order. For sparse input use a gene-by-cell Matrix Market coordinate file (integer or real, general) and add `--genes genes.tsv` with a `gene` column. The gene and cell files define the two index orders. Unsorted coordinates work. Repeated coordinates fail, including explicit zeros. Text files may be gzip-compressed.
- The `cell` column is required. `--aggregate-by COLUMN` adds sample medians using the literal labels in that column. Supply one or more signatures as `set` and `gene` rows. Each signature starts a new seeded stream. Repeated target genes contribute once. Unmeasured targets are listed in the warnings and omitted. Inspect the retained targets before interpreting a reduced signature.
- By default the pool contains all measured genes. An optional `--pool pool.tsv` lists unique `gene` IDs in sampling order. Include all measured targets. Use matrix order when supplying a full-length pool. The tested versions pair full-width matrix means with the supplied labels even for a reordered pool. Java reproduces that case with an explicit warning.
- Gene means include implicit zeros. Within the finite pool, equal means share the smallest one-based rank. Divide that rank by the bin width and round down. The width is the pool size divided by `n_bins - 1`, rounded to nearest with ties to even. A zero width produces one infinite bin and a warning. Reduce `--n-bins` for small pools. Defaults are 25 bins and up to 50 candidates per occupied bin. Set `--ctrl-size` to change that limit.
- `--ctrl-as-ref true` samples candidates first and removes target genes afterward. `false` removes targets before sampling. Compute the control mean over the union of retained genes. Empty individual bins generate warnings. An empty union stops the calculation.
- The default `--missing fail` rejects nonfinite expression. `--missing omit` permits the literal `NaN` in dense and real-coordinate data. It omits those observations from means, records the omission count and reports the actual target and control denominators per cell. Undefined scores fail the analysis. Structural zeros remain observed.
- The reader makes a pass for means and another for selected rows. Sparse input uses primitive arrays for stored coordinates. Keep the matrix stable for the entire run. Memory for score sums and observed counts scales with cells times signatures. Split very large signature collections into batches using the same options.

| `--version` | Sampling behavior |
| --- | --- |
| 1.9.1 | Uses legacy MT19937 and shuffles each occupied bin, even when taking all its genes. Only `--ctrl-as-ref true` is supported. |
| 1.10.4 | Uses legacy MT19937. Only samples bins larger than the limit. Both control policies are available. |
| 1.13.0 (default) | Uses the Scanpy v1 control policy by default. `--rng legacy` matches the legacy argument path. `--rng generator` matches an explicit integer `rng` and spawns one PCG64 child per occupied bin in ascending order. |

The default is `--rng legacy --seed 0 --ctrl-as-ref true`. Use an integer seed between 0 and 4294967295. In particular, pass **both** `--rng generator --seed 7` to match an explicit `rng=7` in 1.13.0. Input order matters even with a fixed seed. No shared global Python state is required.

## Cell-cycle mode

Use `--cell-cycle true` with exactly two sets named `S` and `G2M`. Omit `--ctrl-size`. Both scores use the shorter of the two **supplied** list lengths as the control limit before filtering. The `results/phases.tsv` file reports G1 if both scores are negative. Otherwise a higher G2M score yields G2M, and remaining cells receive S. A tied nonnegative pair therefore receives S.

**When a run stops**, see stderr, `WARNINGS.md` and `analysis-status.json`. Restore the missing file on `SKIP3`, or leave that analysis skipped. On `FAIL2`, check identifiers, missing observations, pool coverage, control size and version options. Retry with a new output directory. A failed set prevents publication of partial tables. Java scoring does not install or invoke Python.

## Paper evidence

The [scoring notes](scanpy-score/paper-uses.tsv) supplement the [frozen 250-paper catalog](catalog-20261224/tool-uses.tsv). [Revision 2](catalog-20261224-r2/README.md) adds the R021 cell-cycle observation to search. The notes include separate human and mouse uses for P048 and an additional cell-cycle role in R021. The notes distinguish the ambiguous Palantir description from the confirmed calls. The scoring steps do not pin a specific release.

| Paper | Application and limits |
| --- | --- |
| [P008](https://doi.org/10.1038/s41586-025-09875-2) | Adult epithelial spots were scored for a fetal expression signature. The separate trend test is outside this command. |
| [P048](https://doi.org/10.1038/s41586-024-08290-3) | Curated signatures were scored per cell. For human samples use the median option. Cross-species pseudobulk comparisons require separate processing. |
| [R021](https://doi.org/10.1038/s41586-024-08189-z) | The authors scored a cavitation signature across three joints. Retain their spelling `UDPGD` for review. The CellHint harmonization section separately uses Scanpy S and G2M scores as covariates without specifying the helper, gene lists or phase assignments. |
| [R046](https://doi.org/10.1038/s41586-024-07571-1) | The fibroblast analysis used default Scanpy gene scoring. The epithelial analysis used Drug2Cell. The exact function used to select the Palantir root remains unclear. |

## Repeat the software comparison

The [results and hashes](scanpy-score/RESULTS.json) cover original Scanpy [1.9.1](https://github.com/scverse/scanpy/blob/1.9.1/scanpy/tools/_score_genes.py), [1.10.4](https://github.com/scverse/scanpy/blob/1.10.4/src/scanpy/tools/_score_genes.py) and [1.13.0](https://github.com/scverse/scanpy/blob/1.13.0/src/scanpy/tools/_score_genes.py). Use a separate environment per version with the recorded Python and package versions. Run these commands from the repository root with new destinations.

```sh
python tools/literature/scanpy_score/reference.py --out reference
python tools/literature/scanpy_score/compare.py --jar build/cli/omicsmatic-0.4.1.jar --reference reference --out checked
```

The [reference script](../../tools/literature/scanpy_score/reference.py) records selected controls at the return of the original Python function. It checks 60 stored cell scores from the repository's archived raw expression layer and uses the reduced PBMC data bundled with 1.13.0. Its PBMC test panel and all grouping labels are synthetic. The [comparison script](../../tools/literature/scanpy_score/compare.py) checks exact membership, denominators, grouped medians, phase labels, score differences and byte equality across dense and sparse outputs. These checks cover software behavior. The four studies' original matrices and settings have not been reproduced.
