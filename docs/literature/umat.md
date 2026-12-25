# UMAP of maturation with ordered stages

Use `cell-embed --method umat --engine java` for an ordered set of stages in **one lineage at a time**. Supply component scores or saved neighbour rankings for each consecutive pair. The operation returns a sparse graph and, by default, a two-dimensional layout. It runs locally without Python.

**Check the stage order first.** The graph depends on the order, including which within-stage associations survive. Coordinates have no inherent direction of maturation. Do not read either axis as a pseudotime score.

[The P104 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649572/) describe six age groups and cite [the P021 companion paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600939/) for the stage-restricted layout. The [companion integration code](https://github.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/blob/cf7eb72b1391ce8ad53cc0da62203d14df56d629/Pseudotime_trajectories/data_integration_and_embeddings_calculation.py) defines an eight-level order including fetal and infancy stages, then keeps observed levels. The [lineage routine](https://github.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/blob/cf7eb72b1391ce8ad53cc0da62203d14df56d629/Pseudotime_trajectories/lineage_analysis_embeddings_calculation.py#L18-L64) uses consecutive pairs. Supply the levels appropriate for the actual analysis. This is a separate operation from P021's Harmony-based visualization and the [ordinary UMAP command](umap-native.md).

## Try a small example

Save these files as unquoted UTF-8 text. Use tabs between fields. Gzip compression is supported with a `.gz` suffix. In the commands, replace `omicsmatic.jar` with the local executable JAR and use new output directories.

`scores.tsv`

```tsv
obs_id	PC1	PC2
a	0	1
b	1.1	1.3
c	4.3	1
d	0.2	1.6
e	3	1.4
f	5.4	0
```

`stages.tsv`

```tsv
obs_id	stage_id
a	first
b	middle
c	last
d	first
e	middle
f	last
```

`order.txt`

```text
first
middle
last
```

```sh
java -jar omicsmatic.jar cell-embed --method umat --engine java --matrix scores.tsv --stages stages.tsv --stage-order order.txt --neighbors 3 --init random --epochs 30 --out trajectory
```

Assignments are matched by exact observation ID. Supply one unique assignment per matrix row and one occupied level per line of the order file, with no header. Both files must describe the same stages. Each consecutive pair needs at least three observations in total.

## What is calculated

1. For each pair, subset the matrix in its original row order. Select Euclidean neighbours within that pair only. The requested K includes self. When K exceeds the number of rows n in the pair, use 1 + floor(n/2) as in Scanpy. The default K is 100.
2. Compute UMAP memberships separately for each pair. The default bisection solver corresponds to the Scanpy 1.10.4 and umap-learn 0.5.7 comparison. `--solver newton` selects the separate [newer solver](scanpy-neighbors.md). Duplicate coordinates and cutoff ties can differ across search algorithms. Exact search resolves ties by earlier matrix row.
3. Replace both the distance and connectivity blocks for the pair. In the example, processing middle/last replaces the entire middle/middle block from first/middle. An edge missing in the later block disappears. Cross-stage edges survive. Stages separated by an intermediate stage never connect directly.
4. Optimize the combined graph with the existing Java UMAP layout. Defaults include two axes, spectral initialization, seed 123456, minimum distance 0.5 and spread 1. Use `--init random` or `--init supplied --initial positions.tsv` for other initial positions. Supply `--epochs`, `--seed` or `--min-dist` to change the defaults. With `--graph-only true` omit all layout options.

### Choose the components

All columns after `obs_id` or `cell` are used by default. Set `--pcs N` to keep the first N. Alternatively, supply `--variance-ratios variance.tsv` with tab-separated columns `component` and `variance_ratio`. Include every matrix column in order. Use fractions of **total** variance. Do not renormalize a truncated list.

The five public [lineage notebooks](https://github.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/tree/cf7eb72b1391ce8ad53cc0da62203d14df56d629/Pseudotime_trajectories) select uncorrected PCA and count the components whose cumulative fraction remains **strictly below** 0.5. The component reaching or crossing half is excluded. Use `--variance-precision float32` for a single-precision cumulative sum. The default is float64. If the cumulative sum never reaches half, supply additional components and their corresponding fractions. If none qualify, review the representation before selecting a different rule.

### Use existing pair rankings

For a known approximate search or a large panel, supply `--nodes ids.tsv --pair-knn files.tsv` in place of `--matrix`. Keep the same stages, order and K. The nodes file has one column named `obs_id`. List one row per consecutive stage pair, in order, with paths relative to the manifest or absolute.

```tsv
left_stage	right_stage	path
first	middle	first-middle.tsv.gz
middle	last	middle-last.tsv.gz
```

Each ranked file has columns `cell`, `rank`, `neighbor`, `distance`. Supply exactly the nodes in the pair, grouped by source in the original node order. Number distinct nonself neighbours from 1 through effective K minus one, in nondecreasing distance order. Both endpoints must be in the pair. The same observation can occur in two pair files with different neighbours. A global ranking cannot recover these local choices.

```sh
java -jar omicsmatic.jar cell-embed --method umat --engine java --nodes ids.tsv --pair-knn files.tsv --stages stages.tsv --stage-order order.txt --neighbors 3 --graph-only true --out graph-only
```

## Read the results

- `pairs.tsv` reports paired sample counts, effective K, final positive directed distances contributed, pre-replacement graph edges, edges in superseded blocks, retained edges and supplied rank hashes. A superseded edge may occur again with a different value.
- `distances.tsv` lists positive directed distances. A zero distance between duplicate observations is absent from this sparse table and may still give a positive connectivity.
- `nodes.tsv` preserves all input IDs in order. `graph.tsv` lists one positive weight per undirected edge. Replay a saved graph using the [native layout options](umap-native.md), specifying the same initialization, epochs, seed and minimum distance.
- `initial.tsv` and `results.tsv` use the existing UMAP interchange columns `obs_id`, `UMAP1` and `UMAP2`. Check `manifest.yaml` for the method, selected dimensions, input hashes and run options. Isolates may receive `NA` coordinates.
- Check `WARNINGS.md` and stderr. **Exit 3 skips the analysis** when a required file is unavailable. Restore the file and retry in a new directory. **Exit 2 indicates invalid input or failed execution.** Check the stage assignment, order, rank widths and memory limits. Failed runs retain diagnostics without partial analysis tables.

Exact search is limited to 200 million feature comparisons per stage pair. Across all pairs, allow at most 10 million nonself slots and budget 100 bytes per slot within half the Java heap. Individual ranked files support at most 100,000 observations. Layout supports at most 100,000 total observations. Use the intended lineage and inspect pair sizes before running. For a known approximate search, preserve the original ranks. Splitting a stage arbitrarily changes the graph.

## Validation and study limits

The [recorded checks](umat/RESULTS.json) compare 14 stage pairs across three synthetic designs using the authors’ original neighbour routine. The support matches for 87,850 undirected edges and 145,845 positive directed distances. The tests include 562 earlier positive edges replaced by zeros. Replaying each graph with the same Java settings reproduces its positions. The separate default-layout comparison uses a simulated curve and reports a descriptive correlation of pairwise distances. Layout initialization and numerical optimization can change coordinates.

To repeat the reference checks, use Python 3.12.14 with the [locked packages](../../tools/literature/umat/requirements.txt) in an isolated environment, where permitted. Provide a local unmodified copy of the [companion script](https://raw.githubusercontent.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/cf7eb72b1391ce8ad53cc0da62203d14df56d629/Pseudotime_trajectories/lineage_analysis_embeddings_calculation.py). Both verifiers require its SHA-256 digest before loading the indicated function definitions. The original module, notebook and cohort data are not distributed with OmicsMatic.

```sh
python tools/literature/umat/verify.py --jar omicsmatic.jar --upstream lineage_analysis_embeddings_calculation.py --out checked-graphs
python tools/literature/umat/check_layout.py --jar omicsmatic.jar --upstream lineage_analysis_embeddings_calculation.py --out checked-layout
```

The P021 companion code is the reference for graph construction. P104 describes projecting additional observations and computing pseudotime but does not establish their exact transformation in the inspected code. The separate [UMAP projection](umap-project.md) accepts supplied query ranks when those are known. Do not assume a standard UMAP projection reproduces the authors’ mapping. PCA fitting, lineage definition, trajectory roots, Monocle pseudotime and downstream association tests require separate evidence. No participant data were used.
