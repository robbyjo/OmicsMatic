# Project new observations onto a fixed UMAP

Use `cell-embed --method umap --engine java` to place new rows in a fixed two- or three-dimensional reference layout. The reference positions stay unchanged. Outputs contain only the query rows. No Python or R installation is needed to run this command.

**Check the reference before projecting.** Use the same feature order, scaling, principal component loadings, metric and layout parameters as the reference. Check reference coverage for the population of interest. This command cannot infer those choices from coordinates. It does not train a preprocessing model, assign cell labels or update a saved Python model. To estimate a layout from all rows together, see [native UMAP fitting](umap-native.md).

## Run a small example

Save these tab-separated files in one directory. They use invented numbers to make the distances easy to check.

`reference.tsv`

```text
obs_id	PC1	PC2
a	0	0
b	2	0
c	6	0
d	11	0
e	20	0
```

`map.tsv`

```text
obs_id	UMAP1	UMAP2
a	13	-4
b	7	5
c	-2	-6
d	-19	21
e	9	3
```

`queries.tsv`

```text
obs_id	PC1	PC2
q9	0	0
q1	9	0
q7	16	0
```

`ranked.tsv`

```text
cell	rank	neighbor	distance
q9	1	a	0
q9	2	b	2
q9	3	c	6
q1	1	d	2
q1	2	c	3
q1	3	b	7
q7	1	e	4
q7	2	d	5
q7	3	c	10
```

From that directory, run the packaged JAR under the name `omicsmatic.jar`, or substitute its full path.

```sh
java -jar omicsmatic.jar cell-embed --method umap --engine java --matrix reference.tsv --reference-embedding map.tsv --query queries.tsv --neighbors 3 --epochs 120 --transform-seed 42 --out placed --no-config --no-log
java -jar omicsmatic.jar cell-embed --method umap --engine java --reference-embedding map.tsv --query-knn ranked.tsv --epochs 120 --transform-seed 42 --out replay --no-config --no-log
```

The first command finds neighbors. The second takes their ranks and distances directly. They should give identical `initial.tsv`, `results.tsv`, `neighbors.tsv` and `bandwidths.tsv`. In this example q9 starts at (13, −4), the position of reference a. It may subsequently move. Only an exact match of the **entire** float32 input matrix in the same order takes the reference shortcut. For that case, check the warning and the query IDs. The command returns the existing positions without constructing a new graph or writing neighbor tables.

## Choose inputs

| Input representation | Required settings and checks |
| --- | --- |
| Features or components | Use `--matrix reference.tsv --query queries.tsv`. Match every feature name and its order. Choose `--metric euclidean` (default) or `--metric cosine`. |
| Precomputed distances | Use `--metric precomputed` with `--matrix` and `--query`. The reference is a symmetric square matrix with zero diagonal. The query table has one row per new observation and one column per reference in reference ID order. All distances must be finite and nonnegative. |
| Ranked reference neighbors | Use `--query-knn ranked.tsv` without `--matrix`, `--query`, `--metric` or `--neighbors`. Group by query cell. Give each the same number of distinct reference neighbors with consecutive ranks starting at 1 in nondecreasing distance order. No implicit self entry is added. Include only eligible neighbors. Cosine disconnection must already have been handled. |

All modes require `--reference-embedding map.tsv`. Use the reference fit’s `results.tsv` with `obs_id`, `UMAP1`, `UMAP2` and, for `--components 3`, `UMAP3`. The reference IDs must be unique and in the same order as the rows used to fit the map. Matrices can start with `obs_id` or `cell`. Use plain or gzipped TSV, unique IDs within each table and finite float32 values. A single new observation is allowed.

Use the reference's `--neighbors` (default 15), `--min-dist` (0.1), `--spread` (1), `--local-connectivity` (1), `--learning-rate` (1), `--negative-sample-rate` (5) and `--repulsion-strength` (1). The transform uses one quarter of the learning rate. The initial query positions come from the reference neighbors. Use `--transform-seed` (default 42) for the optimizer. Omit `--init`, `--seed` and `--set-op-mix-ratio`.

**Epochs refer to the reference fit.** If you explicitly set its epoch count, pass the same `--epochs` value here. The projection takes the integer part of one third of that value. When the training schedule was automatic, omit `--epochs`. The transform then runs 100 epochs for at most 10,000 queries and 30 above that. Preserve the order and composition of query batches for replay. The optimizer shares one random stream and pruning threshold across the batch.

## Inspect output and resolve warnings

- `results.tsv` gives coordinates in query order. `initial.tsv` contains the positions before optimization. A query with no positive membership keeps `NA` coordinates. Queries that lose all edges to pruning keep the initial position. Check the named warnings and compare `initial.tsv` with `results.tsv` before interpreting these points.
- `neighbors.tsv` lists each query, rank, reference ID, distance, membership and whether the edge survived pruning. `bandwidths.tsv` contains sigma and rho. The first neighbor contributes to initialization and edge weights even though bandwidth search starts at the second neighbor. Graph membership is directional. The reference points do not move.
- `manifest.yaml` records input hashes, settings and row counts. Inspect `analysis-status.json` and any `WARNINGS.md`. Protect identifiers and coordinates in all files.
- **SKIP3** means a required input was unavailable. Restore the file and read access. **FAIL2** means the inputs, settings or output path need correction. Check ID order, feature headers, dimensions, finite values and ranks. Retry in a new directory. An existing output is protected.

Dense feature search is exact up to 200 million query × reference × feature comparisons. Distance tables each allow up to 16 million cells. At most 10 million neighbor slots are accepted. Ranked input supports up to 100,000 queries. Dense search orders equal float32 distances by reference index. The upstream implementation can resolve ties differently and may use approximate search on larger inputs. Use ranked input to preserve a known neighbor order. This command covers unsupervised Euclidean output, without densMAP.

## How this relates to the catalog

The [24 December snapshot](catalog-20261224/tool-uses.tsv) has 48 records explicitly labeled UMAP in 47 papers. Check the representation and implementation before deciding how to reproduce a plot. The [source checks](umap-project/RESULTS.json) include the XML hashes for those papers and two additional records involving host packages. These articles motivate support for working with reference layouts. They do not establish the use of Python’s fixed-map transform.

| Study | Interpretation |
| --- | --- |
| [P010](https://pmc.ncbi.nlm.nih.gov/articles/PMC12893904/) and [P051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) | P010 reused ProjecTILs coordinates. P051 reported Seurat MapQuery against a mouse reference. Recover the original reference mapping procedure before attempting a historical comparison. |
| [P083](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649598/), [P085](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631771/) and [P093](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631762/) | Distinguish fitting a joint representation after combining datasets from computing an embedding on queries alone. Neither implies a fixed UMAP reference. |
| [P159](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525179/) and [R004](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387200/) | Projecting into principal components or a latent space can precede a new UMAP fit. The [R004 tutorial](https://github.com/ventolab/HECA-Human-Endometrial-Cell-Atlas/blob/244c282c20c3efd53707e3eb9f58bbd1cbd56ad7/tutorials/query_to_ref_mapping.ipynb) computes layouts separately for the query and combined representations. |

### Additional package-specific uses

These two studies are indexed under their analysis packages in the dated catalog. The paragraph numbers below are zero-based in the checked XML bodies.

| Study and paragraph | Package and operation |
| --- | --- |
| [R043](https://pmc.ncbi.nlm.nih.gov/articles/PMC13441992/) 47 | Scanpy used a 50-neighbor graph for an initial UMAP with minimum distance and spread both set to 0.5. The same graph supported Leiden clustering. Use the [graph fitting interface](umap-native.md) with the original adjacency. |
| [R045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) 51 | Per-sample Pegasus layouts supported visual QC of single-nucleus profiles. |
| R045 52 | ArchR addUMAP and plotEmbedding supported iterative cluster review. |
| R045 53 | Seurat RunUMAP visualized joint RNA and chromatin measurements using weighted neighbors. See [ranked neighbors](umap-knn.md). |
| R045 54 | Squidpy layouts supported sample-level spatial QC. The paper also reports separate cell and nucleus layouts. |

## Independent comparisons

The implementation follows [umap-learn 0.5.3 transform](https://github.com/lmcinnes/umap/blob/a37753e9be2967910c79cb657211787c5834a480/umap/umap_.py#L2787-L2975), [initial placement](https://github.com/lmcinnes/umap/blob/a37753e9be2967910c79cb657211787c5834a480/umap/umap_.py#L1289-L1330) and [serial optimization](https://github.com/lmcinnes/umap/blob/a37753e9be2967910c79cb657211787c5834a480/umap/layouts.py#L134-L182). The [recorded comparisons](umap-project/RESULTS.json) include six synthetic checks with real upstream UMAP fits, 64 reference rows and 24 queries each. Each of the two training schedules used Euclidean, cosine and precomputed inputs. Two projection epochs checked the initial updates. For 66 projection epochs the seven closest reference points agreed on all tested queries. The largest absolute coordinate difference across these tests was below 7.64 × 10⁻⁶.

The [SeuratObject PBMC example](https://satijalab.github.io/seurat-object/reference/pbmc_small.html) supplies 19 existing principal components for 80 cells. We fit UMAP on 64 cells and held out every fifth row for projection. PCA was already fitted on the full example. This is a software check of UMAP, with no claim of independent preprocessing or biological replication.

**Tied observations can change projections.** There were 13 rank differences among 128 edges. At every difference the two reference cells had identical 19-component profiles. One query had a different reference set at the eighth-neighbor cutoff. The maximum coordinate difference was 0.03535 or less with the native stable search, and below 5.37 × 10⁻⁷ when replaying the original ranks. Both methods agreed with the upstream seven nearest reference positions for all 16 queries. The report preserves each rank discrepancy and both comparisons. For reproducibility keep the original ranks, even when tied profiles look interchangeable.

For comparison only, use Python 3.11 with umap-learn 0.5.3, NumPy 1.26.4, SciPy 1.11.4, scikit-learn 1.3.2, Numba 0.59.1 and PyNNDescent 0.5.13. The PBMC check also needs Rscript and the pinned [SeuratObject example file](https://raw.githubusercontent.com/satijalab/seurat-object/b9a11fa46acc2142e142f08743b48c73a45b2742/data/pbmc_small.rda). Both checks verify source hashes. From the repository root, substitute local executable and input paths and use fresh reports.

```sh
python tools/literature/umap_native/check_project.py --java /path/to/java --jar /path/to/omicsmatic.jar --report synthetic.json
python tools/literature/umap_native/check_project_pbmc.py --java /path/to/java --jar /path/to/omicsmatic.jar --rscript /path/to/Rscript --data /path/to/pbmc_small.rda --report pbmc.json
```
