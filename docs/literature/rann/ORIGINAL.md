# Original RANN nearest-neighbor search

`rann nn2-original` calls the compiled R package's `RANN::nn2` and returns Euclidean nearest neighbors. P051 reported RANN 2.6.2 for six spatial neighbors from spot x/y coordinates, followed by exclusion of distances above 250 and graph construction in igraph. The 250-unit cutoff and graph direction/weights belong to that downstream analysis. A direct call with query omitted includes the query point among candidate neighbors. Reproducing a graph requires the study's treatment of self-neighbors, ties, threshold and symmetrization. [P051 study](https://doi.org/10.1038/s41586-025-09807-0) · [upstream nn2 documentation](https://jefferislab.github.io/RANN/reference/nn2.html)

## Install or select a release

The original adapter defaults to the reported 2.6.2 release and also supports 2.6.3. Both CRAN source archives include ANN's C++ implementation. RANN is licensed under GPL version 3 or later; the bundled ANN notice describes LGPL version 2.1 or later. [CRAN package](https://cran.r-project.org/package=RANN) · [historical sources](https://cran.r-project.org/src/contrib/Archive/RANN/) · [exact-generation restoration commands](ORIGINAL-REFERENCES.json)

Use an R installation with its development headers and a compatible C++ compiler. Each installer invocation creates a new private library, verifies the selected source SHA-256 and calls the installed package on an actual fixed-radius query. An existing RANN installation can be selected with `--r-library DIR`, `--rscript PATH`, or the environment variables `RANN_R_LIBRARY` and `RANN_RSCRIPT`. RANN is also discoverable on R's normal package paths.

```sh
python3 tools/literature/rann/runtime_install.py --version 2.6.2 --archive RANN_2.6.2.tar.gz --prefix "$HOME/r-libs/rann-262"
python3 tools/literature/rann/runtime_install.py --version 2.6.3 --download --prefix "$HOME/r-libs/rann-263"
```

## Submit and interpret a query

Use a tab-separated header beginning with `id`, followed by a numeric column for each dimension. IDs are unique within each table. An optional query file must declare the same coordinate names in the same order. All dimensions enter the unscaled Euclidean distance. Omitting the query file searches the data against itself. The default k is the smaller of 10 and the number of data points.

```sh
java -jar omicsmatic.jar rann nn2-original --data points.tsv --query locations.tsv --k 6 --treetype kd --searchtype standard --eps 0 --version 2.6.2 --r-library "$HOME/r-libs/rann-262" --out standard
java -jar omicsmatic.jar rann nn2-original --data points.tsv --k 6 --treetype bd --searchtype radius --radius 250 --version 2.6.3 --r-library "$HOME/r-libs/rann-263" --out radius
```

The first output row for each query has rank 1. Its `index` is the one-based position in the input data file; `neighbor_id` is the corresponding input label. RANN determines the traversal order of equal-distance points. Stable sorting by an external label can give a different answer at a tied cutoff. An exact radius search includes points exactly at the requested radius. It returns k rows, retaining the source's empty slots with index 0, neighbor ID `NA` and distance `sqrt(.Machine$double.xmax)` (about 1.34078 × 10¹⁵⁴). The index also distinguishes a missing slot from a genuine point named `NA`.

The standard and priority modes search a kd or box-decomposition tree; priority visits cells by distance. An epsilon of zero requests exact neighbors. Positive epsilon allows the upstream approximate traversal and can change neighbor identities or the number of returned radius neighbors. `settings.tsv` records the executed package and R releases, tree, search type, eps, radius, dimensions, sample counts and empty slots. `neighbors.tsv` preserves the original indices, distances and rank order.

**SKIP3** means the requested runtime or release is unavailable. Use the installer or select a matching interpreter/library, then retry with a new output directory. **FAIL2** indicates invalid coordinates, axes or search options, a runtime error, or timeout. Inspect `WARNINGS.md` and `original.log`. For repeated coordinates in the data, use `--treetype kd`. The unmodified BD implementation can overflow its C stack when splitting identical points. Self-queries and equal-distance points at distinct coordinates remain supported. An empty radius slot is a successful result with a warning. Changing the radius is appropriate only when justified by the analysis.

The independent technical qualification compares raw R with the normal CLI, including both trees, all three search modes, positive/zero epsilon, literal IDs, boundary and zero radii, ties, duplicate coordinates on a KD tree, singleton searches and the default k. Study-level spatial data and graph construction are documented separately.

## Qualification results

For each original release, all 24 successful tables were byte-identical to direct R, including all 14,265 ranked result slots. An exhaustive reference independently checked Euclidean distances, exact ranks and radius boundaries. A positive epsilon of 1.25 changed 241–503 neighbor positions per tested mode/tree on the seven-dimensional panel. Seven expected warnings, failures or skips per release verified invalid inputs, BD-tree duplicate recovery and missing or mismatched runtimes. [RANN 2.6.2](ORIGINAL-2.6.2.json) · [RANN 2.6.3](ORIGINAL-2.6.3.json) · [Installation probes](ORIGINAL-INSTALLER.json)
