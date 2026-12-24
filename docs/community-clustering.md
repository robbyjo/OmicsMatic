# Leiden and Louvain in the 250-paper catalog

[Native Java Leiden](literature/scanpy-leiden.md) accepts either a weighted graph or PCA coordinates. It also supports a warm CPM sweep. To reproduce the upstream optimizer, use the Python commands below. The two solvers can stop at different resolutions even with the same seed.

The [revised 250-paper catalog](literature/catalog-20261224-r2/README.md) includes 26 papers reporting Leiden and 15 reporting Louvain. The original community review covered an earlier set of papers. In [P250, Fig. 4e](https://pmc.ncbi.nlm.nih.gov/articles/PMC11390475/#Fig4), t-SNE positions represent diseases and Louvain clusters determine point colors. The graph and resolution are unspecified. In one chick development study the Results say Louvain and the Methods specify Leiden at resolution 3.5. Both statements are retained in the catalog. Two institutional mentions and a variant database name had been counted as Leiden clustering. The database, LOVD, has separate APC and JAG1 curation records. Its historical workflows remain pending. [Paper-by-paper source records](literature/community-clustering/SOURCE-ROLES.json) · [Chick study](https://doi.org/10.1038/s41586-024-08332-w)

## Cluster a weighted graph

On the project’s Windows workstation, pass `"$env:LOCALAPPDATA/OmicsMatic/runtimes/leiden-0.12.0-py312/Scripts/python.exe"` as `--python` in PowerShell. This private installation reproduced the complete reference sweep.

Supply a node TSV with one `obs_id` column, including isolates, and an edge TSV with `source`, `target` and positive finite `weight` columns. Supply each undirected edge once. Use an interpreter containing the pinned graph packages listed by `cell-embed --help`.

```sh
java -jar omicsmatic.jar cell-embed --method leiden --python /path/to/python \
  --nodes cells.tsv --graph edges.tsv --objective cpm --resolution 0.01 --seed 17 --out cpm-run
```

The default Leiden objective remains RB configuration. The new `cpm` option selects the Constant Potts Model. The prior `--method louvain` operation uses igraph multilevel clustering. Use the graph specified by the study. PCA distances, Jaccard shared-neighbor graphs, UMAP connectivity graphs and cross-modality overlap graphs can yield different communities. A graph built from supplied PCA coordinates uses the previously documented weighted union of exact Euclidean neighbors. [Upstream partition definitions](https://leidenalg.readthedocs.io/en/stable/reference.html)

## Run the atlas resolution sweep

```sh
java -jar omicsmatic.jar cell-embed --method leiden --python /path/to/python \
  --nodes cells.tsv --graph edges.tsv --objective cpm \
  --resolution-sweep 1e-9,1e-7,1e-5,0.0001,0.001,0.005,0.01,0.05,0.1,0.5 \
  --split-ratio 20 --seed 17 --out atlas-sweep
```

The atlas authors re-use each membership as the starting partition at the next resolution. Their function stops when label 1 exists and the size of label 0 divided by the size of label 1 is **strictly below** the cutoff. The paper says “at most 20.” The original caller also supports a default cutoff of the square root of the number of cells and a grid with multipliers 1, 2 and 5 per decade (1 through 9 in high-resolution mode). Set the grid and cutoff explicitly for each run. The seed controls the upstream optimizer. [Mouse brain atlas](https://doi.org/10.1038/s41586-023-06818-7) · [Authors’ sweep](https://github.com/MacoskoLab/brain-atlas/blob/c478f73b5dc6e222275c4671e232f9ae1a6abab0/clustering/src/brain_atlas/leiden.py) · [Authors’ caller](https://github.com/MacoskoLab/brain-atlas/blob/c478f73b5dc6e222275c4671e232f9ae1a6abab0/clustering/src/brain_atlas/scripts/subcluster.py)

`sweep.tsv` lists cluster counts, label sizes, ratios and qualification at every attempted resolution. `sweep-memberships.tsv` contains the individual assignments, in input order. A qualifying run writes `results.tsv` and records the selected resolution in `session.json`.

**Warnings and required actions**

- **Exit 2 with no qualifying split.** Inspect both sweep tables. Report the unsuccessful search or choose a documented alternative range and start a fresh output directory. The source function returns its tried memberships on exhaustion. OmicsMatic retains them and withholds the selected result.
- **Exit 3 for a missing or incompatible runtime.** Install the pinned Leiden environment where permitted and pass its interpreter with `--python`. Otherwise skip the analysis and retain `WARNINGS.md`.
- This operation works on one supplied graph. Recreating the atlas requires the authors’ recursive gene selection and graph construction, size filtering and marker-based stopping. The public comparison used blood cells to test the algorithm independently of the mouse atlas biology.

## Reproduce the comparison

Restore the Scanpy blood-cell H5AD from the verified generation below as `pbmc.h5ad` in a fresh working directory. Download the authors’ pinned `leiden.py` from the link above as `author_leiden.py`. Build with `./gradlew executableJar`. Use Python with the versions recorded in the qualification and run the following command. [Reference restore command and checksum](literature/scarches-transfer/REFERENCE-GCS.json) · [Qualification and package versions](literature/community-clustering/QUALIFICATION.json)

```sh
python tools/literature/community_compare.py /path/to/working-directory build/cli/omicsmatic-0.4.1.jar
```

The comparison tests every barcode and partition label against the original function with the same optimizer seed. It also tests the existing RB default, a single CPM partition, a ratio exactly equal to the cutoff and invalid input. The 700-cell graph contains 4,996 weighted undirected edges. The two single-resolution objectives produced 2 and 11 communities at 0.01. The warm-started sweep stopped at 0.001, and all 3,500 assignments across its five steps matched.
