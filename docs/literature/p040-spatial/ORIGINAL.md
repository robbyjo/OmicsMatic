# Original imcRtools and cytomapper controls for P040

The public melanoma study object contains 870,277 cells, 40 markers and 352 regions. The original-package comparisons here cover the two fields named in the authors’ Figure 1E script, P007_9 (2,944 cells) and P016_8 (2,916 cells). Both retain the authors’ object identifiers, coordinates, region assignments, phenotypes and deposited cell-to-cell graph. [Study Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) · [Authors’ figure script](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd) · [Original spatial data](https://zenodo.org/records/20038486)

**Historical version warning.** P040 names imcRtools 0.1.8. An audit of all 108 distinct DESCRIPTION versions in the upstream repository’s reachable history found 0.1.0 and 0.2.0. The first tracked implementations of `buildSpatialGraph` and `minDistToCells` appeared in revisions labelled 0.3.8 and 1.3.4, respectively. Recreating the reported 0.1.8 environment would require the authors’ archived installation or its exact source. For the commands below we used unmodified imcRtools 1.8.0 with `minDistToCells`, and imcRtools 1.16.0 with `distToCells(statistics="min")`. P040 leaves the cytomapper version unspecified. The tested original image runtime is cytomapper 1.22.0. [Version and source audit](ORIGINAL-SOURCES.json) · [Original imcRtools 1.8.0](https://github.com/BodenmillerGroup/imcRtools/tree/5dc066a4de1eba5df9a1b7a2f96b4ef8a91c97a2) · [Original cytomapper 1.22.0](https://github.com/BodenmillerGroup/cytomapper/tree/0d3160a577a44bcfe6a2cc0d15acde046ecf4a34)

## Graphs, neighborhood composition and distances

Each original release rebuilt the 20-unit Delaunay graph from the released coordinates within each image. All 34,482 directed edges matched the stored graph, including orientation. Both `aggregateNeighbors` runs matched independent edge tabulations on all 105,480 cell–phenotype entries for counts and another 105,480 for proportions. These comparisons use 18 observed level-2 labels across the two fields. [Original spatial results](ORIGINAL-SPATIAL.json)

For each cell, both packages reproduced the nearest-DC, nearest-CD8T and nearest-dyad signed distances. All 17,580 values per release agreed with independent coordinate calculations and the deposit. The inclusion rule for the dyad is a CD8T cell within 15 units of a DC, or a DC within 15 units of a CD8T cell. The published code replaces any resulting missing dyad status with TRUE. All 5,860 dyad flags and distance bins matched the deposit. Its numeric dyad-distance column is named `Distance_to_DC_CD8_dyad`; its binned column is named `Distance_to_CD8_DC_dyad_binned`. [Published calculation](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd#L592-L655)

The `testInteractions` comparison uses each of the two ROIs separately as a group. At 1,000 within-group label permutations, serial RNG seed 221029 and threshold 0.05, the two releases agreed on all ten shared output columns. For 242 group and level-1 phenotype pairs, 17 received score +1, 42 received −1, 122 received zero and 61 were undefined. imcRtools 1.16.0 adds a z-score column. The observations and null distributions here pertain to the two selected fields. [Original statistics](ORIGINAL-SPATIAL.json)

## Pixel rendering and marker gates

The upstream cytomapper examples supply three original 100 × 100 image fields, segmentation masks and cell annotations. `plotPixels` rendered the H3 channel using the package’s common intensity scale and 101-color ramp. `plotCells` colored masks using the supplied phenotype assignments. Independent calculations reproduced every RGB component for each operation across the 30,000 spatial pixels. [Image verification](ORIGINAL-IMAGING.json)

For P007_9 and P016_8 we applied rectangular CD11c/CD8a gates on the released `exprs` assay, using the exact unmodified `.brushObject` function used by `cytomapperShiny`. The validation supplied the median and maximum of each marker within its ROI as test bounds. The actual original gate and an independent inclusive two-dimensional comparison agreed on all 5,860 cells. The two selections contained 710 and 771 cells. An equality gate on a measured cell and an empty gate retained one and zero cells, respectively. The command preserves the supplied decimal bounds for replay. The paper’s historical operator-selected gates and successive adjustments require the corresponding saved gate objects or bounds. [Exact gate bounds and IDs verified](ORIGINAL-BRUSH.json) · [Original Shiny implementation](https://github.com/BodenmillerGroup/cytomapper/blob/0d3160a577a44bcfe6a2cc0d15acde046ecf4a34/R/server-utils.R#L375-L437)

## Re-run the controls

Use a private Linux x86_64 environment and the source-study SPE named `spe_TDLN_Mela.rds`. Run the following commands from the project root. Each output directory must be fresh. Set `work` to an empty private directory on a filesystem with sufficient space.

```sh
micromamba create --yes -p "$work/env" --file docs/literature/p040-spatial/ORIGINAL-ENVIRONMENT.lock
export PATH="$work/env/bin:$PATH" LD_LIBRARY_PATH="$work/env/lib" PROJ_DATA="$work/env/share/proj" GDAL_DATA="$work/env/share/gdal"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
git clone https://github.com/BodenmillerGroup/imcRtools.git "$work/imcRtools"
mkdir "$work/source-1.8" "$work/library-1.8"
git -C "$work/imcRtools" archive 5dc066a4de1eba5df9a1b7a2f96b4ef8a91c97a2 | tar -xC "$work/source-1.8"
R CMD INSTALL --library="$work/library-1.8" "$work/source-1.8"
R_LIBS_USER="$work/library-1.8" Rscript --vanilla tools/literature/p040-spatial/original_spatial.R spe_TDLN_Mela.rds "$work/v1.8"
Rscript --vanilla tools/literature/p040-spatial/original_spatial.R spe_TDLN_Mela.rds "$work/v1.16"
Rscript --vanilla tools/literature/p040-spatial/original_deposit.R spe_TDLN_Mela.rds "$work/deposited.tsv"
python3 tools/literature/p040-spatial/original_compare.py "$work/deposited.tsv" "$work/v1.8" "$work/v1.16"
Rscript --vanilla tools/literature/p040-spatial/original_imaging.R spe_TDLN_Mela.rds "$work/images"
Rscript --vanilla tools/literature/p040-spatial/original_brush_boundaries.R spe_TDLN_Mela.rds "$work/boundary"
```

The lock lists exact URLs and SHA-256 checksums for 365 conda packages. Keep the Java tool’s `--rscript` path pointed at the environment containing the selected release. If an input or package is missing, install it or restore the original source data and repeat in a fresh directory. For an upstream execution failure, inspect the retained R error log and verify the image keys, assay, markers, input object and package versions. [Environment lock](ORIGINAL-ENVIRONMENT.lock)

The complete-study scuttle means and mclust marker SNR fits, including the aggregate result tables, are available in the [marker summary report](MARKER-SUMMARIES.md).
