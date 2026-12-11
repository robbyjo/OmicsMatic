# cytomapper on human melanoma lymph-node images

P040 used marker expression and labels projected onto segmentation masks to inspect cell phenotypes. Its figure code calls `plotPixels` for the marker channels and `plotCells` for annotations. The deposited cell-annotation R Markdown file is empty. The historical cytomapper version and interactive gate bounds remain unreported. The tested original R runtime is cytomapper 1.22.0. [Nature Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) · [Author figure code](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd) · [Original IMC data](https://zenodo.org/records/20038486) · [Bioconductor package](https://bioconductor.org/packages/cytomapper/)

**Warnings and required action.** A missing input, R executable or required package produces exit 3 (`SKIP3`). Restore the named RDS or TIFF, or install R and cytomapper with the matching Bioconductor release. Set `--rscript` or `--r-library` for a private runtime. A malformed table, dimension mismatch, unavailable ROI, original R failure or timeout produces exit 2 (`FAIL2`). Inspect `WARNINGS.md` and the original R operation’s `original.log`, correct the source object, options or available resources, and retry in a fresh output directory. The original operations can read full-study RDS files. Make sufficient memory available for R to deserialize those objects.

## Reproduce the Figure 1E images and phenotype annotations

The two ROIs are `P016_8` and `P007_9`. The authors rendered the two together. The first call uses CD11c, CD8a and CD68 with the brightness, contrast, gamma and colors from their source. The second projects the cells’ original `celltype_level1` labels using the palette stored in the cell object. The image-list names and the cell object’s `ID` column contain the human-readable ROI identifiers. The source program additionally matches the images and masks to a numeric sample identifier. The reference replay checks this correspondence for every selected field. [Published code, Figure 1E](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd#L334-L355)

```sh
java -jar omicsmatic.jar cytomapper plot-pixels \
  --images images_spe.rds --roi P016_8,P007_9 --channels CD11c,CD8a,CD68 \
  --pixel-style docs/literature/p040-spatial/P040-FIG1E-PIXELS.tsv --out figure1e-markers

java -jar omicsmatic.jar cytomapper plot-cells \
  --masks masks_spe.rds --cells spe_TDLN_Mela.rds --roi P016_8,P007_9 \
  --cells-key ID --cell-key ObjectNumber --phenotype-key celltype_level1 \
  --palette-metadata color_vectors --out figure1e-labels
```

A single ROI produces `image.png` and `image.rds`. Multiple fields produce numbered PNG files and unrounded RGB arrays under `images/`. `runtime.tsv` maps each output prefix to the requested ROI, dimensions, and tested versions. `panel.pdf` retains the original package plot. A pixel-style TSV supplies the per-marker brightness, contrast, gamma, low color and high color. A named vector in cell metadata can provide colors for discrete cell annotations. Specify `--palette-metadata KEY:VARIABLE` when only one layer has an explicit palette. Additional options select image and mask metadata columns when list names do not identify the ROIs.

For Figure 1J the authors looped over 59 stage III paracortical ROIs and rendered each separately. Use `--roi-mode separate` to reproduce that behavior in a single R session. The three-channel Figure 1J composite uses cyan for CD68. The CD11c-only view uses gamma 1.25. The study also provides binned cell-to-dyad distances. Its Figure 1J code adds a constant outline and a black outline palette before rendering. [Three-channel style](P040-FIG1J-PIXELS.tsv) · [CD11c-only style](P040-FIG1J-CD11C.tsv) · [Authors’ Figure 1J loop](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/Figure1.Rmd#L844-L921)

## Review segmented cells and marker measurements with Java

```sh
java -jar omicsmatic.jar cytomapper marker-review --mask labels.tif \
  --channels channels.tsv --labels labels.tsv --out marker-review
```

`channels.tsv` has tab-separated `marker`, `image` and `page` columns. Image paths resolve relative to the table and pages start at 1. Use single-sample BlackIsZero grayscale TIFFs with registered dimensions and coordinates. Each positive integer mask value identifies one cell. Zero represents background. The optional `labels.tsv` has `cell_id` and `phenotype` columns. `markers.tsv` reports the pixel count, arithmetic mean and median of the original signal for each mask label and channel. `mask-labels.tsv` records matched cells, masks without supplied phenotypes, and supplied annotations without mask pixels. Differences can arise when the cell object contains a filtered population.

Supply `--gates gates.tsv` to check caller-defined phenotype rules against per-cell **TIFF medians**. Each row gives a phenotype, marker, inclusive lower bound and exclusive upper bound. Use `NA` for an open bound. Conditions for the same phenotype must all pass. The output reports a boolean per mask cell and gate, preserving overlapping or empty selections. The source paper attributes its segmentation and original intensity extraction to CellProfiler and its independent validation workflow. The Java calculation provides a direct check on the available marker pixels and masks.

## Replay a rectangular cytomapperShiny selection

`brush-gate` invokes the installed package’s original Shiny brush helper on a supplied assay in a SingleCellExperiment or SpatialExperiment. Both rectangle endpoints are inclusive. Marker names must each identify one assay row, and original cell names must be unique within the selected ROI. The example gives explicit reference bounds used in validation on the P007_9 field. The paper’s historical gate choices remain unknown.

```sh
java -jar omicsmatic.jar cytomapper brush-gate --cells spe_TDLN_Mela.rds \
  --cells-key ID --roi P007_9 --assay exprs --x-marker CD11c --y-marker CD8a \
  --xmin 0.5052539602112085 --xmax 2.1454154583390328 \
  --ymin 0.77381885917413618 --ymax 3.1180216584286682 --out p007-brush
```

`gate.tsv` retains the coordinates and membership of every evaluated cell. `selected.tsv` contains the selected identifiers. `bounds.tsv` and `gate-metadata.tsv` specify the original rectangle, assay, field and runtime. Use this operation for assay-scale gates. The native TIFF measurements use the values supplied in the image files.

## Repeat the comparisons

The study archive contains three RDS objects with MD5 checksums. Restore the source files using the project’s generation-pinned inventory and download the immutable Figure1.Rmd named above. The reference program verifies the published checksums and source hash, evaluates the original plotting expressions and records each RGB array’s dimensions and full-precision SHA-256. It checks the same human fields and mask-to-cell joins used by the released program. The separate series-preparation script retains every original value for the three marker channels and records the labeled object metadata needed for the Figure 1J views. [Study reference locations](STUDY-REFERENCES.json)

```sh
Rscript --vanilla tools/literature/p040-spatial/study_cytomapper_reference.R study-data Figure1.Rmd direct-reference
Rscript --vanilla tools/literature/p040-spatial/prepare_cytomapper_series.R study-data fig1j-series
python tools/literature/p040-spatial/qualify_cytomapper.py \
  --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --workers 2 \
  --styles docs/literature/p040-spatial --study study-data --reference direct-reference \
  --series fig1j-series --out packaged-plots --receipt comparison.json \
  --check-r tools/literature/p040-spatial/cytomapper_raster_hashes.R \
  --ref-script tools/literature/p040-spatial/study_cytomapper_reference.R
```
