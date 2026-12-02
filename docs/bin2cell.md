# bin2cell spatial reconstruction

Use `bin2cell` to assign 2-µm Visium HD bins to cells and obtain a cell-by-gene expression matrix. The lung and adrenal profiles follow different study workflows. Both start with original integer counts from one capture area, its registered full-resolution H&E image, and its Space Ranger coordinates. [Lung study](https://doi.org/10.1038/s41586-025-09807-0) · [Adrenal study and released scripts](literature/bin2cell/STUDY-SOURCES.json)

| Profile | Segmentation and assignment | Cell expression |
| --- | --- | --- |
| `lung` | bin2cell 0.3.2 scales H&E to 0.38 µm/pixel, destripes, segments H&E at probability/NMS 0.1/0.1, expands by volume ratio, and recovers extra cells using a fluorescence model on a sigma-5 expression image. | `results/cells.h5ad` sums **destriped expression** by joint label and reports bin counts, mean positions, and primary or secondary origin. The study gives the smoothing and resolution. The profile uses adjusted bin totals as the expression-image input. |
| `adrenal` | bin2cell 0.3.0 scales H&E to 0.5 µm/pixel, destripes, segments with probability 0.01 and model-default NMS 0.3, then expands H&E labels to a maximum distance of two array bins. | Java sums **original integer UMIs** by sample and expanded cell label, retaining the original feature panel and averaging the supplied x/y coordinates. The original study performs this step in a separate R notebook. The 10x MEX and `cells.tsv.gz` are in `results/cells-mex/`. |

## Warnings and required actions

- **Use original integer expression counts and the matching full-resolution H&E.** Supply one registered capture area. Confirm the 2-µm grid, pixel scale, orientation and coordinate origin. Reusing a mask with matching dimensions still requires the same registration as the generated image. The generated mask paths in `bins.h5ad` are relative to the results directory.
- **Adrenal sample membership affects every count and centroid.** Pass a tab-delimited map with header `barcode  sample  x  y` using tabs between fields. Supply the original bin barcode, sample identity and study coordinates. A barcode may contribute to different specified samples. Each sample/barcode pair must be unique. The original notebook excludes zero labels. A map row present in the raw assay but absent after segmentation filtering becomes a literal `sample_Cell_NA` group in R. The command retains this group and warns when it occurs. Review it before biological interpretation. The sex field follows the original notebook's sample-name rule (`Mal` identifies male).
- **Large sections need sufficient memory and disk.** Oversized top-left uncompressed 8-bit RGB TIFFs and opaque RGBA TIFFs use a memory-mapped crop before resampling. Other oversized formats require conversion to a registered RGB TIFF. Small crops need a block size within the shorter image side, greater than overlap plus twice context. For lung array crops, provide their actual `--array-shape ROWS,COLS` and adjust the two array indices to the crop's origin. A standard full HD array defaults to 3350 × 3350 bins.
- **Missing runtime or weights.** Exit 3 skips the analysis and records the missing dependency. Install the locked private CPU runtime where permitted and set `--python`. Exit 2 records invalid inputs or a failed execution. Read `WARNINGS.md`, `analysis-status.json` and `runtime.log` when execution started. Rerun in a new directory. Completed runs publish `results/`.

## Run

Install from the checkout root on Linux x86_64 with CPython 3.12. This uses the same verified releases and model archives as the StarDist command. [Installer and lock](../tools/literature/stardist/install.py)

```sh
python3.12 tools/literature/stardist/install.py --allow-install \
  --prefix "$PWD/spatial-env" --report "$PWD/spatial-install.json"
java -jar omicsmatic.jar bin2cell --profile lung --python "$PWD/spatial-env/bin/python" \
  --visium-dir /data/TMA9/binned_outputs/square_002um \
  --spatial-images /data/TMA9/spatial --image /data/TMA9/full-resolution.tif --out lung-cells
java -jar omicsmatic.jar bin2cell --profile adrenal --python "$PWD/spatial-env/bin/python" \
  --input adrenal-raw-bins.h5ad --image adrenal-full-resolution.tif \
  --sample-map adrenal-sample-bins.tsv --out adrenal-cells
```

The Space Ranger directory must contain `filtered_feature_bc_matrix.h5` and the matching spatial positions and scalefactors. Set `--spatial-images` if the hires and lowres images live in a separate spatial directory. The alternative H5AD input requires sparse unadjusted UMIs in `X`, unique barcodes, `obs.array_row`, `obs.array_col`, `obsm["spatial"]` in full-resolution x/y, and one `uns["spatial"]` library with its hires image and scalefactors. The adrenal H5AD must retain the raw feature panel for aggregation. Each profile filters segmentation features to expression in at least three bins, then retains bins with at least one count.

Supply `--he-labels FILE.npz` or (lung only) `--gex-labels FILE.npz` to reuse registered integer masks. The command produces the corresponding images for verification. Inputs, settings and output checksums appear in `manifest.yaml`. Bin assignments, destriped bin data, spatial images, masks and a run summary accompany each cell-level matrix.

## Validation and reference recovery

The lung patch produced 504 cells, including three rescued by the expression model. All 5,836 retained bin assignments and all 20,180 nonzero cell-expression entries matched direct bin2cell. In a central window, the patch run contained 265 cells and the deposited full-slide run contained 270. Of the local centroids, 254 had a mutual nearest match within 2 µm. Across the whole slide, all 17,252 gene detection counts and all 238,906,984 RGB pixels in the scaled H&E matched the deposit.

For the adrenal slides, Java and R produced identical raw counts for 573 male-patch groups and 380 female-patch groups. The largest coordinate difference was below 0.00000000001 full-resolution pixels. One male-patch bin was absent after filtering and contributed to the original notebook's missing-label group.

Validation uses two registered patches of the deposited adrenal slides and a registered patch from the original human lung TMA9 tumor slide. The adrenal controls use an explicitly defined two-region partition per patch. The R reference sums and averages exactly the same constituent bins as the Java operation. The lung comparison independently creates both images, runs both models, expands and rescues labels, then aggregates with upstream bin2cell. A separate whole-slide check compares the filtered gene panel, per-gene bin detections and entire scaled H&E against the deposited TMA9 object. The patch and whole-slide cell calls use different segmentation and PCA contexts. [Numerical results](literature/bin2cell/QUALIFICATION.json) · [Source crosswalk](literature/bin2cell/SOURCE-ROLES.json)

Restore the nine new study files and the adrenal morphology and model archives listed in the preceding StarDist inventory. Use `gcloud storage cp 'URI#GENERATION' DESTINATION` with the exact URI and generation, then verify the byte count and SHA-256. Put the restored files in `references/` inside a new work directory and run `qualify.py WORK --jar JAR --python PRIVATE_ENV/bin/python`. The independent adrenal comparison requires R with Matrix and SparseArray. [Study reference generations](literature/bin2cell/REFERENCE-GCS.json) · [Morphology and model archive generations](literature/stardist/REFERENCE-GCS.json) · [Reproduction script](../tools/literature/bin2cell/qualify.py)
