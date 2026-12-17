# SpatialData expression and transcript maps

The [R045 human brain study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) displays selected genes on whole-cell and resegmented nuclear slides. Its released [whole-cell](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/Xenium/plot_scxenium_slide.py) and [nuclear](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/Xenium/plot_snxenium_slide.py) scripts map one selected gene and cell type at a time. The Java expression command works on counts alone. The slide command uses the [SpatialData 0.1.2 release](https://pypi.org/project/spatialdata/0.1.2/) and independently checks its normalized and masked numbers in Java.

**Check the input convention.** Use one slide, raw counts and slide-matched annotations. The nuclear expression view magnifies boundaries fivefold following the authors’ display setting. This can cause overlap and clipping. Use the unscaled locations map and transcript table to assess spatial position. Slide displays alone do not test for a difference between groups.

**When a run stops**, read `WARNINGS.md` and `analysis-status.json`. Exit 3 (SKIP3) means supply the missing file, matching store layer or Python runtime. If installation is prohibited, skip the slide operation. Exit 2 (FAIL2) means check IDs, counts, labels, geometry, package compatibility or the reported execution error. Retry in a new directory. Discard incomplete products.

## Native expression by cell type

Append commands to `java -jar omicsmatic-<version>.jar`.

```text
spatialdata expression --counts selected.tsv --annotations types.tsv --cell-type END --out normalized
```

Use tab-separated UTF-8 files with headers. `selected.tsv` needs a unique `cell_id`, the selected gene's `gene_count` and the cell's `total_count` over all genes in the input matrix. Supply nonnegative integers with gene count at most total count. Include cells of **all** types for normalization.

The columns in `types.tsv` are `cellid` and `celltype`. The study takes the text before the first hyphen of each count-table cell ID to look up `cellid`. Missing annotations become NA. Conflicting labels fail by default. The authors took the first match. Use `--duplicates first` to reproduce that choice and review the resulting warning. This option is also available with `slide`.

The target library size is the median of positive totals. For each cell, Java computes log1p(gene count × target / total). Zero-total cells get zero and produce a warning. In `expression.tsv`, `log1p_normalized` retains the value before masking. The `displayed` column is zero outside the requested cell type.

## Plot a prepared SpatialData store

Use a dedicated Python 3.11.8 environment for the tested historical stack. A later Python 3.11.18 patch failed in the pinned Dask import on Windows. The [requirements](spatialdata/requirements.txt) list every installed distribution. Install only where permitted.

```sh
python3.11 -m venv slide-env
slide-env/bin/python -m pip install --no-deps -r docs/literature/spatialdata/requirements.txt
```

On Windows use `slide-env\Scripts\python.exe`. The authors’ [environment file](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/environment.yml) lists Scanpy 1.9.3. It does not pin the plotting extension. This implementation uses spatialdata-plot 0.2.2. The remainder of the working environment is recorded for reproducibility.

```text
spatialdata slide --zarr slide.zarr --annotations types.tsv --gene FKBP5 --cell-type END --mode nucleus --python slide-env/bin/python --dpi 300 --out slide-results
```

Use `--mode cell` for whole cells. Both modes expect a trusted local SpatialData Zarr v2 store. Prepare the store from the appropriate slide before running this command. Raw instrument conversion, segmentation and annotation are separate steps. Supply these elements in the same global coordinate system.

* The AnnData element `table` contains raw counts in X, unique variable names, a `cell_id` observation column and the SpatialData instance and region metadata.
* The `cell_boundaries` shape layer has one valid polygon or multipolygon per table instance. Match the layer index to the table instance key. The command checks the mapping and orders shapes to match the table.
* The `transcripts` point layer includes x, y and `feature_name`. The selected gene is matched exactly. The adapter transforms the points and boundaries to global coordinates.

The store is hashed before and after analysis. Keep it stable, avoid links, and choose an output location outside it. Defaults are 300 dpi and a 3,600-second process timeout. Use `--dpi 1000` for the authors’ export resolution and `--timeout` in seconds to adjust the time limit. The prepared store and transformed points must fit available resources.

Inspect `expression.png` for the masked Scanpy values, `expression.tsv` for the Java calculation, `locations.png` for typed boundaries and every selected-gene point, and `transcripts.tsv` for global x and y. The unscaled overlay is an additional view. The separate plots keep the display magnification out of transcript coordinates. Review `runtime.log` for upstream diagnostics.

## Checks and limits

Run [verify.py](spatialdata/verify.py) in the pinned environment with `--python EXE --java EXE --jar FILE --source DIR --work NEW --receipt NEW.json`. Put the two linked plotting scripts and their original [cell](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/Xenium/plot_scxenium_jobs.txt) and [nuclear](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/Xenium/plot_snxenium_jobs.txt) job lists in DIR. The verifier checks their hashes and reads the public selections without running the job lists.

The two lists each specify 105 jobs spanning the same 35 gene and cell-type pairs. The check uses synthetic counts for 70 cells and compares the normalized and masked values with Scanpy. An independent six-cell Zarr fixture tests shuffled boundary IDs, an unknown cell type, a zero-total cell, translated transcript positions and both plotting modes. The original study slides and clinical comparisons were not rerun.
