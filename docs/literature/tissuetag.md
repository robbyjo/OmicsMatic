# TissueTag transfer and OrganAxis

[To et al., R021](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) project manually assigned cranial tissue categories onto a hexagonal grid and then onto Visium spots. This Java command starts with two prepared label images. Interactive annotation, image registration and analysis of the original tissue sections are outside its scope. The [study repository](https://github.com/Teichlab/skeletal_dev_atlas/tree/b1d827db1cbafc193843b28b0b5e378f439bf1ef) does not include the exact projection script. The reference implementation is [TissueTag 0.2.2](https://github.com/Teichlab/TissueTag/blob/1419855b0150daf19b33c06c5c0d45c19e7cd510/tissue_tag/tissue_tag.py).

## Transfer labels and distances

```sh
java -jar omicsmatic.jar tissuetag transfer --level0 regions.tif --level1 zones.tif \
  --labels labels.tsv --spots spots.tsv --ppm 1.25 --spot-ppm 2.2 \
  --median paper --axis 0,0,3,7 --max-distance-um 18 --out transferred
```

The scales, anchors and cutoff in this example are illustrative. Use a fresh output directory.

* Export a single top-left, unsigned 8-bit grayscale TIFF plane for each annotation layer. Both images must share size, origin, orientation and pixels per micrometre (`--ppm`). A layer is a separate annotation map. Its pixel values specify categories.
* Supply a tab-separated legend with columns `level`, `value`, `label`. Each layer (0 or 1) must have unique integer codes (0 through 255) and unique names. Include every sampled code. Zero can be a valid structure. Set `--background VALUE` only when both maps reserve that code. Background does not define a distance field. Spots with a background annotation on either layer are flagged and retain the sampled fields for inspection.
* Use `spot`, `x`, `y` columns for the target TSV. Supply a unique spot ID, column position and row position in pixels, referenced to the same top-left origin. Set `--spot-ppm` to the resolution of those coordinates. Check an overlay before interpreting the transfer.

## Choose the sampling rule

The grid has 15 µm centre spacing. Following the package, columns are separated by 15 × √3 / 2 µm and alternating columns shift down 7.5 µm. The code truncates the centre to integer pixels and samples the median of codes strictly inside the disk.

* `--median paper` interprets the manuscript literally as one quarter of the spot radius, or 1.875 µm.
* `--median package` uses the radius from the pinned source, round(7.5 × ppm) − 1 pixels, with round-to-even ties. The original study revision is unspecified.

`grid.tsv` lists each sampled structure and distances in micrometres. The level 0 columns give the mean Euclidean distance to the ten nearest points in each structure. Level 1 uses the closest point. A point can be its own neighbor. Column `distance_0_3_um`, for example, refers to layer 0, code 3.

**Check small groups.** TissueTag leaves zero-filled columns when a group has at most as many points as the requested neighbor count. The default `--small error` stops here. Choose `--small zeros` to preserve upstream behavior and review the warning. These zeros do not measure distance. Such groups cannot define axis anchors.

Optional `--axis LEVEL,START,END` applies the OrganAxis two-anchor contrast (start distance − end distance) / (start distance + end distance). With `--axis LEVEL,START,MIDDLE,END`, the score averages the two consecutive contrasts. Use distinct numeric codes on one layer. The publication does not identify the exact final contrast. Report your anchor order and median choice.

`spots.tsv` preserves input order. It includes the nearest grid index, physical position, proximity, labels, distance fields and optional axis. At or beyond `--max-distance-um` (default 10¹¹, effectively unlimited), annotation cells are blank and status is `too_far`. A complete mismatch fails. Exact nearest ties choose the lowest grid index with a warning. SciPy can resolve ties differently.

**SKIP3** means a file is missing. Restore it and retry. **FAIL2** means the file format, geometry, legend, distance settings or arguments failed validation. Inspect the diagnostic and choose a new destination. On success review `analysis-status.json` and all warning messages before using any annotations.

## Reproduce the comparison

Download [tissue_tag.py](https://raw.githubusercontent.com/Teichlab/TissueTag/1419855b0150daf19b33c06c5c0d45c19e7cd510/tissue_tag/tissue_tag.py) to a private reference directory. The [verifier](tissuetag/verify.py) checks SHA-256 `a6f7717f65e8b0754c74a317c69a1a95a6bd70c7a72cd461943e1bbc8a594713` and executes the original numerical functions independently of the notebook UI. Testing used Python 3.13, NumPy 2.4.4, pandas 2.3.3, SciPy 1.17.1, scikit-image 0.26.0, Pillow and Matplotlib. Running the Java command requires no Python installation.

```sh
python -I -B docs/literature/tissuetag/verify.py --java /path/to/java \
  --jar omicsmatic.jar --source /path/to/reference --out comparison.json
```

The package profile uses `grid_anno` directly. The paper profile uses the same grid and an independent scikit-image disk calculation. Both run the upstream distance, projection and axis functions on synthetic maps with small islands. SciPy 1.17.1 rejected direct string interpolation in `anno_transfer`. The verifier therefore transfers the numeric label codes with that function and looks up their names using the legend. Checks include every grid point and target spot, both axis formulas, all five distance fields, cutoff exclusions and the missing and invalid input paths.
