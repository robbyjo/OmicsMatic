# DiAna single-plane colocalization

[P062, Lee et al., Nature](https://doi.org/10.1038/s41586-026-10964-z) used the [ImageJ DiAna plugin](https://imagej.net/plugins/distance-analysis) to quantify overlapping marker areas. This Java command measures prepared, registered masks. The article does not name a plugin version. The comparison below uses the public 1.54 release. No ImageJ installation is needed to run the command.

## Measure two masks

```sh
java -jar omicsmatic.jar diana area --a a.tif --b b.tif --mode labels --out new-overlap
```

Use single-channel, unsigned 8- or 16-bit grayscale TIFFs with black background and matching dimensions, orientation, pixel spacing and registration. The command checks dimensions. Confirm registration before measuring. Supply masks prepared beforehand. Raw intensity values or color images cannot be interpreted as object identities. `--page` chooses one TIFF plane, starting at 1, across all inputs. The default is the first plane.

* `--mode labels` treats each distinct positive integer in each channel as one object, even when its pixels are disconnected. The same integer in different channels need not represent the same object.
* `--mode binary` accepts zero and at most one positive value per channel. It assigns sequential IDs to eight-connected components in raster order, including corner neighbors and objects on image edges. Objects that touch across channels must share a pixel to contribute overlap. No size filter is applied.

Read `pairs.tsv` for every overlapping label pair, ordered by A then B ID. If two objects contain `a` and `b` pixels with `i` common pixels, the three DiAna percentages are `100 i / a`, `100 i / b` and `100 i / (a + b - i)`. The last uses the union. `center_distance` is the Euclidean distance between the unweighted pixel centroids. `objects.tsv` includes objects without a partner and counts shared pixels and distinct partners. `overlap.tif` marks all shared pixels as 255 and background as 0. Pair IDs are retained in the table.

## Compute selected and normalized areas

```sh
java -jar omicsmatic.jar diana area --a a.tif --b b.tif --mode binary --gate c.tif --normalizer d.tif --pixel-size-um 0.25 --out new-regions
```

These optional arguments are independent. `--pixel-size-um` gives the side length of square pixels in micrometers. It scales distances by the side length and areas by its square. Without it the command reports pixels and square pixels. TIFF calibration metadata is ignored. Use a common square-pixel grid.

`areas.tsv` summarizes the entire plane. `--gate` adds regions where the third mask is positive or zero, preserving whole-object measurements in the pair and object tables. Any nonzero gate or normalizer value is foreground.

| Study calculation | How to read the summary |
| --- | --- |
| Area remaining after subtracting overlap with B | `a_only_area` on the `all` row |
| Three positive masks | `overlap_area` on `gate_positive` |
| Positive A and C with negative B | `a_only_area` on `gate_positive` |
| Positive A and B with negative C | `overlap_area` on `gate_negative` |
| Overlap relative to a reference area | `overlap_ratio` divides overlap by the whole-plane foreground of `--normalizer`, even on gate rows |

The ratio is a fraction, can exceed one for a separate reference mask, and is `NA` without a positive normalizer. A percentage with a zero denominator is also `NA`. The gated, subtracted, scaled and reference-normalized summaries implement calculations on the masks. DiAna's pair table directly supplies the overlap counts and percentages.

**SKIP3** indicates a missing file. Restore it and rerun. **FAIL2** signals invalid options, unreadable data, incompatible masks or output failure. Check stderr and `WARNINGS.md` when available, then use a new output directory. A successful run may warn about a blank mask, constant gate or empty normalization area. Review these before interpreting the results.

## Verify against the plugin

Use Python 3.10 or later with the standard library and a JDK. Place these four original files together under `sources/`. Keep the source file's original line endings.

* [DiAna_1.54.jar](https://github.com/JeffGilles/DiAna/releases/download/v1.54/DiAna_1.54.jar)
* [Measures.java at the v1.54 tag](https://raw.githubusercontent.com/JeffGilles/DiAna/06e393ed6d752e16d01856a7e10b43a6ed099d96/src/main/java/DiAna/Measures.java)
* [ImageJ 1.53s](https://repo.maven.apache.org/maven2/net/imagej/ij/1.53s/ij-1.53s.jar)
* [3D ImageJ Suite core 4.0.93](https://mcib3d.frama.io/3d-suite-imagej/uploads/mcib3d-core-4.0.93.jar)

```sh
python docs/literature/diana/verify.py --source sources --java java --jar omicsmatic.jar --out check.json
```

The [verifier](diana/verify.py) authenticates each input by SHA-256. It runs the unmodified plugin headlessly on synthetic 23 × 17 rectangles. A second run uses the tagged source, replacing only the results-table display with a text recorder. The plugin and recorded source must produce the same labeled overlap image. The test checks the native binary overlap pixel by pixel, compares pair identities and unrounded metrics with absolute tolerance 1e-12, and checks object areas, partners, gate selections, normalization and failure handling.

The fixtures include labeled and binary masks with four overlapping pairs and 32 shared pixels apiece, plus adjacent but disjoint masks. This comparison covers single planes. It does not reproduce the paper's segmentation, intensity processing or biological results, or DiAna's 3D distance, edge contact or randomization analyses.
