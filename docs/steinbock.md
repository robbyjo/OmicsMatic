# Single-cell measurements from steinbock images and masks

Use `steinbock measure` with a multiplexed image, a segmentation mask and a marker panel. It writes a CSV of per-cell channel intensities and a second CSV with one row per cell for area, centroid, major and minor axis lengths, and eccentricity. The native operations follow the steinbock routines used in a study of melanoma-draining lymph nodes. The Methods specify 0.16.3 and the Reporting Summary specifies 0.16.4. [Study](https://doi.org/10.1038/s41586-026-10954-1) · [Upstream measurement source](https://github.com/BodenmillerGroup/steinbock/tree/7b73f2925b68a351925e89aa145a7a739741b2b7/steinbock/measurement)

## Measure a single acquisition or a batch

```sh
java -jar omicsmatic.jar steinbock measure --image roi.tiff --mask labels.tiff --panel panel.csv --out measurements
java -jar omicsmatic.jar steinbock measure --images img --masks masks --panel panel.csv --out batch
```

The image contains grayscale TIFF pages in channel, row, column order. If Java cannot decode an input such as BigTIFF, use the original adapter with its tifffile reader or export the acquisition as a supported grayscale stack. The mask contains a single label plane with matching dimensions. Label zero is background. In batch mode the image and mask basenames identify each acquisition. Supply a panel with `channel` and `name` columns and an optional `keep` column. Retained rows must match the image channels in order. Output columns use the retained marker names. Read `intensities/<acquisition>.csv` and `regionprops/<acquisition>.csv` and join on acquisition and `Object`. Cell IDs may recur in other acquisitions.

The default intensity is the pixel mean within each labeled object. Use `--aggregate` with `sum`, `min`, `max`, `median`, `std` or `var` for the other reducers. Standard deviation and variance use the population denominator. Use `steinbock intensities` for intensity alone or `steinbock regionprops --mask labels.tiff --out shapes` for geometry alone. Coordinates use zero-based pixels. `centroid-0` is the row (Y) and `centroid-1` is the column (X). All pixels with the same nonzero label belong to one object, including disconnected pieces.

The default conversions are float32 for images and uint16 for masks. Use `--mask-dtype uint32` for larger cell IDs and `--image-dtype float64` to retain double-precision samples. With uint16, labels above 65,535 clip to the same ID. The native command reports any rounded or clipped mask values. Verify image units when starting from R display objects. Supply TIFF values on the scale required by the analysis.

## Remove hot pixels

```sh
java -jar omicsmatic.jar steinbock hot-pixels --images img --threshold 50 --out cleaned
```

For each pixel in each channel, Java compares its float32 value with the maximum of the eight surrounding pixels. The neighborhood mirrors at the image boundary. A difference strictly above the threshold replaces the pixel with that maximum. The filtered float32 stacks carry ImageJ channel metadata and appear in `cleaned/img/`. Each replacement uses the original plane. Use signal units consistent with the chosen threshold. [Preprocessing source](https://github.com/BodenmillerGroup/steinbock/blob/7b73f2925b68a351925e89aa145a7a739741b2b7/steinbock/preprocessing/imc.py)

## Run the original software

```sh
java -jar omicsmatic.jar steinbock original --operation intensities --images img --masks masks --panel panel.csv --python /path/to/python --out original
java -jar omicsmatic.jar steinbock original --help
```

The upstream adapter exposes MCD preprocessing, Mesmer segmentation, intensity measurement, region properties and neighbor measurement. For MCD and measurement support, install the published IMC extra into the Python environment that you pass to `--python`.

```sh
python -m pip install "steinbock[imc]==0.16.3"
```

The command uses 0.16.3 by default. To run the Reporting Summary edition, install `steinbock[imc]==0.16.4` in a separate environment and pass `--edition 0.16.4` with its Python executable. For Mesmer supply a permitted local model and compatible DeepCell runtime. The paper's Delaunay spatial graph is an imcRtools operation. Use the project's `imcrtools graph` command for that graph. [Study analysis](https://doi.org/10.1038/s41586-026-10954-1)

**Warnings and recovery.** Use a new output directory for every run. Exit 3 indicates a missing input or runtime. Restore the indicated TIFF, MCD, panel or model, or select a Python installation with the required package. Exit 2 indicates incompatible data, a runtime failure or invalid options. The output includes a status record and `WARNINGS.md` when a warning applies. Check image dimensions, channel order, pixel units and label type before interpreting measurements.
