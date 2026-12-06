# CellProfiler image pipelines and per-cell intensities

Build the OmicsMatic command with `./gradlew executableJar` (PowerShell uses `.\gradlew.bat executableJar`). The JAR is under `build/cli/`.

## Measure labeled cells in Java

Supply aligned grayscale TIFFs for the object labels and the signal. Zero is background. Positive integers identify objects. For a 16-bit image holding integer ion counts, this example reports the original count units.

```sh
java -jar omicsmatic.jar cellprofiler measure \
  --labels cells.tif --image CD45.tif --image-name CD45 --divisor 1 --out cd45-measurements
```

To measure many markers together, create a UTF-8 TSV with the four columns below. A plane number selects a **one-based TIFF page**. Each page must have one grayscale sample per pixel. A multichannel stack can be supplied as a page per channel, or each marker can use a separate file. Relative paths resolve beside the TSV.

```tsv
image_name	image	plane	divisor
CD45	markers.tif	1	1
CD20	markers.tif	2	1
```

```sh
java -jar omicsmatic.jar cellprofiler measure \
  --labels cells.tif --channels channels.tsv --out marker-measurements
```

`--label-plane` selects the label page. `--mask` and `--mask-plane` restrict the signal to an aligned ROI. Edges are found on the object labels before applying the ROI. For differently sized labels and signals, the method uses their common top-left extent and warns about the crop. It applies no registration or interpolation.

The default divisor `auto` follows the original CellProfiler image conversion for the TIFF sample type. For example, unsigned 16-bit values are divided by 65,535 and floating values retain their scale. An explicit divisor uses the supplied scale before measurement in float32. Check the acquisition and upstream loading settings when interpreting the units. [CellProfiler image conversion](https://github.com/CellProfiler/core/blob/v4.2.5/cellprofiler_core/image/_image.py) · [Original measurement source](https://github.com/CellProfiler/CellProfiler/blob/v4.2.5/cellprofiler/modules/measureobjectintensity.py)

`results/objects.tsv` reports an `ObjectNumber` and 15 CellProfiler `Intensity_*` features per channel. These include integrated intensity (the sum of included pixel values), mean, population standard deviation, minimum and maximum, their object-edge counterparts, mass displacement, quartiles, median and median absolute deviation. `Pixels_*` and `EdgePixels_*` give the denominators. For a sorted object of size N, CellProfiler evaluates a quartile at the zero-based position N × fraction and uses the final sample when that position has no upper neighbor. Object IDs remain aligned across channels.

**Warnings and required actions**

- A zero-mass object can have undefined mass displacement. Masked objects can have undefined means. Nonfinite input pixels can propagate into measurements. Inspect the per-channel pixel counts and `WARNINGS.md` before using those values.
- A gap in the input label IDs yields a zero-filled row for the unused number. Use the count of present labels in `results/summary.json` when reporting cell counts.
- **SKIP3** reports missing inputs or a required original runtime. Supply the named files or install the requested edition where installation is permitted. The native intensity command runs with Java alone. **FAIL2** reports invalid settings, unreadable data, unsuccessful execution or unverifiable exports. Inspect the run diagnostics and warnings, correct the stated cause and use a fresh output directory.

## Run an original CellProfiler pipeline

```sh
java -jar omicsmatic.jar cellprofiler run \
  --pipeline pipeline.cpproj --runtime /path/to/cellprofiler --version 4.2.5 \
  --image-dir /path/to/images --plugins-dir /path/to/required/plugins --out original-run
```

Use an installed, trusted CellProfiler 4.2.4, 4.2.5 or 4.2.6 executable. A `.cppipe` supplies a text pipeline. For a `.cpproj`, the adapter reads the active experiment pipeline. Use a UTF-8 `--file-list` with one local path per line to specify the images, or supply `--image-dir`. Use `--first` and `--last` to select image sets, `--groups` for upstream grouping metadata, and `--data-file` when the pipeline uses a LoadData CSV. Check the output settings and include the required exporter modules. The adapter checks the original version, the completion marker and scientific exports. An interactive module requires the GUI step or previously curated labels.

The study runtime installer can be used on a compatible Linux host. It checks immutable upstream image identities and reports missing execution, download or installation prerequisites. Run it once for the editions you need.

```sh
python3 tools/literature/cellprofiler/original_setup.py \
  --root "$HOME/omics-tools/cellprofiler" --cache "$HOME/omics-cache/cellprofiler" --edition 4.2.5
```

The installed launcher for this example is `$HOME/omics-tools/cellprofiler/4.2.5/bin/cellprofiler`. P040 measurement also uses IMC plugins. [Runtime installer](../../../tools/literature/cellprofiler/original_setup.py) · [Pinned IMC plugin installer](../../../tools/literature/cellprofiler/original_plugins.py)

## What the papers measured

**P040, human tumour-draining lymph nodes.** The paper reports CellProfiler 4.2.5. Its three deposited projects were saved in 4.2.4. They prepare crops for ilastik, segment its output, and extract multichannel measurements from a mask. The last stage uses the IMC plugin `MeasureObjectIntensityMultichannel`. The native command measures a released mask and its corresponding marker planes. On the complete P001_1 field (500 × 500 pixels), all 65,040 published cell–marker means agreed within 5.2 × 10⁻⁹ ion counts, and integrated intensities matched the underlying pixel sums exactly. Recreating that mask requires the upstream classifier inputs. [Paper](https://doi.org/10.1038/s41586-026-10954-1) · [Author projects](https://github.com/pulmed/PLA2G2D-in-tumour-draining-lymph-nodes-regulates-anti-tumour-immunity/tree/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/DataProcessing/CellProfiler) · [Author images, masks and per-cell values](https://doi.org/10.5281/zenodo.20038486)

**P018, mouse brain.** CellProfiler quantified microglial soma and processes. A separate pipeline measured WFA and parvalbumin intensity over manually curated regions. The reporting summary lists 4.2.5 and 4.2.6 for both workflows. The released WFA project records 4.2.5. The published WFA tables contain 2,178 juvenile and 1,919 adult cell measurements, including 822 and 865 measurements around PV-positive cells, respectively. Across 10,754 published microglia and soma measurements, the reported form factors agreed with the values calculated from the released areas and perimeters within 1.2 × 10⁻⁹. To reproduce the per-ROI WFA measurements, supply the original signal and the curated labels. [Paper](https://doi.org/10.1038/s41586-025-09770-w) · [Reporting summary, pages 1–2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/41586_2025_9770_MOESM2_ESM.pdf) · [Authors' code deposit](https://doi.org/10.5281/zenodo.15785196)

## Validation records

The native command reproduced all 4,905 original intensity values across CellProfiler 4.2.4, 4.2.5 and 4.2.6 on 14 controls. All finite values agreed exactly, and all 117 undefined or infinite measurements had matching values. The controls include signed and unsigned integer TIFFs, label gaps, ROI masking and image edges. [Original comparisons](ORIGINAL-COMPARISON.json) · [Packaged build and command checks](BUILD.json)

On P040 the packaged adapter produced a byte-identical copy of the original runtime’s per-cell export (1,626 rows, 878 columns). Both reproduced the authors’ published marker means within 6.9 × 10⁻¹³ ion counts. The study comparison also records the area, shape and neighborhood checks. The source audit identifies the P018 workbooks and saved image projects. [Study comparison](STUDY-COMPARISON.json) · [Study methods and reproduction commands](STUDY-METHODS.md) · [Source inventory](STUDY-SOURCES.json) · [P018 manual-curation diagnostic](STUDY-P018-MANUAL.json)
