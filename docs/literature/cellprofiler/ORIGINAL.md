# Original CellProfiler runtimes and image comparisons

The original headless program ran on Linux x86-64 from the authors’ three immutable CellProfiler images. P040 reports 4.2.5, and all three deposited P040 projects store 4.2.4. P018 reports 4.2.5 and 4.2.6. The deposited P018 WFA/PV project stores 4.2.5. The runtime receipt lists each image manifest, its config and layers, the extracted measurement module, and the executable and plugin fingerprints. [Runtime receipt](RUNTIME.json) · [4.2.4](https://github.com/CellProfiler/CellProfiler/releases/tag/v4.2.4) · [4.2.5](https://github.com/CellProfiler/CellProfiler/releases/tag/v4.2.5) · [4.2.6](https://github.com/CellProfiler/CellProfiler/releases/tag/v4.2.6)

## Install and verify the headless program

The preparer uses an unprivileged, private install on a Linux x86-64 host with `dpkg-deb`, Python 3 and glibc 2.38 or later. It downloads the original manifests by SHA-256, hashes every layer and config file, deduplicates shared layer downloads and uses Ubuntu’s pinned rootless `umoci` and `proot` packages. The original image supplies its Python, Java, Bio-Formats and CellProfiler dependencies. It checks the selected executable's reported version and fingerprints the original `MeasureObjectIntensity` module. The three source images are approximately 1.65–1.79 GB each before deduplication. The unpacked runtime directories are larger. [Installer](../../../tools/literature/cellprofiler/original_setup.py) · [Original image repository](https://hub.docker.com/r/cellprofiler/cellprofiler)

```sh
runtime="$HOME/.local/opt/omicsmatic/cellprofiler"
cache="$PWD/cellprofiler-downloads"
python3 tools/literature/cellprofiler/original_setup.py --root "$runtime" --cache "$cache" \
  --edition 4.2.4 --edition 4.2.5 --edition 4.2.6
python3 tools/literature/cellprofiler/original_setup.py --verify --root "$runtime" --cache "$cache" \
  --edition 4.2.4 --edition 4.2.5 --edition 4.2.6
"$runtime/4.2.5/bin/cellprofiler" --version
```

**SKIP3 — runtime unavailable.** Restore the selected original edition on a permitted host. Check the registry connection and writable temporary directory. An interrupted unpack identifies the partial location. Select a fresh installation directory or remove the verified disposable partial copy before retrying. **FAIL2 — integrity check failed.** Compare the reported cache file or installation with the published digest, restore a verified copy, then rerun verification. Both later editions and the source-project edition passed headless version checks.

## IMC project plugins

The P040 projects name five custom modules. Installing the matching package requires the original license and the five source files from ImcPluginsCP release v4.2.1. The study recorded the modules’ setting-revision numbers and did not publish a plugin checkout identifier. This release is the one documented by the reference IMC segmentation pipeline. CellProfiler 4.2.4 loaded all five modules. The observed revisions for `MeasureObjectIntensityMultichannel`, `MeasureImageIntensityMultichannel`, `ExportVarCsv`, `CropImage` and `StackImages` were 4, 3, 2, 4 and 2, respectively. [Pinned source](https://github.com/BodenmillerGroup/ImcPluginsCP/tree/a53bb7e1dea60b859d57677ea9a15281fa84d493) · [Reference pipeline](https://github.com/BodenmillerGroup/ImcSegmentationPipeline) · [Plugin installer](../../../tools/literature/cellprofiler/original_plugins.py)

```sh
python3 tools/literature/cellprofiler/original_plugins.py \
  --prefix "$runtime/ImcPluginsCP-v4.2.1" --cache "$cache"
```

Use `--plugins-dir "$runtime/ImcPluginsCP-v4.2.1/plugins"` with the OmicsMatic adapter, or `--plugins-directory` with upstream CellProfiler. Missing plugins can prevent the program from loading an authored pipeline. Check the module named in the diagnostic before rerunning it.

## Original numerical controls

The controls run the unmodified image module in an upstream `Workspace` with supplied two-dimensional intensity images, integer object labels and an optional binary ROI. They cover signed 8- and 16-bit images, unsigned 8-, 16- and 32-bit images, floating-point images, explicit scaling, a second TIFF page, label gaps, touching cells, image-frame edges, a singleton, zero-signal cells, partially and completely excluded objects, an empty image, a full-frame object and NaN or infinite source pixels. The 14 cases yielded 109 indexed rows and 15 intensity features per row in each original edition. They include signed endpoints, unsigned 32-bit values above 2³¹, and 39 nonfinite measurements per edition. For automatic scaling, the tests pass each raw TIFF array to the original Image.set_image function with conversion enabled. Coordinates from the separate `Location` category fall outside this operation. A separate original CLI run reads a 12 × 13 fluorescence TIFF through the image pipeline and saves it using the upstream `SaveImages` module. [Measurement controls](../../../tools/literature/cellprofiler/original_measurements.py) · [Headless control](../../../tools/literature/cellprofiler/original_headless.py)

Run the complete comparison from a Linux host with Java 21, NumPy and Pillow in the host Python environment. The original container images supply the analysis libraries. Use a fresh working directory whose path has visible directory names. CellProfiler's default Images filter excludes hidden directories.

```sh
python3 tools/literature/cellprofiler/original_controls.py \
  --root "$runtime" --out "$PWD/cellprofiler-comparison" --jar /path/to/omicsmatic.jar
```

The original and packaged headless commands process the same TIFF and saved pipeline for each edition. The comparison records both matrix checksums and checks the original image, project and pre-existing absolute export for byte or timestamp changes. [Complete comparison driver](../../../tools/literature/cellprofiler/original_controls.py)

The packaged Java result matched every original intensity value in all three releases. Across 4,905 comparisons the maximum absolute difference was zero, and all 117 nonfinite outputs matched. The three packaged headless runs each returned a 12 × 13 image with all 156 original pixel values. Each placed the result at `results/relocated-1/measured-signal.tiff` while preserving the author’s absolute export, input image and saved pipeline. [Native and headless measurements](ORIGINAL-COMPARISON.json) · [Per-edition headless comparisons](HEADLESS-COMPARISON.json)
