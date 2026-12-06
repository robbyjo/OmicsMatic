# CellProfiler study validation

## P040 human lymph-node imaging mass cytometry

Van Krimpen and colleagues quantified staining in segmented cells from melanoma-draining lymph nodes. Their GitHub repository contains three CellProfiler projects. Each records CellProfiler 4.2.4 and pipeline revision 424. The first prepares training images for Ilastik, the second generates masks using pixel-class probabilities, and the third measures individual cells. The third project includes multichannel intensity plugins. The authors' analysis calls `imcRtools::read_cpout` to import mean `FullStack` intensities. The CellProfiler input range and the reader's scaling matter when comparing these values. [Study](https://doi.org/10.1038/s41586-026-10954-1) · [Authors’ projects](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/tree/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/DataProcessing/CellProfiler) · [Authors’ processing script](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/DataProcessing/R/01_Processing_and_QC.Rmd) · [IMC measurement units](https://bodenmillergroup.github.io/ImcSegmentationPipeline/measurement.html)

We used the first complete field in the release, `P001_1`, with all 500 × 500 pixels and all 40 markers. Its label mask has 1,626 cells. Each cell's identifier and area match its published record in the 870,277-cell SpatialExperiment. The image and mask collections each contain 352 fields. All ten million stored image values round-trip exactly through the original 16-bit encoding. Dividing the reconstructed integer signal by 65,535 recovers the exact stored double at every pixel. The native run uses the integer signals with divisor 1. The upstream `Image.csv` reports the 65,535 multiplier for converting its intensity columns to the released assay units. [Original data, CC BY 4.0](https://doi.org/10.5281/zenodo.20038486) · [Source object checksums](STUDY-SOURCES.json)

The native comparison checks all 65,040 published object–marker means, every object's area, and 65,040 integrated intensities against independently summed image pixels. The upstream comparison uses CellProfiler 4.2.4 and the reference ImcPluginsCP v4.2.1 release. The study project records module revision 4 for `MeasureObjectIntensityMultichannel`. Its original plugin checkout was unspecified. The measurement branch retains the authors' label conversion, original `FullStack` object- and image-intensity settings, shape, neighborhood and spreadsheet modules. Both original and adapter runs use the unaltered two-dimensional mask and all 40 channels. The independent study checks include area, eight-pixel neighbor counts, eccentricity, both axes and mean radius. [Numerical results](STUDY-COMPARISON.json)

**Earlier segmentation stages remain pending.** The released RDS files supply the final image stacks, labels and author measurements. They did not supply the matching Ilastik probability images, trained classifier or acquisition metadata CSV needed for the original full pipeline. The projected measurement branch omits the absent probability input, its output measurements, metadata import and downstream batch/metadata exports. To replay the full experiment, supply the original probabilities, acquisition metadata, channel metadata and corresponding Ilastik inputs.

## P018 mouse cortical imaging

The CCN1 study used manually curated WFA and PV regions and measured integrated staining on the original, unprocessed fluorescence images. A second workflow measured microglial soma size, processes and skeleton morphology. The reporting summary names CellProfiler 4.2.5 and 4.2.6 for both analyses. The deposited WFA project specifically records 4.2.5 and contains three `MeasureObjectIntensity` modules. The four deposited morphology project files include older revisions. [Study](https://doi.org/10.1038/s41586-025-09770-w) · [Original project and data archives](https://doi.org/10.5281/zenodo.15785196) · [Reporting summary restoration](STUDY-REFERENCE-GCS.json)

| Author WFA endpoint | Juvenile cells | Adult cells |
| --- | ---: | ---: |
| WFA around all WFA-positive cells | 2,178 | 1,919 |
| WFA around PV-positive cells | 822 | 865 |

The four figure-source worksheets provide per-cell values and group labels. The source audit records group sizes, minima, medians and maxima. Ten of the 11 microglia measurement/example CSVs provide area, perimeter and form factor. Recomputing form factor as 4π × area / perimeter² agreed with all 10,754 published records within 1.20 × 10⁻⁹. **The P018 pixel-to-measurement comparison remains pending.** To reproduce the WFA/PV values, provide the matching original image planes and manually accepted ROI labels. Neither the project archive nor the numerical source tables supplied those pairs. [Source audit](STUDY-SOURCES.json)

The headless adapter opened the original WFA project and reported `EditObjectsManually` before running image analysis. It exited with code 2 and wrote instructions to complete ROI review in the original GUI, export the labels and use `cellprofiler measure`. The check produced zero scientific outputs. [Original-project diagnostic](STUDY-P018-MANUAL.json)

## Reproduce the P040 measurement comparison

Use R, a Python environment with NumPy, pandas, h5py and tifffile, the published JAR, and the upstream runtime and plugins documented in the project. Set `study_dir` to a private work directory with room for the source RDS files. The `CytoImageList` is monolithic. R used about 27 GB of vector memory when reading the full image collection to select one field.

```sh
scripts=tools/literature/cellprofiler
python -B "$scripts/study_sources.py" "$study_dir/source" "$study_dir/source-audit.json" --download
Rscript --vanilla "$scripts/study_extract_p040.R" "$study_dir/source" "$study_dir/export"
python -B "$scripts/study_p040.py" prepare "$study_dir/source" "$study_dir/export" "$study_dir/prepared"
mkdir "$study_dir/direct"
"$runtime" -c -r -p "$study_dir/prepared/p040-fullstack-measurement.cppipe" \
  -i "$study_dir/prepared/upstream-input" --file-list "$study_dir/prepared/files.txt" \
  --plugins-directory "$plugins" -o "$study_dir/direct"
python -B "$scripts/study_benchmark.py" --export "$study_dir/export" --prepared "$study_dir/prepared" \
  --direct "$study_dir/direct" --runtime "$runtime" --plugins "$plugins" --jar "$jar" --out "$study_dir/benchmark"
```

To check the P018 project's manual-curation diagnostic, set `runtime425` to the CellProfiler 4.2.5 entry point. The command checks the original project SHA-256, exit code, user-facing guidance and absence of results.

```sh
python -B "$scripts/study_manual_check.py" --pipeline-archive "$study_dir/source/CellProfilerPipelines-main.zip" \
  --file-list "$study_dir/prepared/files.txt" --runtime "$runtime425" --jar "$jar" --out "$study_dir/p018-check"
```
