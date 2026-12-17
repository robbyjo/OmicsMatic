# Xenium nuclear and expanded-cell counts

[R045, Hwang et al., Nature (2025)](https://doi.org/10.1038/s41586-025-09083-y) analysed **two different segmentations** in the Xenium processing and analysis pipeline.

| Study role | Reported method | Local operation |
| --- | --- | --- |
| Nuclear boundaries | Xenium Ranger 2.0 `resegment` with `--resegment-nuclei=true` and `--expansion-distance=0` | Recompute DAPI nuclei and count on the unexpanded mask |
| Cell boundaries | Existing Xenium Analyzer output with 15 µm outward expansion | Expand the local nuclei up to 15 µm to form a separate comparison mask |

The authors used **resegment**. The [Ranger 2.0 command reference](https://www.10xgenomics.com/support/software/xenium-ranger/2.0/resources/XR-command-line-arguments) describes `import-segmentation` as a separate workflow accepting external assignments or masks. The [Xenium Onboard Analysis 2.0 algorithms](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/2.0/algorithms-overview/segmentation) document 15 µm in earlier versions and 5 µm in version 2.0 for free nuclear expansion. The paper's explicit settings take precedence in this comparison.

**Validation boundary.** OmicsMatic uses an independent 2D algorithm. The vendor uses a trained neural model with three-dimensional information. No vendor model, proprietary software or participant data were used. Both output masks in one local run share the same starting nuclei. The paper's existing Analyzer cells and newly segmented nuclei need not correspond one to one. This tool cannot recreate those separate populations from one image. It does not perform multimodal cell segmentation, clustering or differential expression.

## Run on a DAPI image

```sh
java -jar omicsmatic.jar xenium-nuclei resegment --input dapi.tif --transcripts transcripts.tsv.gz --features panel.tsv --pixel-um 0.2125 --expansion-um 15 --out paired
```

* Use a single-channel, full-resolution unsigned 8-bit or 16-bit BlackIsZero grayscale TIFF. A stack must have one page per Z plane with matching dimensions. Java takes each pixel's maximum across the stack. Export one channel and one resolution first for pyramidal images or unsupported compression. Use a lossless quantitative export with the original calibrated intensity scale.
* `--pixel-um` specifies square pixels. The default 0.2125 µm applies to [full-resolution Xenium morphology images](https://cf.10xgenomics.com/supp/xenium/xenium_documentation.html). Confirm the value for your export. For a crop supply `--origin-um X,Y` at the upper-left pixel edge in the transcript coordinate system. The default is `0,0`. X increases rightward and Y downward. Edge cells can be truncated.
* The default `--threshold auto` computes a single Otsu threshold, choosing the lowest maximizing integer. Foreground must be strictly brighter than the threshold. Use `--threshold N` to specify an intensity manually. A uniform image has no foreground with automatic thresholding.
* With `--split true`, an exact Euclidean distance transform uses the background and a virtual background border. Each eight-connected plateau that has no higher neighbour seeds a watershed. A priority queue floods to successively lower distance levels, breaking ties by insertion order. `--split false` keeps eight-connected components intact. Inspect touching nuclei and irregular shapes for splits or merges.
* Candidate nuclei with at least 95% of pixels below `--dapi-filter` are removed. The [vendor threshold](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/2.0/algorithms-overview/segmentation) defaults to 100 photoelectrons. Here the comparison uses the supplied image or maximum projection. Confirm intensity units before using 100, especially for rescaled images. Supply another cutoff in the input units or set 0 to disable this filter. Optional `--min-area-um2` removes smaller objects after the intensity filter and defaults to 0.
* The nuclear matrix always uses zero expansion. `--expansion-um` controls a second mask. It accepts 0 to 100 µm and defaults to 15 for R045. Each background pixel joins its nearest nuclear pixel within that radius. Distances use pixel centres. Ties choose smaller X then smaller Y. This is a local convention for resolving competition. Use 0 for identical masks or 5 for the version 2.0 free-expansion distance.

For a calibrated existing nuclear label image, use the following counting-only operation. It skips DAPI processing and preserves positive numeric labels.

```sh
java -jar omicsmatic.jar xenium-nuclei count --input nuclei.tif --transcripts transcripts.tsv.gz --pixel-um 0.2125 --expansion-um 0 --out recounted
```

Use a single 8-, 16- or 32-bit unsigned TIFF with 0 for background and IDs up to 2,147,483,647. Distinct regions with the same ID are treated as one object. Supply tabular data and TIFFs extracted locally. Native Xenium bundle, Zarr and Parquet reading are outside this command.

## Coordinates and counting

Provide a UTF-8 TSV, optionally gzipped, from a single registered image. The input uses the same five columns as the [transcript viewer](xenium-view.md).

```tsv
transcript_id	feature_name	x_location	y_location	qv
T1	GeneA	2.5	4.25	20
T2	GeneB	5.75	7.0	19
```

IDs must be unique. Existing assignments and Z coordinates are ignored. Pixel indices are the floor of each origin-adjusted coordinate divided by the pixel size. This uses left-inclusive, right-exclusive pixel bins. The tool records both XY assignments even below the quality cutoff. [Xenium output documentation](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/2.0/tutorials/outputs/xoa-output-understanding-outputs) describes a Q20 feature matrix. Only assigned rows with QV at least 20 enter the corresponding matrix.

Use `--features panel.tsv` with unique `feature_name` and `feature_type` columns to preserve the full panel, including zero-count features. Every observed name must be in a supplied panel. Otherwise, only observed names appear, with type `untyped`. Controls are retained. Filter by feature type before treating totals as gene expression.

| Output | Contents |
| --- | --- |
| `nuclei.tif`, `cells.tif` | Unsigned 32-bit label masks. Image calibration is in the manifest. |
| `assignments.tsv` | Per-transcript labels, location class and Q20 status. Zero means unassigned. |
| `nucleus-counts.tsv`, `cell-counts.tsv` | Sparse positive counts grouped by label and feature |
| `nucleus-objects.tsv`, `cell-objects.tsv` | All retained objects, physical centroids, areas, pixels, counts and distinct features |
| `features.tsv` | Feature axis with types. Missing matrix entries are zero across the indicated labels and features. |
| `manifest.yaml` | Calibration, parameters, file hashes and assignment totals |

**SKIP3** means a required file is unavailable. Restore it and retry. **FAIL2** indicates a format, calibration, option or data error. Inspect the console and `WARNINGS.md`. Use a new output directory. The implementation keeps the image masks, unique IDs and sparse count maps in memory. Increase the JVM heap with `-Xmx` before `-jar` or use a calibrated region. Do not sum independent overlapping crops.

## Reproduce synthetic checks

```sh
python docs/literature/xenium-nuclei/verify.py --source scratch --java /path/to/java --jar omicsmatic.jar --out new.json
```

The verifier generates deterministic images and a transcript table, then checks the Java output against SciPy 1.17.1 and scikit-image 0.26.0 using NumPy 2.4.4 and tifffile 2026.3.3. Independent reference operations include Otsu thresholding, Euclidean distances, regional maxima, watershed and label expansion. Decimal coordinate lookup, feature counts, centroids and areas are checked separately.

Five cases cover a three-plane DAPI stack with touching nuclei, zero expansion, the exact 95% dim-pixel threshold, nonconsecutive external labels and reimport of the generated mask. All 154,020 compared label pixels and 4,110 transcript rows matched. In the synthetic 15 µm case 45 Q20 transcripts fell in nuclei and 663 in expanded cells. At 0 µm both counts were 45. These are software controls. Reproduction of the paper's reported sample-level counts remains untested.

The verifier records the JAR digest, input checksums, library versions and mask hashes. [Article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12267058.1/PMC12267058.1.xml) SHA-256 was `364169c2046674d00934fe76be6f4f9319b9ba1a08348acf509d81b04e58ae53`.
