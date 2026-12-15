# Original OpenCV operations for numeric grids and static images

`opencv-image` runs the selected Python interpreter’s OpenCV functions for matrix resizing, landmark registration and static grayscale image measurements. The catalog contains **seven OpenCV observations across four papers**. Six describe the standalone operations below. R046 uses OpenCV in a dedicated multiplex-slide workflow. The original code paths below use an installed CPU OpenCV runtime. Each result includes the imported OpenCV and NumPy releases, parameters and output checksums.

| Study | Reported use | Inputs the command expects |
|---|---|---|
| P003 ¶170 | Resized genomic signal arrays to a defined length L for alignments across domains or states. The Methods describe mean and median pileups for different signals. | Supply the precomputed numeric matrix, output dimensions and chosen interpolator to `resize-original`. The released whole-domain Repli-seq script duplicates each input vector into two rows, pads out-of-bound positions with NaN, resizes to four rows and `n_bins` columns with OpenCV’s default linear interpolation, then averages the four rows. Domain selection and pileup are separate calculations. [P003 Methods](https://doi.org/10.1038/s41586-025-09890-3) · [Author code, reptiming.zip](https://zenodo.org/records/17467184) |
| P005 ¶60 | Shifted each section to the central canal origin, built an average reference template and applied OpenCV’s thin-plate-spline transformer to cell coordinates. | Supply the corresponding source and template landmarks and the translated coordinates to `tps-original`. [P005 Methods](https://doi.org/10.1038/s41586-025-09887-y) |
| P005 ¶70 | Applied the same type of landmark-based nonrigid registration to spatial-transcriptomic spots, then checked alignment against the spatial distribution of known genes. | The same coordinate command maps spot coordinates. Template construction and gene-based assessment require study data. [P005 spatial transcriptomics](https://doi.org/10.1038/s41586-025-09887-y) |
| P038 ¶115 | Combined area-filtered contours from three grayscale intensity thresholds per channel to measure overlap. | `overlap-original` returns the two masks, their pixel intersection and an overlap table. [P038 Methods](https://doi.org/10.1038/s41586-026-10993-8) |
| P038 ¶118 | Converted static images to grayscale, smoothed them, thresholded background and used morphological opening. | `opening-original` exports the prepared binary mask. Skeleton graph analysis and the downstream branching score need additional operations. [P038 Methods](https://doi.org/10.1038/s41586-026-10993-8) |
| P038 ¶121 | Segmented two channels with multilevel thresholds and connected-component area filtering, then exported two-dimensional centroids with channel identity. | `centroids-original` exports both masks and one centroid per final connected region. Triangulation and biological interpretations lie downstream of the exported points. [P038 Methods](https://doi.org/10.1038/s41586-026-10993-8) |
| R046 · PanGIAtlas | The notebook smooths the autofluorescence image with OpenCV, then subtracts channel-specific multiples of this background from six multiplex slide channels. | `ome-correction r046` runs the released image-specific workflow. [OME correction and validation](OME-CORRECTION.md) · [Pinned notebook, line 147](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/1_image_processing1.ipynb#L147) |

## Run the original library

Use one Python environment with NumPy and `opencv-contrib-python-headless` when TPS is needed. The base OpenCV wheel covers the other operations. For the measured controls, the contrib wheel was **4.10.0.84**, which reports `cv2.__version__ == "4.10.0"`. `--expected-version` checks this imported version. A missing interpreter, missing package, missing contrib shape function or version mismatch produces **SKIP3** and an actionable message in `WARNINGS.md`. [Official package variants](https://pypi.org/project/opencv-contrib-python-headless/4.10.0.84/)

```sh
java -jar omicsmatic.jar opencv-image resize-original \
  --input signals.tsv --rows 16 --cols 100 --interpolation linear \
  --python /path/to/python --expected-version 4.10.0 --out signals-resized

java -jar omicsmatic.jar opencv-image tps-original \
  --input spots.tsv --landmarks landmarks.tsv --regularization 0 \
  --python /path/to/python --expected-version 4.10.0 --out registered
```

The matrix TSV is rectangular numeric data without row or column labels. A literal NaN represents a missing signal value. The command preserves OpenCV’s interpolation of missing values, reports input and output NaN counts in its warning and rejects infinity. OpenCV takes the destination as (columns, rows). The adapter preserves this distinction and writes `matrix.tsv`. Choose `nearest`, `linear`, `area`, `cubic` or `lanczos4`. The default is OpenCV’s linear interpolation. The TPS point TSV has columns `id, x, y`. The landmark TSV has `id, source_x, source_y, target_x, target_y`. Both use tabs and unique IDs. Coordinates are float32 in OpenCV. Provide at least three distinct, noncollinear source landmarks. The transform maps each **source** point into the **target** space in the corresponding units. `points.tsv` retains the input point order and IDs. [OpenCV resize](https://docs.opencv.org/4.x/da/d54/group__imgproc__transform.html) · [OpenCV shape transformer](https://docs.opencv.org/4.x/dc/d18/classcv_1_1ThinPlateSplineShapeTransformer.html)

```sh
java -jar omicsmatic.jar opencv-image overlap-original \
  --input a.png --second b.png --thresholds 64,128,192 --thresholds-b 80,140,200 \
  --min-area 30 --max-area 4096 --python /path/to/python --out overlap

java -jar omicsmatic.jar opencv-image centroids-original \
  --input a.png --second b.png --thresholds 64,128,192 --thresholds-b 80,140,200 \
  --min-area 30 --max-area 4096 --connectivity 8 --python /path/to/python --out centroids

java -jar omicsmatic.jar opencv-image opening-original \
  --input a.png --threshold 96 --smoothing gaussian --blur-size 5 \
  --opening-size 3 --kernel cross --python /path/to/python --out opened
```

These example thresholds and areas belong to the photograph control below. Supply values calibrated for your input. Images are unsigned 8-bit grayscale, BGR or BGRA. Color data are converted to grayscale. For two channels, supply separate images on the same pixel grid. Coordinates are zero-based with x increasing to the right and y increasing down the image. Each threshold selects intensities **strictly greater** than its value.

- In `overlap-original`, the three intensities define two passes, following the released code. OpenCV thresholds at the low value with the middle intensity as the positive output, then at the middle value with the high intensity as the positive output. The high value is not a third cutoff. Each pass uses external contours, simple chain approximation and **strict** geometric area bounds (`min < area < max`). Accepted contours are filled and pooled per channel. A contour’s geometric area in square pixels can differ from its filled pixel count. The overlap table reports pixel counts, each channel’s covered fraction and intersection over union. An empty denominator is recorded as `NA`. [P038 released contour function, lines 425–460](https://github.com/dangerisom/Isom-Lab/blob/2c971015d9a4981f01c0932230e22114d2710616/github_website/projects/vesicle_colocalization_quantifier/code/vesicle_coloc_overlap_v2_1.py#L425-L460)
- In `centroids-original`, the first pass labels all pixels above the low threshold. Components with `min ≤ pixel count < max` contribute one centroid each. Each component at or above the maximum becomes a separate region for a second pass at the middle threshold. The same area bounds apply there. The high input bounds the middle setting. The output combines both passes without counting the parent region twice. Eight-neighbor connectivity matches the paper code. Four-neighbor connectivity is an optional sensitivity. The file `centroids.tsv` reports channel, component ID, pixel count and coordinates. [P038 released component selection, lines 728–776](https://github.com/dangerisom/Isom-Lab/blob/2c971015d9a4981f01c0932230e22114d2710616/github_website/projects/vesicle_triangulator/code/vesicle_transfer_triangulation_v10_1.py#L728-L776)
- In `opening-original`, choose Gaussian or box smoothing, a threshold and an odd-sized rectangular, cross or elliptical structuring element. Gaussian smoothing uses the OpenCV sigma derived from kernel width. The output is the binary `opened.png` after one erosion and one dilation with OpenCV’s default borders. The full released bpp application also removes small connected regions, fills holes, smooths the negative mask and performs additional interface and graph operations. [P038 released bpp preprocessing, lines 1038–1078](https://github.com/dangerisom/Isom-Lab/blob/2c971015d9a4981f01c0932230e22114d2710616/github_website/projects/bpp_identifier/code/bpp_identifier_v22_1.py#L1038-L1078)

## Independent static controls

The reference comparison uses a complete numeric grid, a two-row NaN-padded domain, five noncollinear source/target landmarks with a non-affine center displacement, and OpenCV’s own 512 × 480 fruit photograph. The blue and red channels form the two ordinary image inputs. Two unmodified static image function bodies from the authors’ tagged P038 source also ran on the photograph. A headless harness supplied the same numerical parameters and omitted the display window. Both author contour masks, both author component masks and all 119 author centroid coordinate pairs matched. Reproducing a study’s individual images additionally requires its original intensity calibration, landmarks, selected fields and numerical parameters. [Pinned photograph](https://github.com/opencv/opencv/blob/71d3237a093b60a27601c20e9ee6c3e52154e8b1/samples/data/fruits.jpg)

| Check | Measured result |
|---|---|
| Resizing | All 35 output coordinates matched `cv2.resize` for each of five interpolation modes. A separate padded-domain comparison checks every value, the complete NaN mask and the averages of the four output rows. |
| Registration | All eight query points retained their IDs. The maximum absolute error against a separately solved thin-plate-spline system was 1.91 × 10⁻⁶ in the control’s coordinate units. |
| Contours and overlap | Two masks contained 16,694 and 1,955 pixels. Their intersection had 1,374 pixels and their union had 17,275. |
| Connected components | Every output mask pixel and all 119 centroid coordinate pairs agreed with measured pixel memberships, 104 in the blue channel and 15 in the red channel. |
| Opening | All pixels matched an independent Gaussian smoothing, threshold, erosion and dilation calculation. 16,446 pixels remained positive. |

```sh
/path/to/python tools/literature/opencv_static_image_check.py \
  --jar omicsmatic.jar --image fruits.jpg --out opencv-check
```

For the optional original P038 function comparison, add `--author-source /path/to/Isom-Lab` pointing to the supplied v1.0.3 source tree. The checker verifies the two original file digests before execution. [Tagged source](https://github.com/dangerisom/Isom-Lab/tree/2c971015d9a4981f01c0932230e22114d2710616)

Omit `--image` to fetch the pinned official sample. Its SHA-256 is `9c031d80a1c52da5eca790db896baffec6a7e52bf786cdb7bbfca5c7f880e6a1`. [Portable checker](../../../tools/literature/opencv_static_image_check.py)
