# Quantitative imaging workflows

Use `imaris` to extract image intensities and compare labelled three-dimensional spots. Use `matlab` to estimate bootstrap intervals for means or fit a nonlinear response to a table of measurements. These operations run locally in Java. Each example uses a fresh output directory and `omicsmatic.jar` as the filename of the executable JAR.

## Extract an IMS image stack or projection

```sh
java -jar omicsmatic.jar imaris export-image --input specimen.ims --resolution 0 --timepoint 0 --channel 0 --projection stack --out stack
java -jar omicsmatic.jar imaris export-image --input specimen.ims --resolution 0 --timepoint 0 --channel 0 --projection max --out projection
```

Indices start at zero. `stack` writes all logical Z planes for one resolution, time point and channel. `max` projects those planes onto XY. Both write `image.tif` and `image-metadata.json`. The reader removes HDF5 storage padding and preserves unsigned 8-, 16- and 32-bit or 32-bit floating-point intensities. Floating NaN propagates at its XY position in a maximum projection. Allow space for uncompressed pixels. The writer uses BigTIFF when 64-bit offsets are needed. Replaying a desktop scene or manual segmentation requires the original scene files and an appropriately licensed Imaris installation.

## Measure proximity and summarize distances

```sh
java -jar omicsmatic.jar imaris nearest-spots --spots spots.tsv --reference erythroblast --out closest
java -jar omicsmatic.jar imaris summarize-distances --input closest/nearest.tsv --out distances
```

Supply `image`, `time`, `group`, `id`, `x`, `y` and `z` columns with coordinates in micrometres. The nearest eligible reference must share the image and time point. A reference spot excludes itself. Read `nearest.tsv` for the reference ID, Euclidean center-to-center distance and per-spot status. Set distinct image IDs for independent images or organoids.

For original Imaris Position CSVs, replace `--spots spots.tsv` with `--sets sets.tsv`. Give one row per population with columns `image`, `group` and `file`. Paths resolve relative to the manifest. Supported CSV units include micrometres, nanometres and millimetres. When the units column is absent, the command assumes micrometres.

For exported measurements, set `--group` and `--distance` to the appropriate column names. `summary.tsv` keeps signed distances and counts missing measurements separately. Negative exported distances require their source geometry for interpretation. Optional `--anova true` writes an ordinary one-way ANOVA to `anova.tsv`. Each measured row is an observation. For biological replicates, supply data at the intended unit of analysis.

## Estimate bootstrap intervals for means

```sh
java -jar omicsmatic.jar matlab bootci --input responses.tsv --values pre,post --group condition --nboot 1000 --type bca --seed 42 --out ci
```

Supply finite numeric values for the selected columns. Within each group, a replicate resamples whole rows and uses the same draw for all selected columns. The default is a two-sided 95% bias-corrected and accelerated interval. Other options are percentile (`per`), bias-corrected percentile (`cper`) and bias-corrected normal (`norm`). `intervals.tsv` records the observed means, interval bounds and applicable diagnostics. `bootstat.tsv` records every replicate mean.

To compare two implementations with the same draws, use `--indices draws.tsv` in place of `--seed`. Supply `group`, `replicate` and `indices` columns with one-based replicate numbers and comma-separated one-based row numbers within each group. For a nested study design, resample at the intended biological unit.

## Fit a nonlinear model and obtain coefficient intervals

```sh
java -jar omicsmatic.jar matlab fitnlm --input adsorption.tsv --x pressure --y volume --formula "b1*(1-exp(-b2*x1))" --initial 500,0.0001 --out adsorption
java -jar omicsmatic.jar matlab coefci --fit adsorption --alpha 0.01 --out ci99
```

Use one or more numeric predictor columns with `--x`, one response column with `--y` and one starting value per coefficient. Alternatively, choose a built-in model with `--model brdu-pulse`, `power-sum` or `interaction`. For `brdu-pulse`, supply the initial values in the order tau, m, ti, sigma.

`fit.tsv` reports sample counts, residual degrees of freedom and fit diagnostics. `fitted.tsv` ties fitted values and residuals to source rows. `coefficients.tsv` gives individual two-sided Student-t Wald intervals on the original coefficient scale. `coefci` changes the confidence level using the saved standard errors and residual degrees of freedom. Review convergence and rank warnings before interpreting an interval. Replaying an original MATLAB script may require a licensed MATLAB installation, the appropriate toolboxes and the authors’ inputs.

## Measure morphology in MRC sections

```sh
java -jar omicsmatic.jar matlab-morphology measure --input class-averages.mrc --angstrom-per-pixel 1.916015625 --layout matlab-columns --masks true --out particles
```

The P028 workflow thresholds each section and measures the largest eight-connected foreground object. Choose `matlab-columns` to reproduce the author workflow’s pixel ordering or `mrc-rows` for conventional row interpretation. Set the pixel calibration for your image. `measurements.tsv` records area, centroid, orientation, major and minor axes, eccentricity and counts of foreground pixels. The major and minor axes appear in pixels and ångströms. Empty sections have missing ellipse measurements. Request `--masks true` to inspect the selected pixels in the per-section PGM images. [P028 measurement and figure check](literature/imaging-workflows/LDL-MORPHOLOGY.md)

## Correct an R046 multiplex OME-TIFF

```sh
java -jar omicsmatic.jar ome-correction r046 --input region.ome.tif --python /opt/imaging/bin/python --sublevels 0 --out corrected
```

The first image series must contain unsigned 8- or 16-bit CYX data with one time point and Z plane and physical pixel dimensions in micrometres. Its seven channels must be DAPI, Opal 570, Opal 690, Opal 480, Opal 620, Opal 520 and Sample AF, in that order. Slides may contain additional overview or label series. This command runs pyometiff, OpenCV and tifffile to apply the authors’ autofluorescence correction and create the T-cell maximum projection. Select an interpreter that has those packages, NumPy and the required codecs installed. `--sublevels 0` writes the full-resolution output for a small region. The default requests eight pyramid sublevels. Use `--channel-metadata published` for the author’s convention or `named` for explicit OME channel names. Inspect `channels.tsv`, `summary.json` and `corrected.ome.tif`. [R046 workflow](literature/imaging-workflows/OME-CORRECTION.md)

## Measure ROI area, track regions or quantify synapses

```sh
java -jar omicsmatic.jar pracma polyarea --regions polygons.tsv --um-per-pixel 0.4983437248734626 --out areas
java -jar omicsmatic.jar roimatchpub match --sessions sessions.tsv --transform registered --threshold 0.5 --out tracks
java -jar omicsmatic.jar matlab-synapses density --spots synaptic-spots.tsv --fields fields.tsv --dimensions 2 --out synapses
```

For `pracma`, give each polygon’s ordered pixel vertices as space-separated `x,y` pairs in the `Points` column. The example uses the R046 pixel scale. Use your image calibration to obtain square micrometres. `regions.tsv` preserves the input columns and appends signed and absolute area. Reversing the vertex order changes the sign. Self-intersections cancel algebraically.

For `roimatchpub`, supply `session` and `mask` columns pointing to single-channel integer label masks. Zero is background. `registered` expects prealigned masks with equal dimensions. For `affine` or `projective`, supply moving/fixed control points with `--controls`. Review `candidates.tsv` with the overlays. Copy that table, enter `accept` or `reject` in the decision column, then rerun into a new directory with `--decisions reviewed.tsv` to write `accepted.tsv`. [Source, calibration and ROI review](literature/imaging-workflows/ROI-AND-AREA.md)

For synapse density, label the measured spots `Syp` and `HOMER1`. The field table requires `image`, `time`, `plate`, `well`, `area_um2` and `keep`. Choose XY distance with `--dimensions 2` or XYZ distance with `--dimensions 3`. A HOMER1 spot can assign to a nearest Syp spot within an inclusive 1 µm radius. Count each assigned Syp spot once per field. `assignments.tsv`, `fields.tsv` and `wells.tsv` expose the assignments, retained areas and resulting densities.

## Apply OpenCV image operations

```sh
java -jar omicsmatic.jar opencv-image resize-original --input matrix.tsv --rows 128 --cols 128 --interpolation linear --python /opt/imaging/bin/python --out resized
java -jar omicsmatic.jar opencv-image tps-original --input points.tsv --landmarks pairs.tsv --python /opt/imaging/bin/python --out transformed
```

For `resize-original`, supply a rectangular numeric TSV without a header. NaN can represent terminal padding in the P003 chromosome workflow. Choose the interpolation mode explicitly when matching a study. For a thin-plate spline, `points.tsv` has columns `id,x,y` and `pairs.tsv` has `id,source_x,source_y,target_x,target_y`. Separate the fields with tabs. Use an OpenCV build with the contrib shape module for `tps-original`. `--expected-version` can require a specific cv2 release.

For microscopy masks, `overlap-original` and `centroids-original` accept two image channels, three ordered thresholds and object area limits. `opening-original` takes a single image, threshold, smoothing method and opening kernel. Check the masks and measurements against the study’s threshold and connectivity choices. [Operations, study settings and validation](literature/imaging-workflows/OPENCV.md)

## Fit nonnegative component weights

```sh
java -jar omicsmatic.jar pracma lsqnonneg --basis signatures.tsv --observations samples.tsv --out decomposition
```

Begin both tables with a `feature` column in identical row order. The basis has a column for each component and the observations have a column for each sample. Read `coefficients.tsv` for nonnegative fitted weights, `residuals.tsv` for the feature-level residuals and `fit.tsv` for sample diagnostics. The command flags a cosine similarity below 0.90 or an undefined value for review.

## Warnings and incomplete analyses

**SKIP3 (exit 3)** identifies an unavailable input or prerequisite. Check the named path and restore the indicated file or runtime before rerunning into a fresh output directory.

**FAIL2 (exit 2)** reports malformed data, an invalid option or an analysis failure. Read the command diagnostic and `WARNINGS.md` when present. `analysis-status.json` records the output status. A completed run can also carry warnings, for example when a frame contains no eligible reference spots or a group has an undefined interval.
