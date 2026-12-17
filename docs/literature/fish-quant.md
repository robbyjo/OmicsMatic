# FISH-quant 3D Gaussian spot fitting

[P163, Taylor et al.](https://doi.org/10.1038/s41588-024-01911-7) used MATLAB R2024a and FISH-quant to fit thresholded 3D spots. The paper omits the toolbox revision and fitting settings. This native Java command implements the free-width model in the [public MATLAB source snapshot](https://github.com/imcf/FISH_Quant/tree/6322fc0ff2ff3fafd4e2718ef410a5cdf79c4dfa/Toolbox). It fits supplied candidates on the **raw intensity stack**. Keep the thresholding and region labels used to prepare your candidate table. The command has no automatic site-type assignment or transcript-count calibration.

## Run a fit

Use a fresh output directory. The values below belong to the synthetic comparison, so provide your own settings in real use.

```sh
java -jar omicsmatic.jar fish-quant fit --stack raw.tif --spots candidates.tsv \
  --xy-nm 105 --z-nm 275 --radius-xy 4 --radius-z 3 \
  --sigma-xy-nm 55,139,240 --sigma-z-nm 90,310,600 --out localized
```

* Use a single-channel, top-left, unsigned 8- or 16-bit grayscale TIFF with black at zero. Each page is one Z plane. Split timepoints and channels beforehand. Allow space for eight bytes per voxel in the Java heap plus decoding overhead.
* The TSV requires unique `id` values and one-based integer `x`, `y`, `z` values in column, row, page order. Keep any extra candidate metadata separately and join it by ID.
* Specify XY and Z spacings in nanometres. The radii use voxel counts. The command clips each window to the stack and requires at least three samples on each axis. The original grid transposes unequal lateral dimensions. To avoid ambiguous coordinates, the Java command rejects nonsquare XY windows.
* Provide minimum, initial and maximum standard deviations in nanometres for both widths. Use a positive minimum and a distinct maximum.

```tsv
id	x	y	z
point_1	8	9	6
point_2	20	9	7
```

## Interpret the results

[The model](https://github.com/imcf/FISH_Quant/blob/6322fc0ff2ff3fafd4e2718ef410a5cdf79c4dfa/Toolbox/fun_Gaussian_3D_v2.m) averages the Gaussian over each voxel using an error-function difference along each axis. A shared XY width and separate Z width describe one peak. The initial position is its raw intensity centroid. Amplitude and constant background are nonnegative. The Java optimizer uses bounded damped least squares with analytic derivatives and up to 100 iterations. The original uses MATLAB `lsqcurvefit`, so convergence and local minima may differ.

`fits.tsv` records one row per candidate. Positions and initial centroids use global nanometres, with the first voxel center at (0, 0, 0). The amplitude is the Gaussian height above background before voxel averaging. RSS is the sum of squared intensity residuals. **Check the clipped, at_bound and outside_crop flags** before interpreting results. Overlapping candidates are fitted independently. Closely spaced peaks and off-center signal may bias a single-peak fit.

**SKIP3** means a required file is missing. Restore the input or skip the analysis. **FAIL2** means the input or optimizer failed a check. Inspect the reported candidate, stack geometry, pixel scales and bounds, then rerun in a new directory. Failed runs retain diagnostics and exclude partial tables.

## Reproduce the numerical comparison

Use Python with NumPy, SciPy and tifffile. Place the original files listed in [the verifier's checksum table](fish-quant/verify.py) in one directory, preserving bytes. No third-party source files are bundled.

```sh
python -I -B docs/literature/fish-quant/verify.py --source /path/to/Toolbox \
  --java /path/to/java --jar omicsmatic.jar --out comparison.json
```

The verifier evaluates the pinned MATLAB voxel expressions through NumPy and fits them with SciPy's bounded least squares. It checks six noisy synthetic peaks, including an axially clipped crop and a zero-valued voxel, across 66 fitted quantities. Absolute tolerance is 0.00001 plus a relative allowance of 0.0000002. The comparison tests the equations and optimizer agreement. The original MATLAB runtime and study images were unavailable.
