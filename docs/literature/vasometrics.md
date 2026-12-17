# VasoMetrics diameter measurements

[R016](https://doi.org/10.1038/s41588-026-02640-9) reports measuring intersegmental vessel luminal diameter with the VasoMetrics macro in ImageJ. The study does not specify the macro revision, original line placement, calibration or projection settings. The Java command implements the cross-line geometry and full width at half maximum (FWHM) calculation using the [original macro](https://github.com/mcdowellkonnor/Vasometrics/blob/8c8187d2e4cece9845b55328e134bef4d790a0bd/VasoMetrics.ijm) as the numerical reference. See also the [method paper](https://doi.org/10.21037/qims-20-920).

## Choose input geometry

For a prepared image, use a top-left, unsigned 8- or 16-bit BlackIsZero grayscale TIFF with square pixels. The command reads one channel. Each page must have the same dimensions and bit depth. Use `--stack frames` to evaluate each page independently or `--stack max` (default) for a single pixelwise maximum. Separate mixed time, depth and channel axes before use.

```sh
java -jar omicsmatic.jar vasometrics image --input synthetic.tif --through path.tsv \
  --length 24 --spacing 3.1875 --pixel-width 0.375 --stack frames --out series
java -jar omicsmatic.jar vasometrics image --input synthetic.tif --lines series/crosslines.tsv \
  --pixel-width 0.375 --stack max --out projected
```

These examples use synthetic coordinates. Provide the physical size of one pixel with `--pixel-width`. Widths and spacing use that same physical unit. Use 1 to report pixels. Coordinates are zero-based pixel centers, with x increasing to the right and y down.

* `--through` takes tab-separated x and y columns, one point per row. Supply the full integer cross-line length in pixels and the desired spacing in physical units. The first center is offset by half the unallocated length. At bends, the next center uses a circle around the previous point, so spacing is straight-line distance. Review the saved cross-lines, especially near a bend. Axis-aligned segments use vector normals to avoid the macro's undefined slopes. Horizontal paths start the cross-line at larger y.
* `--lines` takes tab-separated line, x1, y1, x2 and y2 columns. Use distinct IDs, equal integer lengths of at least 3 pixels and in-bounds endpoints. The command samples a one-pixel-wide line by bilinear interpolation. Preserve endpoint order.
* `--input` in profiles mode takes tab-separated frame, line and samples columns. Give the raw samples as a comma-separated series, including the last point. Supply complete equal-length profiles with at least four values, positive increasing frame IDs and the same line IDs in every frame.

```sh
java -jar omicsmatic.jar vasometrics profiles --input profiles.tsv --pixel-width 0.375 --out widths
```

```tsv
frame	line	samples
1	A	0,1,4,8,4,1,0
1	B	0,1,3,6,3,1,0
```

## Review results before use

**Check the flagged lines in `diameters.tsv`.** The original macro normalizes against the entire profile but omits the last sample when calculating crossings. It refines the threshold using derivative zero crossings and truncated indices. The width spans the outermost intersections. Exact hits can be counted on both adjoining segments. Inspect multiple crossings even when the reported diameter is finite.

* The diameter is NaN for constant profiles, an adjusted threshold below 0.2, fewer than two intersections or a displayed zero width. The raw_width column preserves any zero before display conversion.
* `frames.tsv` reports the number of non-NaN raw widths, their mean and the sample standard deviation. Raw zeros contribute to the summary as in ImageJ. Empty summaries and standard deviations from one line are undefined. Check counts before interpreting a frame.
* `crosslines.tsv` contains the geometry used for image analysis. Automatic selection of line length, interactive ROI editing, image acquisition and the original study's biological measurements are outside this comparison.

**SKIP3** means an input is missing. Restore the named file or skip that analysis. **FAIL2** means validation or processing failed. Read the diagnostic, correct the calibration, dimensions, geometry or table, and use a fresh output directory. The command uses Java alone. Python and ImageJ are required only for verification.

## Compare against ImageJ

Download [VasoMetrics.ijm](https://raw.githubusercontent.com/mcdowellkonnor/Vasometrics/8c8187d2e4cece9845b55328e134bef4d790a0bd/VasoMetrics.ijm) and [ij-1.54p.jar](https://repo.maven.apache.org/maven2/net/imagej/ij/1.54p/ij-1.54p.jar) into a reference directory. The [verifier](vasometrics/verify.py) checks both SHA-256 digests. Run it with Python 3.11 or newer and a JDK that can launch Java source files.

```sh
python -I -B docs/literature/vasometrics/verify.py --java /path/to/java \
  --jar omicsmatic.jar --source reference --out check.json
```

The comparison runs the original geometry calculations with endpoint capture in place of ROI display, then uses ImageJ profile sampling and the original normalization and width functions. It bypasses the macro's user interface, startup installation and update checks. Three synthetic frames and their maximum projection test ten cross-lines per image. Another 36 profiles exercise undefined values and multiple intersections. The checks cover 40 endpoint coordinates and 90 width or summary values, including undefined results. Finite values use absolute tolerance 1e-8.
