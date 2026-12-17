# Adiposoft image measurements

[R026, Hinte and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC11634781/) measured adipocyte size in inguinal and epididymal sections using Fiji and Adiposoft. They report five to ten fields per section and four biological replicates. They do not specify plugin releases, calibration, diameter limits or editing settings. The examples below use synthetic test settings.

## Choose the measurement path

Prepare a tab-separated manifest. Each image needs a unique ID and a single top-left TIFF plane. Paths may be relative to the manifest.

```tsv
replicate	section	image	file	pixel_size
R1	section1	field1	one.tif	0.5
R1	section1	field2	two.tif	0.5
R2	section2	field3	three.tif	0.5
```

Use `--units um` with the measured micrometres per pixel, or `--units pixel` with a pixel size of 1. Pixels must be square. Supply the scale explicitly even if the TIFF has calibration metadata. Use comparable resolutions when pooling pixel measurements. For the automatic macro use at most four decimal places.

### Automatic segmentation

```sh
java -jar omicsmatic.jar adiposoft segment --images images.tsv --units um \
  --plugin /private/adip.jar --imagej /private/1.51j.jar \
  --min-diameter 5 --max-diameter 75 --edges keep --out measured
```

Use unsigned 8-bit grayscale or 8-bit-per-channel RGB TIFFs. Specify the two diameter limits in the selected units. Use `--edges exclude` to discard objects touching image boundaries. The command runs the original macro's automatic segmentation and area measurements in separate ImageJ batch processes, bypassing dialogs, manual editing and final display. The original script includes a fixed 8,000-pixel particle filter before watershed separation. Calibrating the final diameter limits does not rescale this earlier filter. Inspect the ROI archives overlaid on the input images before interpretation.

The tested comparison uses JDK 21, [Adiposoft 1.16 from ImageJ](https://imagej.net/plugins/adiposoft) and ImageJ 1.51j. Use the following files only if installation and use are permitted. An available graphical session or virtual display is required for ImageJ batch execution. The default time limit is 300 seconds per image. Use `--timeout SECONDS` to change it.

| Local filename | Source | SHA-256 |
| --- | --- | --- |
| adip.jar | [Original macro JAR](https://drive.google.com/file/d/1TjfoogPQK2NB4VRpZxVn-BgcziCqrS8S/view?usp=sharing) | `1de6c6880bd49908e8a26f4ef72cc098f45fb743a4188bbe2e38c8f33bdcaff7` |
| 1.51j.jar | [ImageJ 1.51j](https://repo.maven.apache.org/maven2/net/imagej/ij/1.51j/ij-1.51j.jar) | `76c0dffa3bea0b1c9d78bbba73f127717428b981d1d69523a25bc9b119a81034` |

**Runtime warning.** The plugin's macro header includes a research-use and distribution notice alongside a GPL notice. Supply a private copy for eligible research. This project distributes neither the macro nor its JAR. Follow the authors' citation request for [Boqué et al.](https://pubmed.ncbi.nlm.nih.gov/20358352/) and see the [method paper](https://doi.org/10.1194/jlr.D023788).

ImageJ 1.52n, 1.52p, 1.53s and 1.54p detected zero qualifying objects in the initial grayscale comparison. ImageJ 1.51j detected 48. The conversion to a binary mask differed in lookup table polarity. This is why the runtime is pinned. The study's original image processing environment remains unknown.

### Reviewed labels in native Java

```sh
java -jar omicsmatic.jar adiposoft labels --images masks.tsv --units um --out reviewed
```

Use the same manifest format with unsigned 8- or 16-bit BlackIsZero label TIFFs. Zero denotes background. Give each object its own positive ID. Repeated IDs are combined even across disconnected regions. A binary image with one foreground value represents one object. This path measures the supplied objects directly without ImageJ, segmentation or size filtering.

## Inspect the outputs

* `objects.tsv` contains area in squared units and equivalent diameter in linear units. Adiposoft computes the latter as `sqrt(4 * area / 3.1416)`. Selection uses full-precision π.
* `images.tsv` reports per-field means, counts and status. Automatic runs retain each nonempty field's ImageJ ROI ZIP and a numbered log. The ROI index is one-based. Reviewed masks preserve label IDs.
* `sections.tsv` groups by replicate and section. Pooled means weight every object equally. Image means weight each nonempty field equally. These additional summaries do not establish the study's aggregation method. Treat biological replicates as the independent units.

**SKIP3** means an input, runtime or display is missing. Restore it where allowed or skip that analysis. **FAIL2** means an invalid input, checksum mismatch, runtime failure or no detected objects across the run. Check status, paths, parameters and images before retrying with a new output directory. A successful run with individual empty fields reports a warning. Empty fields contribute to field counts and have no measured means. Keep the manifest and image outputs private.

## ImageJ worker limit

The adapter and reference check use one logical processor for the ImageJ child JVM. A parallel test on ImageJ 1.51j stalled in the rank filter. Use a HotSpot-compatible Java runtime that supports `-XX:ActiveProcessorCount=1`. If a field times out, check the field log and display, then retry with a new output directory. Adjust `--timeout` only if processing needs longer. The default is 300 seconds per field.

## Verify against ImageJ

```sh
python -I -B docs/literature/adiposoft/verify.py --java /path/to/java \
  --jar omicsmatic.jar --source /private --out check.json
```

The [verifier](adiposoft/verify.py) uses both files named above. It runs the original automatic macro sections on synthetic disks and exports independent ROI measurements and label masks. It checks the automatic adapter, native label measurements, field and section summaries, missing inputs and invalid files. The grayscale and RGB checks use different scales, cutoffs and edge settings. They compare 48 and 26 ROI payloads byte for byte and 148 area and diameter pairs across the two measurement routes. No study slide or manual editing session was reproduced.
