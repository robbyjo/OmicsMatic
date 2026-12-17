# OpenComet image measurements

[Baeten et al., R019](https://doi.org/10.1038/s41588-026-02752-2) report measuring the Olive moment of individual objects with the ImageJ OpenComet plugin. The [study Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649601/) give no plugin version. This native Java implementation covers the measurement and summary calculations in [OpenComet 1.3.1](https://cometbio.org/download_links.html) by Gyori and colleagues. Please cite [Gyori et al., Redox Biology (2014)](https://doi.org/10.1016/j.redox.2013.12.020) when using these methods.

The command takes prepared, background-corrected 8-bit grayscale data. It requires supplied regions of interest (ROIs) and statuses. Image acquisition, background correction, object detection, segmentation and outlier classification are outside this command. The project’s ImageJ macro support is separate. No plugin, display, Python or download is required for native measurements.

## Choose an input format

### Aligned PNG masks

```sh
java -Djava.awt.headless=true -jar "$JAR" opencomet masks \
  --image signal.png --comet whole.png --head head.png --tail tail.png \
  --outliers 3,7 --out measurements
```

Supply four same-size, single-channel 8-bit grayscale PNG files. In each mask, 0 represents background and values 1 through 255 identify objects across all three regions. For a single object a white-on-black mask uses ID 255. The signal image contains intensities. A zero intensity inside a mask still counts toward the area. Leave the tail mask black for an empty tail. Omit `--outliers` when all objects are normal. Each object’s bounding width extends from the first to the last occupied column. Use profiles when preserving explicit empty border columns or nonnumeric IDs.

**Check mask alignment and object IDs** if the command reports head pixels outside their matching objects or tail pixels differing from the whole object minus its head. These pixel checks can flag an incorrect mask even when totals agree. The command measures the supplied regions independently and leaves them unchanged.

### Column profiles

```sh
java -jar "$JAR" opencomet measure --input profiles.tsv --out measurements
```

Each row gives a column of one ROI. Use unique object IDs within the input, the same status (`normal` or `outlier`) throughout each object and a common horizontal pixel coordinate system. Within each object and region, supply consecutive ascending x coordinates, including empty columns in the bounding box. `pixels` counts masked pixels. `intensity_sum` is their integer sum, at most 255 times `pixels`. Supply the three ROI profiles independently because rasterizing shape differences can affect individual columns. Omit the tail rows only when the head occupies the whole object.

```tsv
object	status	region	x	pixels	intensity_sum
a	normal	comet	5	1	10
a	normal	comet	6	1	10
a	normal	comet	7	1	30
a	normal	comet	8	1	30
a	normal	comet	9	1	0
a	normal	head	5	1	10
a	normal	head	6	1	10
a	normal	tail	7	1	30
a	normal	tail	8	1	30
a	normal	tail	9	1	0
```

## Results and warnings

`measurements.tsv` contains 16 plugin measurements and two centroid columns. The DNA fields retain the plugin’s names for integrated intensity. Tail area and signal use whole-object minus head measurements. The two percentages are on the 0–100 scale. Both moment calculations multiply by the **fraction** of signal in the tail.

- `tail_moment` uses the difference between whole-object and head bounding widths.
- `olive_moment` uses the absolute horizontal separation of the two intensity centroids in pixels. Each centroid is the first column whose cumulative signal strictly exceeds half the ROI total. In the example, x coordinates 6 and 8 give an Olive moment of 1.5 and a tail moment of 2.25.
- An empty tail uses the head centroid. A nonempty zero-signal ROI produces a centroid one column beyond its right edge and a warning. Check mask alignment and the supplied intensity scale.

`summary.tsv` provides group counts, means, medians, sample standard deviations and extrema for the normal objects and the combined normal-plus-outlier set. A singleton has standard deviation zero. The original sum-of-squares variance can lose precision. Review any reported `NaN`. If only outliers are supplied the normal summary is omitted with a warning.

**Even-sized groups need attention.** OpenComet 1.3.1 `CometStatistics.java` computes the lower middle value plus half that same value. This can lie outside the data range. `plugin_median` preserves that behavior for comparison. Use **`conventional_median`** for the usual median averaging the two middle observations. Check `WARNINGS.md` and the supplied outlier flags before interpreting summaries.

**SKIP3** means an input is missing. Restore it and retry with a new destination. **FAIL2** reports invalid options, unreadable images, incompatible masks or invalid profiles. Check stderr, the status and any warning file. Correct the reported issue before re-running. A whole-object signal of zero cannot produce a usable fraction.

## Compare with the original plugin

Use Python 3.11+ with a full JDK including the Java source launcher. The [headless verifier](opencomet/verify.py) checks the following SHA-256 values before executing the original compiled plugin. The versions were selected for this comparison. The OpenComet archive supplies the GPLv3 terms.

**ImageJ version matters for the comparison.** With this exact synthetic image, the original plugin found six regions under ImageJ 1.51j and zero under [ImageJ 1.54p](https://repo.maven.apache.org/maven2/net/imagej/ij/1.54p/ij-1.54p.jar). The 1.54p run therefore produced no reference measurements. For the verifier use 1.51j. The native commands begin after segmentation, so this observation applies to the upstream detection step only.

| Artifact | SHA-256 |
| --- | --- |
| [OpenComet 1.3.1 source archive](https://cometbio.org/versions/v1.3.1/OpenComet_src_v1.3.1.zip) | `bfa3d01a00222ddce5d286fa2b53e322a7b4b2e9827c876098d0631edb95e81f` |
| Embedded `OpenComet_.jar` | `84118dbef77bc95085ba616bce93806e954cd319cb98a3620dcca6a8143cd439` |
| [ImageJ 1.51j](https://repo.maven.apache.org/maven2/net/imagej/ij/1.51j/ij-1.51j.jar) | `76c0dffa3bea0b1c9d78bbba73f127717428b981d1d69523a25bc9b119a81034` |

```sh
python3 -B docs/literature/opencomet/verify.py --java "$JAVA" --jar "$JAR" \
  --source OpenComet_src_v1.3.1.zip --imagej ij-1.51j.jar --out comparison.json
```

The verifier runs `CometAnalyzer.cometAnalyzerRun` on six synthetic geometric intensity patterns with zero background and exports the original ROI masks, independently counting pixels and summing columns. It requires matching profile and PNG results, exact numerical agreement with all 96 plugin measurements, 12 centroid coordinates and 160 summary values, and checks 32 conventional medians separately. The comparison uses no study images and tests measurement given the original masks.
