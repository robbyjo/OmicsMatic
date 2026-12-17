# Offline nanowell image review

[R007, scDNA-seq methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631757/) reports using SmartChipApp to identify singly occupied wells and cell states from paired fluorescence images. [Laks et al.](https://doi.org/10.1016/j.cell.2019.10.026) describe intensity and area thresholding followed by human review. The [public release](https://github.com/shahcompbio/smartchipapp/tree/cb2fc7b54c427e0570e2b86a9d8b357d25ae7932) includes a parameter workbook and compiled application. It does not specify the complete segmentation and matching algorithm.

**Results are provisional fluorescence labels.** This independent Java implementation estimates well occupancy and state from already acquired channels. The assumptions below make its behavior reproducible. The defaults come from the template. The authors have not specified the R007 settings. No study images or original SmartChipApp executable were used for comparison. The command works entirely offline and produces no instrument instructions.

## Supply aligned channels and regions

Use two distinct, already registered, single-plane grayscale PNG or TIFF files of equal dimensions and bit depth. Up to 32 million pixels per channel are supported, with up to four million pixels per well. Use top-left, BlackIsZero TIFFs with one unsigned 8- or 16-bit sample per pixel and no extra bands. The command checks the TIFF tags before decoding to prevent intensity inversion and coordinate mismatches. Preserve unsigned 16-bit pixel values for the template profile. Here the green channel denotes the CFSE signal and the red channel is the dead-cell marker. Confirm registration and channel assignments independently. An image with the same dimensions can still be misregistered.

Use a tab-separated `regions.tsv` with one nonoverlapping rectangular region per well. Coordinates are zero-based upper-left pixel indices. Width and height count pixels. There is no implicit grid fitting. Exclude features belonging to neighboring wells.

```text
well_id	x	y	width	height
A01	0	0	96	80
A02	96	0	96	80
```

```sh
java -jar omicsmatic.jar nanowell measure --green green.png --red red.png \
  --wells regions.tsv --profile template --out first
```

## Understand the measurements

The default `template` profile uses the 11 numeric image-analysis settings from rows 32–42 of the [SmartChipApp workbook](https://github.com/shahcompbio/smartchipapp/blob/cb2fc7b54c427e0570e2b86a9d8b357d25ae7932/SmartChipApp.xlsx). The channel assignment, formula and treatment of ambiguities are implementation choices. R007 does not identify its workbook settings.

1. For each well and channel compute the minimum, maximum and range of raw intensity. Green requires a range of at least 1,024 and red at least 128. Below that gate the channel has no automatic detections and its threshold is `NA`. Otherwise the lower cutoff is the minimum plus the larger of half the range rounded up and a minimum difference (48 green, 24 red). Pixels equal to the cutoff pass.
2. Find eight-connected components separately in each channel. Record the count of components smaller than `--min-area` (150 pixels by default) as `below_area` and omit them from object measurements. The default `--max-area` is 1,500 pixels. Larger objects, clipped objects touching a region edge, or objects failing shape checks require review. The default `--max-aspect` is 1.5 for the longer bounding-box dimension divided by the shorter. The default `--min-extent` is 0.6 for component area divided by bounding-box area.
3. Combine overlapping opposite-channel objects into groups. Distinct groups with a pair of centroids less than `--min-distance` (20 pixels) apart are grouped for review. Grouping is transitive. A value of 0 disables proximity grouping while retaining pixel-overlap matching.
4. An isolated green component is labeled live. An isolated red component or a single overlapping pair is labeled dead. A group with one green component and one red component receives the `dual_positive` flag only if those components share a foreground pixel. A pair linked solely by centroid distance receives `nearby` and remains unresolved. Flagged shapes, proximity-only merges and groups with multiple objects of the same channel receive `other`. It counts unresolved groups whose cell counts remain unknown.
5. Any `other` group yields unresolved occupancy. Otherwise zero, one, two and more than two candidates give `empty`, `single`, `doublet` and `multiplet`. The well state is `none`, `live`, `dead`, `mixed` or `unresolved`. A fully dim or saturated well can look empty. Inspect range flags before accepting these labels.

For unsigned 8-bit images or independently established intensity cutoffs, choose `--profile absolute` and supply both raw thresholds. This bypasses the range gate. The shape, area and distance filters still apply and are measured in pixels. For example, to review an 8-bit test pair with inclusive cutoffs 180 and 110 run

```sh
java -jar omicsmatic.jar nanowell measure --green green8.png --red red8.png \
  --wells regions.tsv --profile absolute --green-threshold 180 \
  --red-threshold 110 --out absolute
```

## Review and revise

- `overlay.png` visualizes automatic calls. Green denotes live, red denotes dead, magenta marks coincident foreground in a dead-labeled pair and amber denotes unresolved groups. Unassigned pixels are displayed with per-well contrast scaling. Region borders are blue or cyan for reviewed wells. Outside all regions pixels are black.
- `objects.tsv` provides per-channel measurements, mean and peak raw intensities, bounding boxes and centroids in full-image pixel indices. Object and group identifiers are local to the well. One group can appear on several rows.
- `wells.tsv` preserves thresholds, flags, automatic counts and labels alongside the final calls. `summary.tsv` counts wells by final occupancy. `manifest.yaml` records hashes and parameters.

After inspecting both source images, `overlay.png` and `objects.tsv`, supply complete counts for any wells you want to revise. Each reviewed ID must occur once in the input regions. Use nonnegative integer counts. Retain a nonzero `other` if the image remains unresolved.

```text
well_id	live	dead	other
A02	1	0	0
```

```sh
java -jar omicsmatic.jar nanowell measure --green green.png --red red.png \
  --wells regions.tsv --profile template --review review.tsv --out reviewed
```

Use the same images, regions and settings for the review run. Corrections change only the final well calls, review markers and summary. Object measurements and automatic classifications stay available.

**Check `WARNINGS.md`.** Successful runs include a supervision notice. Restore missing files for exit 3 (`SKIP3`). For exit 2 (`FAIL2`), check grayscale encoding, dimensions, thresholds, area bounds, unique nonoverlapping regions and review IDs. If a well exceeds 4,096 area-qualified components, inspect the image for noise and reconsider the thresholds. Rerun in a fresh output directory. Failures and skips publish no partial measurements.

## Verify with synthetic images

Use standard-library Python 3 and a JDK supporting Java 17 source execution. In the chosen source directory place [R007 XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11631757/fullTextXML) as `r007.xml`, the [README](https://raw.githubusercontent.com/shahcompbio/smartchipapp/cb2fc7b54c427e0570e2b86a9d8b357d25ae7932/README.md) and [workbook](https://raw.githubusercontent.com/shahcompbio/smartchipapp/cb2fc7b54c427e0570e2b86a9d8b357d25ae7932/SmartChipApp.xlsx) as `up/README.md` and `up/SmartChipApp.xlsx`, and [ImageJ 1.54p](https://repo.maven.apache.org/maven2/net/imagej/ij/1.54p/ij-1.54p.jar) as `ij-1.54p.jar`. The verifier checks the SHA-256 digests before opening these inputs. It reads the image parameters as XML and requires no spreadsheet application.

```sh
python docs/literature/nanowell/verify.py --source /path/to/references \
  --java /path/to/jdk/bin/java --jar /path/to/omicsmatic.jar --out new-check.json
```

The check uses 12 synthetic wells. It compares 24 per-channel threshold decisions and 15 component areas, bounding boxes, centroids and intensities with independently computed cutoffs and ImageJ particle measurements. It tests known synthetic labels, two manual corrections, both profiles and missing, invalid and overlapping input cases. This establishes agreement on the tested measurements only. It does not validate biological cell state or reconstruct R007 data.
