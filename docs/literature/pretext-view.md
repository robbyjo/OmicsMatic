# PretextView display for P164

[P164](https://doi.org/10.1038/s41588-025-02367-z) reports visual review of a mouse contact map using [PretextView 0.2.5](https://github.com/sanger-tol/PretextView/releases/tag/0.2.5). This Java command covers the static color calculation after the data have been reduced to a matrix of display levels. It draws an image for review and exports the mapping from levels to colors. It takes no raw observations, sequence records or binary `.pretext` files. Map preparation, texture resampling, interactive curation and original study decisions are outside this command.

**Check the status before viewing results.** SKIP3 means an input file is absent. Restore the indicated file in a permitted environment or leave the display skipped. FAIL2 means the matrix, settings or output location failed validation. Verify the row order and symmetry, inspect the error and retry with a fresh output directory. Analysis failures within a new directory yield diagnostics only. Read `analysis-status.json` and any `WARNINGS.md`, including on success. A single visible color can indicate uninformative input or an overly narrow display range. With equal controls, contrast can arise from rounding alone.

## Draw a matrix

Save a complete symmetric UTF-8 table with literal tabs and no quoting as `levels.tsv` or `levels.tsv.gz`. A small synthetic example follows.

```text
bin	A	B	C	D
A	255	173	52	0
B	173	241	113	38
C	52	113	216	169
D	0	38	169	235
```

* Put `bin` in the upper-left corner. Use 1 to 4,096 unique, case-sensitive labels. Each label has 1 to 24 characters. Start with an ASCII letter, digit or underscore. Subsequent characters can also include dots and hyphens. Reserve `bin` and `NA`.
* Match the header order on every row. Give every cell a display level of 0 to 255 using one to three decimal digits. Both halves and the diagonal are required. Zero means a supplied zero level. Missing values, count matrices outside this range, unequal mirrored entries and extra rows fail.
* Use already scaled levels. The command performs no normalization or clipping of the inputs. Keep the same level scale, palette and controls across comparisons.

Replace the JAR name with the installed file.

```sh
java -jar omicsmatic.jar pretext-view render --input levels.tsv --out view
java -jar omicsmatic.jar pretext-view render --input levels.tsv --palette kindlmann --min 0.125 --mid 0.625 --max 0.875 --out contrast
```

Open `view.svg` for a labeled plot with an embedded image and a color legend. It shows up to 32 labels per axis, including the first and last. The top left is the first row and column. For exact pixel values, inspect `matrix.png` at its native size. Each cell becomes one RGB pixel. SVG viewers can resample the image when scaling it. `axes.tsv` gives the full set of zero-based pixel positions shared by both axes. `transfer.tsv` maps all 256 input levels to palette indices and RGB hex codes and gives their frequencies across the full square. Use a TSV reader that handles quoted fields. `manifest.yaml` records the input digest and settings.

## Color calculation

The [0.2.5 fragment shader](https://github.com/sanger-tol/PretextView/blob/1323a54a290e54eb39050c115f6d3dd91e5467a5/PretextView.cpp#L157-L163) uses a quadratic Bézier curve. Set `--min`, `--mid` and `--max` in nondecreasing order within [0, 1]. These three settings control the curve directly. The default values of 0, 0.5 and 1 give an identity curve. For a supplied level divided by 255, denoted by t, the curve value is

```text
(1 - t)^2 min + 2 t (1 - t) mid + t^2 max
```

The [final lookup](https://github.com/sanger-tol/PretextView/blob/1323a54a290e54eb39050c115f6d3dd91e5467a5/PretextView.cpp#L256-L258) uses the nearest integer after multiplying this value by 255. The Java calculation uses separate binary32 operations and rounds exact half ties upward. GPU implementations can handle ties and fused operations differently. The [initial settings](https://github.com/sanger-tol/PretextView/blob/1323a54a290e54eb39050c115f6d3dd91e5467a5/PretextView.cpp#L5554-L5607) select the first palette, Inferno, before user adjustments. Choose `inferno`, `black-body` or `kindlmann`. Each table comes from [ColorMapData.cpp](https://github.com/sanger-tol/PretextView/blob/1323a54a290e54eb39050c115f6d3dd91e5467a5/ColorMapData.cpp), with each float channel converted to the nearest 8-bit value and clamped to 0 through 255. For the MIT notice covering these palette data, run `java -jar omicsmatic.jar pretext-view --license`.

## Verify

Run the [independent verifier](pretext-view/verify.py) with Python 3.10 or newer and Pillow. The Windows check used Pillow 12.1.1. If installation is permitted and needed, install it in your private Python environment using `python -m pip install Pillow==12.1.1`. Otherwise skip the verifier. The renderer itself uses Java only.

```sh
python verify.py --source pinned-files --java /path/to/java --jar /path/to/omicsmatic.jar --out new-check.json
```

Use a folder with `PretextView.cpp` and `ColorMapData.cpp` at the linked commit. If absent locally, the verifier reads those two public files into memory from GitHub. It checks their SHA-256 digests before testing. No GUI or live reference dataset is required.

The eight synthetic comparisons cover 2,048 level lookups and 524,288 RGB pixels. Checks also cover axis order, the SVG image and legend, missing inputs and asymmetric cells. The binary32 comparison matched every lookup. Independent exact rational interpolation agreed everywhere except the deliberately flat curve with all three controls at 0.5. Of 256 levels, 29 yielded index 127 under binary32 and the remainder yielded 128. Exact arithmetic with upward ties gives 128 throughout. This case emits a warning. These checks establish the static calculation for supplied levels. They do not reproduce the study matrix or a GPU screenshot.
