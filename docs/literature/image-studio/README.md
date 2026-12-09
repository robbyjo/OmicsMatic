# Image Studio band measurements

Use `image-studio measure` to quantify specified regions in grayscale TIFFs. Use `image-studio normalize` when the band signals have already been exported. Both commands run in the packaged Java CLI. Each accepts a new output directory and writes `bands.tsv`, `analysis-status.json` and `manifest.yaml`. The manifest records input and output checksums.

## Measure images

```text
java -jar omicsmatic-0.4.1.jar image-studio measure --channels channels.tsv --regions regions.tsv --background user --normalization-channel 700 --out run1
```

Supply tab-separated input tables. A channels table describes one registered acquisition. Specify the one-based TIFF page number and pixel encoding. Relative paths are resolved beside the table that contains them.

```tsv
channel	path	page	encoding
700	loading.tif	1	binary16
800	target.tif	1	binary16
```

- `binary16` reads IEEE half-precision fluorescence or luminescence intensity from uncompressed grayscale TIFFs with floating-point sample format and 16 bits per sample. Strip and tile layouts are supported.
- `binary16-bits` decodes the same bit patterns from an unsigned 16-bit TIFF. Use this option only when the source documents that representation.
- `linear` uses the numerical grayscale samples directly. Use it for a quantitative linear export or a documented intensity transformation. Measurements of presentation panels have display-intensity units. Recovering instrument intensity requires a quantitative acquisition or export. LI-COR also describes integer Epi and Trans acquisitions and version-specific import and inversion behavior. [LI-COR image formats](https://www.licorbio.com/support/contents/software/image-studio/images.html)

For rectangles, supply a zero-based upper-left origin and positive width and height in pixels. A rectangle covers `x` through `x + width - 1` and `y` through `y + height - 1`. A background row can use any nonempty lane and band name.

```tsv
lane	band	channel	role	x	y	width	height
1	loading	700	band	40	20	12	5
1	target	800	band	40	60	12	5
background	control	700	background	10	20	6	6
background	control	800	background	10	60	6	6
```

For irregular shapes, a region table can instead use the columns `lane`, `band`, `channel`, `role`, `mask` and `label`. Each positive integer label selects all matching pixels in a same-size grayscale label TIFF. The optional `mask_page` column defaults to 1. Use a separate label plane when overlapping shapes require distinct memberships.

The output preserves region order and lists area in pixels, total, minimum, maximum and mean intensity, background intensity per pixel and corrected signal. User-defined background is the average of the individual background-shape means within that channel. Corrected signal equals total minus area times background, including negative results. Background shapes contribute to that calculation and are omitted from the band rows. [LI-COR background calculations](https://www.licorbio.com/support/contents/software/image-studio/analysis/gel-and-blot-background.html)

For local rectangular backgrounds, select `--background average` or `median`, optionally with `--border-width 1..5` and `--border-sides all|top-bottom|left-right`. The default is a three-pixel border on all sides. Directional borders span the width or height of the rectangle. The all-sides border includes the corners of the enlarged rectangle. Place regions so the full border remains within the image and avoids neighboring bands. With `--background none` the CLI reports raw total and writes NaN for background and signal. Omit `--normalization-channel` when normalization is unnecessary.

## Measure a saved acquisition

```text
java -jar omicsmatic-0.4.1.jar image-studio acquisition --directory saved-acquisition --out measured
```

This operation reads saved rectangular Shapes and channel metadata and independently recalculates measurements from the original image. It writes `bands.tsv` and reusable `channels.tsv` and `regions.tsv` inputs. Average, Median and None are supported for saved rectangular Shapes. The TIFF tags identify native IEEE binary16 planes. For ambiguous integer storage, declare `--encoding linear` or `--encoding binary16-bits` after checking the acquisition records. For transformed shapes, proprietary background settings or Western lane projects, use an explicit region table or normalize the vendor's exported signals. The paper and vendor validation records identify which operations were checked on original data.

## Normalize existing band signals

```text
java -jar omicsmatic-0.4.1.jar image-studio normalize --bands western-bands.tsv --normalization-channel 700 --out normalized
```

Use tab-separated Western Bands exports containing `Image Name`, `Lane Name`, `Name`, `Channel` and `Signal`. A compact table may use `lane`, `band`, `channel` and `signal`, with an optional `image` column. Include all relevant sample lanes from an image. A subset can change its normalization maximum.

Within each image, the CLI finds the largest finite reference-channel signal among lanes with exactly one reference band. A lane's normalization factor is its single reference signal divided by that maximum. Each band in that lane has normalized signal equal to signal divided by the factor. Lanes with zero or multiple reference bands have undefined factors. Zero denominators and undefined measurements are written as NaN, and `WARNINGS.md` identifies the recovery action. [LI-COR normalization reference](https://www.licorbio.com/support/contents/software/image-studio/reference.html)

## Warnings and recovery

**Exit 3** skips an analysis when an input or required upstream operation is unavailable. Restore the named TIFF or table. For proprietary Lane background, run the source application and pass its exported signals to `image-studio normalize`. For an unsupported binary16 compression or layout, export an uncompressed quantitative TIFF and rerun in a new directory.

**Exit 2** indicates inconsistent coordinates, encoding, masks, options or file content. Inspect `WARNINGS.md`, check the source units, selected TIFF page and dimensions, then retry. A nonfinite pixel in a selected shape or border aborts measurement. Instrument acquisition, automatic band finding, contrast adjustments and the proprietary lane-minimum selection remain upstream steps. The paper guide identifies the public inputs and paper-specific validation scope. [Paper evidence](PAPERS.md) · [Build checks](BUILD.json)
