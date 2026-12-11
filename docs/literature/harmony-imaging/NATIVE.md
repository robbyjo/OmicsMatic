# Measuring fluorescence in segmented cell regions

Use `harmony-imaging measure` to calculate per-region fluorescence on aligned grayscale TIFF planes. Provide reviewed object labels or segment an explicitly thresholded channel. The command runs in Java and writes the exact retained segmentation alongside the measurements.

```sh
java -jar omicsmatic.jar harmony-imaging measure \
  --image marker.tif --labels nuclei.tif --spot-labels puncta.tif \
  --exclude-border true --out field-01

java -jar omicsmatic.jar harmony-imaging measure \
  --image alexa488.tiff --nuclear-image hoechst.tiff --nuclear-threshold 1000 \
  --spot-image alexa488.tiff --spot-threshold 2400 --min-area 80 --min-spot-area 3 \
  --out cell-painting-control
```

The numbers in the second command were used for the two public U2OS instrument controls below. Choose settings in the units of your own acquisition and inspect the resulting regions. A single threshold can join touching objects or fragment uneven staining. A reviewed label mask can preserve separate nuclei and delineate adapted regions such as adipocyte cytoplasm.

## Measurement definitions

- Supply single-band BlackIsZero TIFFs with registered, identical dimensions. Use `--image-plane`, `--region-plane` and `--spot-plane` for one-based page selection. A plane is one two-dimensional field. Label zero is background. Each distinct positive integer is one object, including separate pieces sharing an ID in an imported mask.
- For raw segmentation, pixels strictly above the supplied threshold are joined by edge or corner contact (eight neighbors). Components receive IDs in raster order. `--min-area` and `--min-spot-area` are pixel counts and default to one. Filtering tests area first, followed by optional border exclusion. `--exclude-border true` is the default and removes any region touching the image frame.
- `--background` is a finite constant subtracted from each signal pixel before calculating the sum, arithmetic mean and conventional median; the median averages the middle pair for an even number of pixels. The default is zero. Negative corrected values remain in the calculation. Nuclear and spot thresholds always use the original channel intensities. A pre-corrected image is appropriate when local illumination or plate-specific background correction is required.
- A qualifying spot must lie completely inside one retained region. Overlapping background, several regions, or a filtered region leaves the spot unassigned. One or more assigned spots makes a region positive. A region with zero assigned spots has an explicit zero. Omitting spot inputs produces `NA` for spot endpoints.
- `results/objects.tsv` records the original region ID, area in pixels, zero-based pixel centroids, intensity sum/mean/median and punctum measurements. `results/regions.tsv` contains horizontal runs for every retained pixel. The left coordinate is inclusive and the right coordinate exclusive.
- `results/field.tsv` gives object counts before and after filtering, spot assignment, positive numerator and fraction, and intensity means weighted by pixels or equally by region. These means can differ when regions have different areas. Empty populations retain counts and have undefined means represented by `NA`. Manifest hashes cover inputs and result files.

**Warnings and required action.** Read `WARNINGS.md` after each field. If no regions survive or some spots are unassigned, inspect the reported segmentation and check registration, thresholds and filters. Missing images return `SKIP3` with the required input path. Unreadable or misaligned planes, nonfinite signals and invalid labels return `FAIL2`. Correct the input and use a new output directory. A failed or skipped attempt publishes no measurements.

## Study scope

P113 (Harmony 4.8) used background-corrected fluorescence, rejected edge nuclei and calculated mean, summed and median intensities by nucleus. P046 classified nuclei with at least one detected Ki67 punctum as positive. Its proprietary “common threshold” and “relative spot intensity” settings cannot be entered as raw channel thresholds. P220 (Harmony 4.9) reported BODIPY intensity in adipocyte cytoplasm. For that measurement, supply cytoplasmic label masks, excluding nucleus and extracellular signal as appropriate. Exact original masks, illumination correction, object filters and acquisition-to-analysis sequences are required for historical replay. [P113, Nature Genetics](https://doi.org/10.1038/s41588-025-02404-x), [P046, Nature](https://doi.org/10.1038/s41586-026-10987-6), [P220, AJHG](https://doi.org/10.1016/j.ajhg.2025.08.013).

## Public U2OS checks

The Cell Painting PLUS comparison uses replicate 1, cycle 1, field 3, plane 1 for wells A01 and A02. Images are original 1080 × 1080 unsigned 16-bit Hoechst 33342 and Alexa 488 planes. The authors excluded A01 from downstream scoring. A02 is an included technical comparison. The positive-spot endpoint uses thresholded Alexa 488 and has no Ki67 interpretation. [Original image archive](https://zenodo.org/records/17414605), [original Harmony cell export](https://zenodo.org/records/18184315).

| Field | Native retained regions | Vendor filtered cells | Median native nuclear Alexa 488 mean | Median vendor nuclear Alexa 488 mean | Regions with assigned bright spots |
| --- | ---: | ---: | ---: | ---: | ---: |
| A01 | 106 | 392 | 1,027.72 | 1,148.895 | 3 of 106 |
| A02 | 118 | 449 | 1,143.98 | 1,376.23 | 7 of 118 |

These discrepancies quantify the effect of distinct segmentation and preprocessing. Vendor DNA measurements refer to the registered cycle-2 Hoechst channel. The comparison matches the well, field, plane, timepoint and Alexa 488 signal channel. Region IDs were never paired. The verification record includes the minimum, median and maximum of regional Alexa 488 sums, means and medians for both methods.

The independent BBBC039v1 field contains 110 manually annotated nuclei. After border removal, 87 were measured. An Otsu threshold of 395 in the same raw field produced 98 components before border removal and 83 afterwards. Whole-field foreground Dice against the manual annotation was 0.942865. Foreground overlap measures occupied pixels; it does not establish individual-nucleus correspondence. [Broad BBBC039v1](https://bbbc.broadinstitute.org/BBBC039), [authors’ mask decoder](https://gist.github.com/jccaicedo/15e811722fca51e3ae90e8b43057f075).

## Repeating the independent verification

Restore the named upstream input bytes using the generation-specific commands in `NATIVE-REFERENCES.json` (Broad field) and `ORIGINAL-REFERENCES.json` (Phenix fields and bounded three-well export). Use Python with NumPy, SciPy, scikit-image, tifffile and imagecodecs. Run from the project root with a new scratch directory and receipt.

```sh
python tools/literature/harmony-imaging/verify_native.py \
  --jar omicsmatic.jar --phenix-inputs restored-phenix --bbbc-inputs restored-broad \
  --work fresh-image-check --receipt checked-measurements.json
```

The verifier labels the raw channels with SciPy, calculates each statistic independently, checks every field-table cell and reconstructs every pixel from the Java region runs. It also supplies external nucleus and spot labels for A02 and checks all three output tables against the raw-channel run. `NATIVE-VALIDATION.json` identifies the exact packaged JAR and numerical environment. No source-study raw image replay was possible using the public data reviewed here.
