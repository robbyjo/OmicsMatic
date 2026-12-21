# Read imaging mass cytometry files in Java

**Use an existing MCD file.** The `imc-prepare` commands run offline and require no vendor libraries. They cannot control a Hyperion instrument, reproduce its calibration or verify a CyTOF software acquisition. Skip acquisition unless the necessary hardware and software are available.

## Choose a region and export the image

Use a new output directory for each command. Start with the inventory. Use the number in `acquisition_id` to select a region. The slide ID, ROI ID and row number can all differ from that number.

```sh
java -jar omicsmatic.jar imc-prepare list --input RUN.mcd --out inventory
java -jar omicsmatic.jar imc-prepare export --input RUN.mcd --acquisition 1 --out raw
```

* `inventory/acquisitions.tsv` reports IDs, width, height, measurement count, recorded X and Y shot distances, and byte offsets. The end offset is exclusive. `inventory/channels.tsv` pairs the one-based image page with the metal tag and original label. Listing checks metadata only.
* `raw/acquisition.ome.tiff` contains the original float32 measurements in channel, Y, X order. `raw/acquisition.csv` gives names and labels. The reader assigns measurements by X and Y, excludes the coordinate channels and keeps the measurement order from the schema. No intensity rounding, filtering or segmentation occurs during export.
* For calibrated output, confirm the square pixel size in micrometres and pass `--pixel-um`. Without it the image carries no physical scale. Unequal reported shot distances preclude a single scale. Omit both physical size options in that case.

## Prepare panel stacks and a crop

For the [Bodenmiller Group example](https://github.com/BodenmillerGroup/TestData/releases/tag/v1.0.7), use `20210305_NE_mockData1.mcd` from the raw archive as `RUN.mcd`. Save these illustrative flags as `panel.csv`. Choose your own flags for other experiments using the exact metal tags from the inventory.

```csv
Metal Tag,full,ilastik
Yb172,1,0
Eu153,1,0
Sm147,1,1
Pr141,1,1
Ag107,0,1
```

```sh
java -jar omicsmatic.jar imc-prepare convert --input RUN.mcd --acquisition 1 --panel panel.csv --pixel-um 1 --crop-size 20 --crop-at 2,3 --out prepared
```

The [preparation workflow](imc-prepare.md) saves the raw image before applying the hot-pixel filter, selecting and ordering channels, and building the 2× training image. The example takes a 20 × 20 pixel crop at X = 2, Y = 3 on that enlarged grid. For random placement the default seed name includes the slide and acquisition IDs. Specify `--seed-name` to reproduce a known source filename. Review `channel-audit.tsv` and `crop.tsv` before training a classifier.

## Warnings and recovery

* **SKIP3** means an input is unavailable. Supply a readable local file and retry with a new output directory. Missing verification software affects only the comparison scripts.
* **FAIL2** means the input or options failed validation. Read `WARNINGS.md` and `analysis-status.json`. Check acquisition ID, channel layout, image size and original file integrity. For a valid unsupported container, use the [text export workflow](imc-prepare.md) if a complete rectangular text export is available. Text intensities can have lower precision.
* The reader supports the Fluidigm MCD 2.0 schema with a final UTF-16LE XML document in the last 16 MiB. It requires disjoint data spans, float32 records beginning with X, Y, Z, labeled isotope channels such as `Pr(141)`, and one finite record per coordinate on a complete rectangular grid. It rejects truncated schemas, ambiguous records, duplicate coordinates and nonfinite signals. It does not recover broken acquisitions or extract optical images.

## What the comparisons establish

[Van Krimpen et al., Nature (2026)](https://doi.org/10.1038/s41586-026-10954-1) used CyTOF 7.1 for acquisition. Their [public IMC deposit](https://zenodo.org/records/20038486) provides processed objects. We could check [Supplementary Table 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC13645638.1/41586_2026_10954_MOESM1_ESM.pdf) against the [published downstream measurements](p040-spatial/P040-FIGS1-MARKER-SNR.tsv). In isotope mass order, 33 of 40 labels agree exactly. The [channel table](../../tools/literature/mcd/panel.tsv) preserves both spellings for all seven differences. The study's region files and original panel selection flags were unavailable. The channel table records names only.

The independent [Bodenmiller Group TestData v1.0.7](https://github.com/BodenmillerGroup/TestData/releases/tag/v1.0.7) mock runs ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) provide five MCD files, 15 paired text exports and 15 OME images. The checker compares every float32 value to readimc 0.9.2 and the paired OME image, checks the three-decimal text within 0.00051, and independently computes the panel stacks, training image and crop in NumPy. It also checks IDs, offsets, channel labels and scale.

To repeat the checks, save the two archives and `P040-cohort.pdf` from [the pinned sources](../../tools/literature/mcd/pins.json) under `refs` with their listed filenames. The archives are plain tar files despite the suffix. With Python 3.12, use readimc 0.9.2, imageio 2.37.0, NumPy 2.3.5, tifffile 2025.6.11 and pdfplumber 0.11.9. From the repository root run

```sh
python tools/literature/mcd/compare.py --refs refs --java java --jar omicsmatic.jar --out images.json
python tools/literature/mcd/study.py --refs refs --out markers.json
```
