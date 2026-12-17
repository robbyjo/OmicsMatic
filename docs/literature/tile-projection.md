# Stitching microscopy tiles and projecting Z stacks

[R021, To et al., Nature (2024)](https://doi.org/10.1038/s41586-024-08189-z) used PerkinElmer Acapella scripts to stitch image fields and produce one maximum intensity projection per channel and imaging cycle. The [microscopy and image decoding methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) describe 0.097 µm lateral sampling, 1 µm Z steps, an anchor and six barcode cycles. The five named channels are DAPI, Atto 425, Alexa Fluor 488, Cy3 and Cy5. Registration between cycles was a separate step.

`tile-projection stitch` is a native Java implementation for fields with known positions. It accepts one slide or region at a time. The article does not establish the overlap blend, projection order, tile dimensions, per-cycle channel inventory or rounding policy used in the vendor scripts. Set these choices from the acquisition records. The command does not estimate tile alignment from intensities or register cycles.

## Run

```sh
java -jar omicsmatic.jar tile-projection stitch --input tiles.tsv --spacing-um 0.097,0.097,1 --expected design.tsv --overlap max --order stitch-first --out projected
```

Use the measured X and Y pixel sizes and Z step in micrometres. No external image package or licence is required to run the Java command.

### Tile manifest

Supply a tab-separated file. Each row in this example identifies a single-channel TIFF stack in Z order. The example is illustrative.

```tsv
cycle	channel	tile	x_um	y_um	path
anchor	DAPI	left	-2.3	4.2	images/anchor-left.tif
anchor	DAPI	right	-1.524	4.2	images/anchor-right.tif
cycle1	Cy5	left	-2.3	4.2	images/cycle1-left.tif
cycle1	Cy5	right	-1.524	4.2	images/cycle1-right.tif
```

* The origin of a tile is the centre of its top-left pixel. X increases rightwards and Y downwards. Convert stage coordinates to this convention first. Negative positions are allowed. The example origins differ by eight X pixels.
* All acquisitions share the same tile IDs, positions and per-tile widths and heights. Different tiles may have different sizes. The command references all positions to the minimum X and Y. Differences must be integral pixel multiples within 0.000001 pixel. `--snap true` explicitly permits nearest-pixel placement, with halfway cases rounded up. Review the reported physical shifts.
* Use lossless, single-channel, top-left, BlackIsZero TIFFs with unsigned 8-bit or 16-bit samples. Supply one page per Z plane. Separate time points and channels before input. Java ImageIO must support the input TIFF. The bit depth must be uniform within a cycle/channel.
* For separate plane files, add a `z` column and one row per plane. Z numbers start at 1 and must be consecutive. In this mode every TIFF must contain exactly one page. Use distinct paths, absolute or relative to the manifest. Do not mix the two input modes.
* Identifiers start with an ASCII letter or digit. They may contain letters, numbers, spaces, underscores, periods, plus and minus signs up to 96 characters.

### Expected acquisition inventory

```tsv
cycle	channel	depth	tiles
anchor	DAPI	3	2
cycle1	Cy5	3	2
```

Include every expected cycle/channel pair once. `depth` is the expected number of Z planes in each stack, and `tiles` is the number of fields for that acquisition. The inventory allows a different channel set or depth in the anchor and later cycles. It detects missing entire groups and missing terminal planes. If `--expected` is omitted, the command infers all combinations of observed cycles and channels, the maximum observed depth and the union of tile IDs. **An inferred inventory cannot detect an entire axis member or final Z plane missing everywhere.** The command warns when relying on inference.

## How overlaps and missing data are handled

* `--overlap max` selects the largest unsigned sample in the overlap. This is the default. Tile maxima and Z maxima commute.
* `--overlap mean` averages all contributing samples, including real zeroes. Halfway values round up. With the default `--order stitch-first`, the tool averages overlapping tiles at each Z and then takes the maximum across Z. With `--order project-first`, it first takes each tile's Z maximum and then averages overlaps. For instance, two overlapping tiles with Z profiles [100, 0] and [0, 100] give 50 and 100 respectively.
* Gaps inside the bounding rectangle fail by default. `--allow-gaps true` permits a deliberate nonrectangular footprint. Uncovered pixels are written as zero. **Mask zero-coverage pixels using the coverage image before quantitative analysis.** This flag leaves all tile, channel and plane inventory checks in force.

The command processes horizontal bands and never constructs an entire stitched Z volume. The height of each band depends on the available Java heap. The TIFF decoder can need additional memory for compressed data. The output uses uncompressed TIFF and automatically switches to BigTIFF when required by file size.

## Inspect results

| File | What to check |
| --- | --- |
| `projections.tsv` | One row per cycle/channel with OME-TIFF filename, dimensions, depth, pixel size, Z step, origin and blend settings |
| `projection-0001.ome.tif` and subsequent files | Maximum intensity image with input bit depth, XY calibration, origin, cycle and channel |
| `coverage.ome.tif` | Unsigned 16-bit count of overlapping tile footprints, common across all projections |
| `layout.tsv` | Input positions, pixel offsets, dimensions and placement shifts in µm |
| `sources.tsv` | Input page mapping and source file SHA-256 values |
| `manifest.yaml`, `analysis-status.json` | Provenance, coverage summary and run status |

**SKIP3** means a required file was unavailable. Restore the manifest, expected inventory or named TIFF and retry. **FAIL2** means a data, geometry, option or writing check failed. Review the console and `WARNINGS.md`, reconcile acquisition records and check output disk space. Choose a new output directory. Failed or skipped runs publish no partial projections.

## Independent reconstruction

```sh
python docs/literature/tile-projection/verify.py --source scratch --java /path/to/java --jar omicsmatic.jar --out comparison.json
```

The verifier uses NumPy 2.4.4 and tifffile 2026.3.3 in the tested environment. It generates 192 synthetic TIFF files locally. No study images or vendor software are needed. A separate full-volume calculation places each tile into a NumPy array, with a distinct Boolean coverage mask, and reconstructs the expected results. tifffile reads every output and verifies sample type, values, OME calibration and channel mapping. Tests cover little- and big-endian samples, Deflate and uncompressed storage, shuffled plane rows, both blend orders, a seven-cycle by five-channel synthetic grid, and a larger image spanning multiple processing bands with a 128 MiB Java heap.

| Check | Projections | Compared pixels |
| --- | ---: | ---: |
| Seven cycles and five channels | 35 | 11,025 |
| Mean blend, stitch first | 3 | 945 |
| Mean blend, project first | 3 | 945 |
| Banded image | 1 | 1,257,593 |
| Explicit gaps | 1 | 175 |

All 1,270,683 intensity pixels and the coverage maps matched. Negative controls covered missing TIFFs, malformed tables, missing depth planes and disallowed gaps. The JSON records the tested JAR digest, output pixel hashes and a digest of the synthetic TIFF inventory. [R021 article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578895.1/PMC11578895.1.xml) SHA-256 was `ce23a68b80e4078c97f54e018b7bc9aa71cbc28b4ed5ce84cefc303faaf9ba0a`.

**Validation boundary.** The independent comparisons test the stated Java operations. No Acapella script or original study dataset was run. Vendor-specific equivalence and downstream results remain unverified.
