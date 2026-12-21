# Prepare an IMC image for pixel classification

[P040, van Krimpen et al., Nature (2026)](https://doi.org/10.1038/s41586-026-10954-1) used the Bodenmiller IMC segmentation pipeline to prepare human lymph-node images. `imc-prepare convert` starts with a single-region text export or a [selected MCD acquisition](mcd.md) and produces the raw image, two filtered channel stacks and a training crop. The [pipeline preprocessing guide](https://bodenmillergroup.github.io/ImcSegmentationPipeline/prepro.html) describes the separate measurement and ilastik channel selections.

**Scope.** This command is entirely offline. It does not train or run a classifier, produce probability maps or infer masks. The paper does not identify the exact preprocessing revision. The implementation targets [release v3.6](https://github.com/BodenmillerGroup/ImcSegmentationPipeline/tree/v3.6) for stack preparation and the authors' [first archived CellProfiler project](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/DataProcessing/CellProfiler/1_prepare_ilastik.cpproj) for image enlargement and cropping. The paper reports CellProfiler 4.2.5. The archived project records 4.2.4.

## Run

```sh
java -jar omicsmatic.jar imc-prepare convert --input roi.txt --panel panel.csv --out prepared
```

Use a UTF-8, tab-delimited IMC text export with the following first six column names in order. The example shows two measured channels. Additional channels are allowed.

```tsv
Start_push	End_push	Pushes_duration	X	Y	Z	DNA(Ir191Di)	CD3(Er170Di)
0	1	1	0	0	0	200.25	42
1	2	1	1	0	0	201	44
2	3	1	0	1	0	205	38
3	4	1	1	1	0	202	43
```

The reader indexes intensities by Y then X. Rows may be shuffled. Use each nonnegative integer coordinate exactly once in a complete rectangle beginning at zero. The push and Z columns are numeric metadata. Supply a single plane. A channel header ends with a parenthesized metal and mass, optionally followed by a suffix such as `Di`. The label is the preceding text. The reader rejects missing pixels, duplicate positions, nonfinite measurements and duplicate metal tags.

Use a comma-delimited panel with case-sensitive tag names. Extra columns are allowed. A 1 selects the tag independently for each stack. Each stack must contain at least one measured channel. The original header supplies the label.

```csv
Metal Tag,Target,full,ilastik
Ir191,DNA,1,1
Er170,CD3,1,0
```

## Choose the crop size

**The paper and archived project specify different units.** The methods report 50 × 50 µm training regions. The archived project requests 500 × 500 **pixels after 2× enlargement**. The default uses the archived pixel setting and warns about the difference. To request the physical size, specify both the desired length and the measured source pixel spacing. The following example assumes a 1 µm square source pixel, so the output crop spans 100 × 100 enlarged pixels.

```sh
java -jar omicsmatic.jar imc-prepare convert --input roi.txt --panel panel.csv \
  --pixel-um 1 --crop-um 50 --crop-at 40,60 --out physical
```

- `--crop-size N` explicitly sets the side length in enlarged pixels. `--crop-um N` instead uses the calibrated length and requires an integral number of enlarged pixels.
- `--crop-at X,Y` selects the zero-based upper-left corner on the enlarged grid. The plugin's convention clamps the origin to fit and returns the available extent on a short axis. Inspect `crop.tsv` for the actual result.
- Without explicit coordinates, the crop uses the [CropImage plugin](https://github.com/BodenmillerGroup/ImcPluginsCP/blob/a53bb7e1dea60b859d57677ea9a15281fa84d493/plugins/cropimage.py) filename seed. The default is the input basename without `.txt` or `.txt.gz`, followed by `_ilastik.tiff`. Use `--seed-name FILENAME` to supply the original CellProfiler filename metadata exactly. The seed is the low 32 bits of its UTF-8 MD5 digest. Legacy NumPy integer draws choose Y then X with the plugin's exclusive upper limit. The study's actual filenames and selected coordinates are unknown.

## Processing and products

1. `acquisition.ome.tiff` stores the float32 measurements in original channel order. OME metadata records labels, metal tags and optional XY calibration. `acquisition.csv` pairs each channel name with its label. MCD-specific schema and slide metadata are unavailable from the text export.
2. The two selected stacks are stably sorted by increasing isotope mass. For every selected channel, a pixel exceeding the largest of its eight original neighbours by **more than** 50 is replaced by that maximum. The unchanged neighbour values and whole-sample mirror boundaries follow the [upstream filter](https://github.com/BodenmillerGroup/ImcSegmentationPipeline/blob/v3.6/src/imcsegpipe/utils.py). The Java implementation shares the [steinbock](../../src/main/java/org/jlinalg/cli/SteinbockHotPixels.java) filter. Use `--hpf N` for another nonnegative threshold or `--hpf off` to bypass filtering.
3. `acquisition_full.tiff` and `acquisition_ilastik.tiff` contain unsigned 16-bit pages. Fractional parts are discarded. To avoid integer wraparound, selected filtered intensities below 0 or at least 65,536 fail validation. Matching CSV files list the ordered tags without headers. `channel-audit.tsv` records replacements, fractional samples and one-based page positions, with 0 indicating omission.
4. `acquisition_ilastik_s2.tiff` prepends the channel mean multiplied by 100, clipped to the 16-bit range. The enlarged stack uses bilinear interpolation at pixel centres, symmetric edges, float32 output and nearest-even rounding to uint16. `crop.tiff` contains the corresponding subset of all enlarged pages. `crop.tsv` records its origin, extent, optional physical calibration and seed.
5. Inspect the crop before any annotation. For work on existing masks or a separate CellProfiler installation, see the [CellProfiler workflow](cellprofiler/WORKFLOW.md).

**SKIP3** means a required input is unavailable. Restore the named file. **FAIL2** indicates a data or option error. Read the console and `WARNINGS.md`. Check the rectangular grid, panel identity, selected intensity range, units and available Java heap. Retry with a new directory. Failed or skipped runs publish no partial TIFFs.

## Independent checks

Place the files listed in [the verifier's PINS dictionary](imc-prepare/verify.py) under one reference directory using the exact filenames, URLs and SHA-256 values shown. The verifier is offline. It checks every digest before loading reference functions.

```sh
python docs/literature/imc-prepare/verify.py --source references --java /path/to/java --jar omicsmatic.jar --out comparison.json
```

The verifier uses readimc 0.9.2 directly from the pinned wheel, pandas 2.3.3, NumPy 2.4.4, SciPy 1.17.1, scikit-image 0.26.0, tifffile 2026.3.3 and h5py 3.15.1. It reads the archived pipeline settings, generates a synthetic five-channel field and compares the Java output with the original TXT reader, channel sorting, filtering, stack creation and crop functions. The mean and enlargement follow the archived expressions and [CellProfiler resize settings](https://github.com/CellProfiler/CellProfiler/blob/v4.2.4/cellprofiler/modules/resize.py) using scikit-image. The checks include reversed input coordinates, a hot corner, a difference exactly at the threshold and a saturated mean.

All 3,079,828 samples across six comparisons matched, including the raw image, both selected stacks, the enlarged image and both crop modes. Invalid and missing text exports were checked separately. No study image, full CellProfiler session or trained model was run.
