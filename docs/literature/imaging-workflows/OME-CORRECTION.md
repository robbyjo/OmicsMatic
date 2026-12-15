# Multiplex gut slide correction

`ome-correction r046` runs the published PanGIAtlas fluorescence correction with pyometiff, OpenCV and tifffile. It reads seven single-plane intensity channels, subtracts autofluorescence from the first six, adds a T-cell marker maximum and writes a compressed, pyramidal OME BigTIFF. The authors’ notebook records a 7 × 87,840 × 36,480 acquisition. It also records its eight downsampled levels. [R046 analysis notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/1_image_processing1.ipynb) · [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) · [Released study images](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD1139)

```sh
java -jar omicsmatic.jar ome-correction r046 --input slide.ome.tif \
  --python /path/to/python --out corrected-slide
```

| Index | OME acquisition channel | Operation |
| ---: | --- | --- |
| 0 | DAPI | Subtract 1.5 × smoothed autofluorescence |
| 1 | Opal 570 | Subtract 0.5 × smoothed autofluorescence |
| 2 | Opal 690 | Subtract 1 × smoothed autofluorescence |
| 3 | Opal 480 | Subtract 0.25 × smoothed autofluorescence |
| 4 | Opal 620 | Subtract 0.25 × smoothed autofluorescence |
| 5 | Opal 520 | Subtract 0.25 × smoothed autofluorescence |
| 6 | Sample AF | Preserve the measured autofluorescence plane |
| 7 | T cell max project | Pixelwise maximum of corrected channels 1, 3, 4 and 5 |

Pyometiff reads the intensities, metadata dictionary and source OME-XML. The adapter verifies the channel sequence in the image’s OME-XML. OpenCV’s 3 × 3 box blur uses its default reflected border and the original integer dtype. For an input intensity `I`, the corrected value is `I - min(factor * blurred_AF, I)`, assigned back to the input unsigned integer dtype. Thus the subtraction stops at zero and fractional values truncate on assignment. Halving each dimension with integer division and successive OpenCV linear interpolation gives the pyramid. The writer uses zlib, centimetre resolution tags and the source physical pixel sizes in micrometres. [Released correction and rendering code](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/1_image_processing1.ipynb)

**Channel names in the output.** The authors pass a plural `Channels` dictionary to tifffile. In the tested writer this produces eight valid OME channel elements without names. The default `--channel-metadata published` reproduces that behavior, records an actionable warning and preserves the acquisition names in `channels.tsv`. Select `--channel-metadata named` to encode the same names and available colors in OME-XML. The two modes produce identical pixel intensities. The adapter reopens the output and checks every pixel plane before publishing `corrected.ome.tif`, `channels.tsv` and `summary.json`. [tifffile 2022.10.10](https://pypi.org/project/tifffile/2022.10.10/)

## Requirements and input errors

The numerical comparison used Python 3.10.22, pyometiff 0.0.13, OpenCV 4.8.1 (opencv-python-headless 4.8.1.78), tifffile 2022.10.10, NumPy 1.24.4, imagecodecs 2023.9.18 and lxml 4.9.4. The released notebook records Python 3.10.13 and leaves these package editions unspecified. Install the following in a Python 3.10 environment to repeat the tested setup. [pyometiff](https://github.com/filippocastelli/pyometiff) · [OpenCV package](https://pypi.org/project/opencv-python-headless/4.8.1.78/) · [tifffile](https://pypi.org/project/tifffile/2022.10.10/)

```sh
python -m pip install pyometiff==0.0.13 opencv-python-headless==4.8.1.78 \
  tifffile==2022.10.10 numpy==1.24.4 imagecodecs==2023.9.18 lxml==4.9.4
```

A missing interpreter, package or source image returns **SKIP3**. Install or restore the prerequisite named in `WARNINGS.md`, then retry with a new output directory. Malformed TIFFs, mismatched channels, an unsupported pixel type, a missing physical calibration or an impossible pyramid return **FAIL2**. Supply a primary CYX series with one acquisition time and one Z plane. As in the original reader, the command selects series zero. Companion overview, label and thumbnail series are excluded from the correction. Use `--sublevels 0` for a single full-resolution BigTIFF or up to eight sublevels whose dimensions remain positive. The original reader loads the supplied series into memory. For a large slide, prepare a measured region if only part of the image is required.

## Reproduce the comparisons

The independent comparator transcribes the active notebook cells and reads back both TIFF pyramids. It checks every pixel, every pyramid dimension and dtype, physical calibration, compression, photometric interpretation, resolutions and channel annotations. The generated control also has an independent thumbnail series. Pass `--check-errors` to exercise missing files and interpreters, invalid primary axes, wrong channel order, malformed files and a pyramid too deep for the supplied image. Omitting `--input` generates an odd-sized 16-bit unsigned control with edge and clipping cases. [Original-comparison program](../../../tools/literature/imaging_workflows/check_ome_correction.py)

```sh
python tools/literature/imaging_workflows/check_ome_correction.py \
  --jar /path/to/omicsmatic.jar --sublevels 5 --out numerical-check
```

To prepare the study region, download the file named in the notebook from accession S-BIAD1139. The extractor reads the requested full-resolution TIFF segments into its region array and verifies every selected intensity against a separate whole-plane decode for each of the seven channels. Allow memory for one original full-resolution plane during this preparation. The default rectangle starts at pixel (12,288, 12,288) and spans 2,048 × 2,048 pixels, including the authors’ displayed 13,000–14,000 interval. Treat the correction as a calculation on that supplied region. At its boundary, the blur uses the reflected pixels of the region. [Region preparation](../../../tools/literature/imaging_workflows/prepare_r046_region.py) · [Public study deposit](https://www.ebi.ac.uk/biostudies/bioimages/studies/S-BIAD1139)

```sh
python tools/literature/imaging_workflows/prepare_r046_region.py \
  --input source-slide.ome.tiff --out tissue-region
python tools/literature/imaging_workflows/check_ome_correction.py \
  --input tissue-region/r046-region.ome.tif --jar /path/to/omicsmatic.jar \
  --sublevels 8 --out tissue-check
```

## Results on the measured duodenal tissue

The downloaded slide was 3,986,639,907 bytes, SHA-256 `1c730089c5914e8f1774e863f1708af007c0a00e694353b66dfaa8bc554687f6`. Its primary series is a 7-channel uint8 acquisition, followed by a thumbnail, an overview and a label. The tested region retained all 29,360,128 measured primary-series intensities. At 0.4983437248734626 µm per pixel, the region spans about 1.021 mm on each side. The direct calculation and both output modes matched on all 44,739,072 output intensities, encompassing 72 channel planes and nine resolutions from 2,048 × 2,048 to 8 × 8. Every DAPI pixel changed after correction, and 641,658 positive DAPI values reached zero. [Aggregate results](R046-OME-VALIDATION.json)

The source notebook also computes tissue-region areas with `pracma::polyarea` after converting both coordinates of each vertex to micrometres, then applies `abs`. The separate `pracma polyarea` command retains both signed and absolute results. An original R 4.6.2 and CRAN pracma 2.4.4 check used all six printed polygons and their vertex order. One polygon had negative signed area. Both final Java packages matched the original signed and absolute areas exactly. The six absolute areas summed to 45,843.53 µm². The notebook does not specify a pracma release. [Authored quantification notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/2_cell_quantification_v2_all.ipynb) · [R comparison](../../../tools/literature/imaging_workflows/check_pracma_areas.R)
