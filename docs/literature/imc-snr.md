# Signal and noise in multiplexed images

Use `imc-prepare snr` to check the separation between bright and dim pixels in a single image channel. The command operates offline in Java. For a segmented image it also reports the same split within each labeled object.

**Check the status columns before interpreting a ratio.** If the dim pixels are all zero the ratio is infinite. If either group is empty there is no ratio. Neither result proves that a marker stains well. Review the raw images, mask alignment and background processing before using these results.

## Run the command

```sh
java -jar omicsmatic-0.4.1.jar imc-prepare snr --input planes.tsv --out image-qc
```

Use one row per image and marker. Save the following as a UTF-8 tab-separated file. Pages start at 1. File paths are relative to the table or absolute.

```text
image_id	marker	image	page	mask	mask_page
field1	CD141	field1.tif	1	labels.tif	1
field1	CD11c	field1.tif	2	labels.tif	1
```

- Omit both mask columns for whole-image analysis alone. Keep a single mask path and page per image. The dimensions must agree within an image. Confirm registration yourself because matching dimensions alone cannot establish alignment.
- Supply grayscale BlackIsZero TIFF pages with finite nonnegative intensities. Values are read in stored units. There is no scaling, transformation, compensation, noise filtering or channel selection. In particular, intensity summaries from different storage scales are not directly comparable.
- Use integer mask labels from 0 through 2,147,483,647. Label zero contributes to the full-plane calculation only. Every positive ID denotes one object even if disconnected. No size filter is applied.
- Use a new output directory. **SKIP3** means a required local file is missing. Restore the named file. **FAIL2** means the input or settings require correction. Inspect the console and `WARNINGS.md`, correct the cause and retry with a new output path. A late input error discards the partial measurements. Warnings about undefined measurements retain the affected rows and set the analysis status to `completed-with-warnings`.

## What the tables mean

`planes.tsv` gives the threshold, total pixel count, counts and arithmetic means above and at or below the cutoff, the ratio of the two means and its status. Each channel of each image has its own cutoff. With masks, `cells.tsv.gz` applies **the same cutoff** to each positive label and includes `cell_id`. This is a within-object sensitivity analysis. It never fits separate thresholds per cell.

| Status | Interpretation | Action |
|---|---|---|
| OK | Both groups are present and the noise mean is positive | Inspect the pixel counts alongside the ratio |
| CONSTANT | The plane has one intensity. Both split counts are zero | Inspect the acquisition and channel mapping |
| NO_SIGNAL or NO_NOISE | One group is empty | Inspect label placement and object size |
| ZERO_NOISE | Positive signal divided by a zero mean gives Inf | Check for clipping or background subtraction |

`markers.tsv` averages the plane ratios with equal image weights and reports the base-2 logarithm **after** averaging. It does the same for foreground intensity. NaN propagates through the primary mean. An infinite ratio gives an infinite mean when no NaN is present. The separate `finite_mean_snr` uses only finite ratios and is NaN when none are available. Always report its denominator `finite` alongside `images`. It describes a different subset.

## Reference method and study boundary

The image calculation follows [Windhager and colleagues, section 7.3](https://bodenmillergroup.github.io/IMCDataAnalysis/image-and-cell-level-quality-control.html) and the [versioned workflow](https://github.com/BodenmillerGroup/IMCDataAnalysis/blob/89bfb3f0f2d5732334bb26a8aa32847bbc67ff81/06-quality_control.Rmd#L137-L170). It uses the observed range and 65,536 right-closed bins with the R histogram tolerance. The [EBImage 4.52.0 function](https://github.com/bioc/EBImage/blob/6f9e0ab7863da69645a0c341a7a1e4aba631132b/R/otsu.R#L8-L28) includes the current bin in both weighted means. Ties use the midpoint of the outermost maximizing bin centers. Java uses compensated sums. It handles constant planes explicitly and rescales extreme grids for numerical stability. Near-ties on other data can be sensitive to rounding.

[P040](https://doi.org/10.1038/s41586-026-10954-1) describes pixel thresholding and a two-component mixture. The [processing code](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/DataProcessing/R/01_Processing_and_QC.Rmd#L336-L357) and [figure script](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/FigureS1.Rmd#L23-L42) calculate the mixture on transformed **cell** measurements. The precise historical pixel settings and within-cell aggregation are unknown. Do not use these pixel ratios as a reproduction of that figure. Instrument acquisition, segmentation and classification remain separate steps.

## Reading the P040 results

Across the 14,080 planes the full-image split yields 8,722 finite ratios and 5,358 zero noise means. Only CD3, DNAI, DNAII and CSK-III have finite ratios in all 352 fields. The following denominators show why the finite-only means cannot be compared without checking coverage.

| Marker | Fields with finite SNR | Fields with zero noise mean |
|---|---:|---:|
| CD68 | 347 | 5 |
| CD11c | 188 | 164 |
| FoxP3 | 3 | 349 |
| PD-L1 | 1 | 351 |
| CTLA-4 | 1 | 351 |
| BCL6 | 0 | 352 |
| GATA3 | 0 | 352 |

The masks contain 870,277 labels across fields. Of the 34,811,080 within-label measurements, 15,739,160 have a finite ratio, 12,582,508 have a zero noise mean, 6,488,840 have no signal pixels and 572 have no noise pixels.

These counts describe the released intensities under this threshold rule. They do not establish a marker's biological abundance or the quality of an antibody.

## Verify the public deposit

The [Zenodo files](https://doi.org/10.5281/zenodo.20038486) contain 352 paired fields and 40 channels. Use the [original file sizes and SHA-256 hashes](p040-spatial/STUDY-REFERENCES.json). Only the two unmodified `*_spe.rds` image and mask releases are accepted by the conversion script. The source-specific converter preserves all double values in float64 TIFFs and all labels in unsigned 16-bit TIFFs. It checks the order and dimensions, including the short field. Allow at least 35 GiB of free space for validation.

Java use alone requires none of the following validation dependencies. For a full comparison use Python 3.12 with NumPy 2.3.5, tifffile 2025.6.11 and pandas 3.0.1, base R 4.6.1, and two separately built copies of the executable. Use the [original R source](https://raw.githubusercontent.com/bioc/EBImage/6f9e0ab7863da69645a0c341a7a1e4aba631132b/R/otsu.R) as `otsu.R`. Verify its SHA-256 before running the reference script. If the files or dependencies are missing, skip the independent comparison until they are available.

```sh
python -c "import hashlib,pathlib,sys;sys.exit(hashlib.sha256(pathlib.Path('otsu.R').read_bytes()).hexdigest() != '049485512861c638ef9a81363d07514292b456536453f4a508f6eae2a7a9ac44')" || exit 1
python tools/literature/imc_snr/prepare.py --images images_spe.rds --masks masks_spe.rds --out planes
Rscript --vanilla tools/literature/imc_snr/reference.R images_spe.rds masks_spe.rds otsu.R R.tsv
java -Xmx3g -jar first.jar imc-prepare snr --input planes/planes.tsv --out first
java -Xmx3g -jar second.jar imc-prepare snr --input planes/planes.tsv --out second
python tools/literature/imc_snr/verify.py --images images_spe.rds --masks masks_spe.rds --otsu otsu.R --reference R.tsv --java first --other second --out checks.json
```

The R control reads the original doubles directly. It runs the EBImage numerical function with a plain grayscale matrix and local bindings for object validation, grayscale mode, casting and frame count. This checks the upstream numerical calculation independently of the Java TIFF path. It does not test an installed EBImage package. Ranges may be split with inclusive one-based field indices after the R output path and supplied to `--reference` in order. NumPy independently groups the original pixels by mask ID using the R threshold. The verifier checks IDs, counts, statuses and measurements, with a relative tolerance of 2 × 10⁻¹² for rounding and exact agreement on nonfinite kinds.

See the [recorded results and limitations](imc-snr/RESULTS.json) and the [separate cell-mixture controls](p040-spatial/P040-FIGS1-MARKER-SNR.tsv).
