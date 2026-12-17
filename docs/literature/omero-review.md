# OMERO.web channel review for R046

[Oliver et al., Nature](https://doi.org/10.1038/s41586-024-07571-1) list OMERO.web among the image analysis tools in [Code availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/). They give no OMERO.web version, rendering settings or separate operation for it. This native Java command supports one reproducible review step on prepared channels. It makes a local color composite and records exactly what was displayed. The study's gland annotation and segmentation involved other tools. The existing `ome-correction r046` workflow handles slide correction. Export individual quantitative planes before using this viewer.

## Inspect a region

Provide a UTF-8 tab-separated index. Number channels from one and z and t from zero. Relative paths start at the index directory. Each key must be unique. Use co-registered grayscale, unsigned 8-bit or 16-bit single-image PNGs or TIFFs of equal dimensions and depth. Preserve raw intensities on export.

```text
channel	z	t	path
1	0	0	nuclei.tif
2	0	0	marker.tif
3	0	0	other.tif
```

```sh
java -jar omicsmatic.jar omero-review render --input planes.tsv \
  --channels '1|0:4095$00FFFF,2|20:600$FF0080,-3|0:600$FFFF00' \
  --z 0 --t 0 --region 10,20,512,256 --out review
```

Use literal single quotes in PowerShell or Bash to keep the dollar sign and pipe. This example assumes 16-bit inputs. Pass the decoded OMERO.web `c` value with comma-separated `channel|start:end$RRGGBB` entries. A negative channel ID disables it. Only listed positive channels are loaded. Set integer limits within the pixel type and choose an end greater than the start. The region gives zero-based left and top, width and height. Omit it for the full plane. Choose at most 16,777,216 output pixels. Z and T default to zero.

* Compare `composite.png` with the active `channel-N.png` previews. These are 8-bit per component display images. Use the original planes for measurements.
* `channels.tsv` gives the selected planes, settings, bounds, raw region minimum, maximum, mean, inclusive counts at both window limits, source file SHA-256 and preview names.
* **Warnings and errors** appear on stderr and in `WARNINGS.md` for analysis runs. If a channel is entirely clipped or black, check its color and window and repeat in a fresh directory. For **SKIP3**, restore missing input or select available planes. For **FAIL2**, fix malformed settings, incompatible images or invalid coordinates. Check `analysis-status.json` before consuming results. Failed and skipped runs publish no previews.

The renderer uses a full unsigned domain, linear mapping, 0 to 255 display range, full opacity and no noise reduction. With slope 255 divided by the window width, it rounds the scaled sample minus the scaled lower limit, clipping at both limits. Each resulting intensity is multiplied by each color component divided by 255 and truncated. Channel contributions add with saturation at 255. This scope excludes acquisition, correction, segmentation, masks, LUTs, automatic window selection, compressed web previews and all server operations. The example settings are illustrative.

## Independent release checks

Download the raw bytes of these pinned sources into a separate writable directory, preserving basenames. [OMERO.web 5.33.4 views.py](https://raw.githubusercontent.com/ome/omero-web/deb1d5ed9dded9474deca991ac261c12006b640e/omeroweb/webgateway/views.py) supplies the channel parser. OMERO.renderer 5.6.5 supplies [Quantization_8_16_bit.java](https://raw.githubusercontent.com/ome/omero-renderer/7c2c8a90e951c0eaca2a89cb307c9e1905a45117/src/main/java/omeis/providers/re/quantum/Quantization_8_16_bit.java), [QuantumStrategy.java](https://raw.githubusercontent.com/ome/omero-renderer/7c2c8a90e951c0eaca2a89cb307c9e1905a45117/src/main/java/omeis/providers/re/quantum/QuantumStrategy.java) and [RenderHSBRegionTask.java](https://raw.githubusercontent.com/ome/omero-renderer/7c2c8a90e951c0eaca2a89cb307c9e1905a45117/src/main/java/omeis/providers/re/RenderHSBRegionTask.java). The [verifier](omero-review/verify.py) checks all four SHA-256 values before executing the original channel splitter and compiling the unmodified quantizer with a minimal fixed-settings test superclass. The last two files serve as algorithm references. NumPy independently computes opaque color composition. The verifier checks complete unsigned ramps in both depths, a selected region, all preview pixels, raw summaries and error handling. It uses synthetic images only.

Use Python 3.11+ with NumPy and Pillow and a JDK 17+ with adjacent `java` and `javac` executables. These verification dependencies are separate from the native command.

```sh
python -I -B -X utf8 docs/literature/omero-review/verify.py \
  --source /path/to/sources --java /path/to/jdk/bin/java \
  --jar /path/to/omicsmatic.jar --out new-report.json
```
