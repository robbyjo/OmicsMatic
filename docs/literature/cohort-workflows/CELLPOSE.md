# Cellpose on human tissue and annotated nuclei

Use `cellpose segment-original` with a local CPU installation to segment **one prepared 2D image**. The Java operations `cellpose compare` and `cellpose expand-labels` work directly on label images. A matching prediction from upstream verifies the adapter. Agreement with an independent annotation or a deposited mask answers a separate question.

**Warnings and recovery**

- **Skipped, exit 3.** When Python is missing or the version differs, install a compatible environment where permitted, then supply its executable with `--python` and pin both `--expected-major` and `--expected-version`. For 2.2.3 choose `--net-avg false` or `true` explicitly. If installation is prohibited, leave the analysis skipped. The worker runs offline.
- **Failed, exit 2.** A checkpoint SHA-256 mismatch requires restoring the intended model. Check the image plane, units and channel codes before retrying with a fresh output directory. The missing executable, version conflict, ambiguous averaging and wrong digest tests all left no mask. Read `analysis-status.json` and the diagnostic before using output.
- **Check empty or questionable boundaries.** Expansion of an empty mask returns an empty mask and a warning. Verify the selected plane. QuPath reported invalid intermediate Voronoi polygons and its optional OpenSlide reader lacked `libtiff.so.5`. The standard TIFF controls succeeded. Inspect exported geometry before interpreting per-cell areas. For slides requiring OpenSlide, restore compatible reader dependencies first.
- **Historical execution remains unverified in all seven papers.** The verified operations below cover specific measurements. Exact historical replay requires the original images, matched masks, calibration, preprocessing, model files, inference settings and any study-specific plugin or service.

## What the papers support

### [R021 · human skeletal atlas](https://doi.org/10.1038/s41586-024-08189-z)

The authors used Cellpose 3.0 on in situ sequencing images with an expected diameter of 70 pixels, followed by 10 pixels of expansion. We selected two nonoverlapping 1,024 × 1,024 fields per section (joint, knee, leg and shoulder) using coarse DAPI intensity alone. The [released atlas](https://developmental.cellatlas.io/skeleton-development) supplied **1,229 instance labels** across the eight fields. The exact checkpoint and the expansion stage of the deposited masks remain uncertain.

| Checkpoint | Objects | AP before expansion | AP after 10 pixels |
| --- | ---: | ---: | ---: |
| cyto2 | 1,041 | 0.311 | 0.688 |
| cyto3 | 1,115 | 0.167 | 0.610 |
| nuclei | 727 | 0.054 | 0.369 |

The table pools one-to-one matches at IoU ≥ 0.75 using Cellpose AP = TP / (TP + FP + FN). For cyto2, matches increased from 539 to 925. All three models differed from deposited labels. The adapter reproduced all 24 upstream segmentations. Native expansion matched scikit-image at all 25,165,824 pixels. The 96 threshold rows covered raw and expanded masks at 0.50 and 0.75 against the release, cross-checked with SciPy and upstream Cellpose. A separate read of released total counts found 273,608 cells above four, 4,965 at four and 2,165 below four across four tables. It does not establish how decoded molecules were assigned.

### [R008 · lung tumor microscopy](https://doi.org/10.1038/s41588-025-02351-7)

The paper describes nuclear segmentation of DAPI2 with QuPath 0.4.2 and Cellpose 2.0, followed by 4 µm expansion at scale constraint 1.5. The released [code and tables](https://doi.org/10.6084/m9.figshare.29944619.v1) begin downstream. All 2,160 Figure 2c/d proportions matched the [source workbook](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-025-02351-7/MediaObjects/41588_2025_2351_MOESM6_ESM.xlsx) exactly. This checks table consistency only.

We used a related [earlier UQ CODEX release](https://doi.org/10.5281/zenodo.10258578) as a human tissue control. The central 1,024 × 1,024 DAPI2 crop of region 006 was independently reread from Zenodo. The TIFF lacked a physical unit. We assumed 2.649006 pixels per µm for sensitivity calculations. The 17- and 30-pixel diameters are test choices. Cellpose 2.0 produced **910 and 649 nuclei**, respectively. Only 614, 512 and 192 objects matched across these choices at IoU 0.50, 0.75 and 0.90. Both packaged predictions reproduced standalone labels pixel for pixel.

We also ran QuPath 0.4.2 and the BIOP 0.8.0 extension with Cellpose 2.0. The extension tag is a reconstruction choice. Four tile masks agreed with the direct model. Among the 910 nuclei paired across all three 17-pixel settings, every cell area increased when expansion rose from zero to 4 µm at constraint 1.5 (median +33.13 µm²). Relaxing the constraint to 5 increased all 910 areas again (median +35.69 µm²). These are geometry checks on the related UQ field.

### [R046 · inflammatory gut diseases](https://doi.org/10.1038/s41586-024-07571-1)

The study used QuPath 0.5 and Cellpose 2.2.3 cyto2 with a projection of four T-cell markers, DAPI and a 10 µm expected diameter. The original stained slides, manual thresholding and size exclusions were outside this replay. We tested **2.2.3 cyto2** independently on the UQ lung image above. Red contains the maximum of CD3e, CD4 and CD8, green contains DAPI2 and blue is empty. UQ lacks TCRγδ. With channels `1,2`, a working diameter of 26.49006 pixels and one network, the adapter reproduced all 585 upstream objects. This is a two-channel image control. It provides no estimate of T-cell abundance in either study.

### Other catalog uses

| Study | Reported operation | What would be needed |
| --- | --- | --- |
| [P009](https://doi.org/10.1038/s41586-024-08334-8) | Vizgen laboratory segmentation with 1.0.2 | Original service output and environment. The adapter supports major versions 2 and 3. |
| [P087](https://doi.org/10.1038/s41588-026-02774-w) | 4.0.7 segmentation of liver images with DRAQ5 and a composite channel | Version 4 workflow and source planes |
| [P167](https://doi.org/10.1038/s41588-025-02353-5) | Cellpose-derived segmentation and transcript assignment in lymphoma | The authors’ derived segmentation pipeline |
| [R025](https://doi.org/10.1038/s41586-024-07944-6) | 2.1.1 for thymus fiducials and tiled 3D nuclei | Registration and 3D tiling, stitching and validation data |

## Reproduce the checks

The [aggregate results and input digests](CELLPOSE-RESULTS.json) cover 34 segmentations per JAR, 38 expansion checks and four error paths. Each of the two final JARs ran the same suite. Results are conditional on the stated inputs and runtime.

Use a fresh private directory, Java 21 and separate Python executables for [2.0](https://pypi.org/project/cellpose/2.0/), [2.2.3](https://pypi.org/project/cellpose/2.2.3/) and [3.0](https://pypi.org/project/cellpose/3.0/). The CPU checks used Python 3.8.20, PyTorch 1.13.1+cpu, NumPy 1.23.5, tifffile 2023.4.12 and scikit-image 0.19.3. Install matching SciPy, numcodecs and package dependencies, including roifile 2023.5.12 for 2.2.3. Disable Python optimization so validation assertions run. Obtain the pinned [Cellpose weights](https://www.cellpose.org/models/) in a writable local directory. Keep `nucleitorch_0` through `_3`, `cyto2torch_0` through `_3`, `cyto3` and the QuPath CLI sidecar `size_nucleitorch_0.npy` together. Restore trusted files before model loading.

Set absolute paths for `REPO`, `JAR`, `WEIGHTS`, `PY20`, `PY223` and `PY30`. Set `SHA` to the expected SHA-256 of the package being tested. The following Bash commands use [upstream comparison scripts](../../../tools/literature/cellpose) and the [cohort checks](../../../tools/literature/cohort_workflows). Keep the input and per-cell outputs private.

### Human benchmark and failure paths

Select the first test field from the [BBBC039v1](https://bbbc.broadinstitute.org/BBBC039) metadata, `IXMtest_A09_s1_w1CE70AD49-290D-4312-82E6-CDC717F32637`. Save the corresponding image TIFF as `benchmark/bbbc039-image.tif` and the mask PNG as `benchmark/bbbc039-annotator.png`. The [annotation convention](https://gist.github.com/jccaicedo/15e811722fca51e3ae90e8b43057f075) yields 156 connected nuclei. With 2.2.3 cyto2 at 17 pixels, the 163 predictions gave 151 matches at IoU ≥ 0.50. The replay checks seven model settings against independent API calls, compares object areas and all overlaps, then tests expansion on measured labels, sparse unsigned IDs, an empty plane and diagonal boundary cases.

```bash
set -eu
umask 077
S="$REPO/tools/literature/cellpose"
C="$REPO/tools/literature/cohort_workflows"
export CELLPOSE_LOCAL_MODELS_PATH="$WEIGHTS"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PY30" - <<'PY'
import numpy as np
import tifffile
from PIL import Image
from skimage.measure import label
a = label(np.asarray(Image.open("benchmark/bbbc039-annotator.png"))[:, :, 0])
assert a.shape == (520, 696) and a.max() == 156
tifffile.imwrite("benchmark/bbbc039-instance-labels.tif", a.astype("uint16"), metadata=None)
PY
"$PY30" "$C/cellpose_control.py" --jar "$JAR" --expected-sha256 "$SHA" \
  --models "$WEIGHTS" --bbbc benchmark --python2 "$PY20" --python223 "$PY223" \
  --python3 "$PY30" --out bbbc
```

### R021 images and counts

The first two scripts fetch the required public metadata and chunks. They cache files under `r021/refs`.

```bash
"$PY30" "$S/r021_fields.py" --out r021
"$PY30" "$S/r021_transcripts.py" --out r021
for model in cyto2 cyto3 nuclei
do
  weight="${model}torch_0"
  if [ "$model" = cyto3 ]; then weight=cyto3; fi
  "$PY30" "$S/r021_compare.py" --fields r021/fields --weights "$WEIGHTS/$weight" \
    --model "$model" --out "r021/direct/$model"
done
"$PY30" "$S/r021_package.py" --stage r021 --jar "$JAR" --python "$PY30" \
  --weights "$WEIGHTS" --expected-sha256 "$SHA"
```

### R008 and the two-channel control

Save the [channel names](https://zenodo.org/api/records/10258578/files/4301_channelnames.csv/content) and [earlier detections](https://zenodo.org/api/records/10258578/files/4301_cells.csv/content) as `r008/channelnames.csv` and `r008/cells.csv`. For the figure check, put the workbook above and [author archive](https://ndownloader.figshare.com/files/57294182) in `r008` as `41588_2025_2351_MOESM6_ESM.xlsx` and `code.zip`. The image step reads HTTP ranges from the public TIFF. Failed range checks require restoring the same release before proceeding.

```bash
python3 "$S/r008_figure.py" r008 r008/figure.json
mkdir r008/range-check
cp r008/channelnames.csv r008/range-check/
"$PY20" "$S/r008_image.py" r008
"$PY20" "$S/r008_image.py" r008/range-check
for d in 17 30
do
  "$PY20" "$S/r008_direct.py" r008/region006-DAPI2-center.tif "r008/direct-$d" \
    --diameter "$d" --models "$WEIGHTS"
done
python3 "$S/r008_package.py" r008 "$JAR" "$PY20" "$WEIGHTS/nucleitorch_0"
"$PY20" "$C/cellpose_projection.py" --region r008 --out projection-input
"$PY223" "$C/cellpose_223.py" --models "$WEIGHTS" --channels 1,2 \
  --image projection-input/control.tif --diameter 26.49006 --out projection-input/direct.tif
java -jar "$JAR" cellpose segment-original --python "$PY223" --expected-major 2 \
  --expected-version 2.2.3 --model cyto2 --weights "$WEIGHTS/cyto2torch_0" \
  --net-avg false --channels 1,2 --diameter 26.49006 --image projection-input/control.tif \
  --out projection --no-config --no-log
java -jar "$JAR" cellpose compare --reference projection-input/direct.tif \
  --prediction projection/masks.tif --out projection-scores --no-config --no-log
"$PY30" "$C/cellpose_review.py" --package . --direct8 r008 --direct21 r021/direct \
  --direct-projection projection-input/direct.tif
```

The last step writes `audit.json`. For the separate QuPath check, use Linux with Xvfb. Unpack a disposable [QuPath 0.4.2](https://github.com/qupath/qupath/releases/tag/v0.4.2) distribution under `r008/qupath-runtime/QuPath` and place [qupath-extension-cellpose-0.8.0.jar](https://github.com/BIOP/qupath-extension-cellpose/releases/tag/v0.8.0) under `r008`. The launcher adjusts executable bits and registers the extension in that copy.

```bash
cp "$S/r008_qupath.groovy" r008/
mkdir qp-home
HOME="$PWD/qp-home" R008_CELLPYTHON="$PY20" python3 "$S/r008_qupath_launch.py" r008
"$PY20" "$S/r008_audit.py" r008 r008/qupath-audit.json
```
