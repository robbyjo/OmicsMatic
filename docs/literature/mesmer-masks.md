# Mesmer masks from supplied prediction arrays

[P040, Methods, Cell segmentation](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) describes an imaging mass cytometry validation analysis using Steinbock 0.16.3 and Mesmer v.0.4.1. It reports SOX10, DNAI and DNAII as nuclear markers, and CD11c, CD14, CD45, CD68, CD20, CD8a, CD169 and CSK-III as cytoplasmic markers. Measurements include per-object channel means and spatial properties.

**This Java command starts after prediction.** It performs instance segmentation and optional [Steinbock measurements](steinbock/USER-GUIDE.md) on a registered field. Supply model outputs obtained separately under appropriate permissions. The command does not download or run a trained model, infer probabilities from marker intensities, resize or register images, retrain on TissueNet, assign cell types or reproduce the patient analysis. The article's version label is retained as reported. The defaults below come from public postprocessing code and were not individually established for P040.

## Prepare the score stack

Use a single-plane-per-channel grayscale float32 TIFF with four pages in CYX order, each containing finite values in [0,1]. Use matching dimensions of at least 2 × 2 and at most eight million pixels per page. The [Mesmer output formatter](https://github.com/vanvalenlab/deepcell-tf/blob/fa8fe3484c2dd230b470a241833cb9c416872737/deepcell/applications/mesmer.py) identifies the corresponding heads. For a single batch element, supply these four planes.

| Page | Prediction | Source head and zero-based channel |
| --- | --- | --- |
| 1 | Whole-cell maxima | 0, channel 0 |
| 2 | Whole-cell interior | 1, channel 1 |
| 3 | Nuclear maxima | 2, channel 0 |
| 4 | Nuclear interior | 3, channel 1 |

For instance, given a list `heads` of four already available batch-height-width-channel arrays, use

```python
import numpy as np
import tifffile

scores = np.stack([heads[i][0, :, :, j] for i, j in [(0, 0), (1, 1), (2, 0), (3, 1)]])
tifffile.imwrite("scores.tiff", scores.astype("float32"), photometric="minisblack", metadata={"axes": "CYX"})
```

```sh
java -jar omicsmatic.jar mesmer-masks segment --input scores.tiff --out masks
java -jar omicsmatic.jar mesmer-masks segment --input scores.tiff \
  --image markers.tiff --panel panel.csv --out quantified
```

Every command requires a fresh directory. Both `whole-cell.tiff` and `nuclear.tiff` are unsigned 16-bit label planes. Zero is background. **The same label number in the two masks does not imply correspondence.** Check boundaries and object counts before downstream analysis. If using measurements, supply both a registered marker stack in exactly the prediction pixel grid and an ordered Steinbock panel with `channel,name` columns. This extra stack contains the signal to quantify. It must be separate from the prediction scores. Each compartment has its own `intensities/` and `regionprops/` CSV directories. Areas use pixels, centroids use zero-based row and column and major and minor axes use pixel lengths.

## Postprocessing assumptions

The [public watershed implementation](https://github.com/vanvalenlab/deepcell-toolbox/blob/e8c1277ee4243bc6a34916d554d0c2eab0cf7505/deepcell_toolbox/deep_watershed.py) and [label cleanup](https://github.com/vanvalenlab/deepcell-toolbox/blob/e8c1277ee4243bc6a34916d554d0c2eab0cf7505/deepcell_toolbox/utils.py) inform this independent Java implementation.

- Detect h-maxima by constrained grayscale reconstruction on a disk of radius two pixels. The minimum heights are `--cell-height 0.075` and `--nuclear-height 0.1`. Smaller values can create more seeds. Label eight-connected maxima before masking.
- Smooth interiors using a reflected Gaussian with `--sigma 2` pixels. Set zero for unsmoothed input. Flood only pixels strictly above `--interior 0.2`, using four-neighbor watershed on the negative smoothed interior. Paths retain their limiting score. Queue arrival order breaks equal-cost ties. Perfectly tied starting plateaus and values very near thresholds can be sensitive to floating-point or queue details.
- Remove labels smaller than `--min-area 15` pixels. For labels whose Euler number is below one, fill four-connected nonlabel components smaller than `--fill-below 15` pixels inside the label bounding box, including small corner pockets. Both size tests are strict. Zero disables that cleanup step. Relabel sequentially by original marker ID. Pixel-based defaults depend on image scale.

**Check `WARNINGS.md`.** Empty fields emit a warning and a zero mask. Inspect the scores, channel order and thresholds. Exit 3 (`SKIP3`) indicates missing inputs. Restore the listed file. Exit 2 (`FAIL2`) indicates invalid layout, probabilities or arguments, failed measurement, or more than 65,535 instances. Check the diagnostic and export a corrected stack or smaller field. Failed runs publish no partial masks.

## Independent synthetic comparison

The verifier checks SHA-256 pins for the five public references below. Save them in one source directory under the indicated names. It reads the study metadata and hashes the code references without importing or executing them.

- [p040.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13645638.1/PMC13645638.1.xml)
- [mesmer.py](https://raw.githubusercontent.com/vanvalenlab/deepcell-tf/fa8fe3484c2dd230b470a241833cb9c416872737/deepcell/applications/mesmer.py)
- [deep_watershed.py](https://raw.githubusercontent.com/vanvalenlab/deepcell-toolbox/e8c1277ee4243bc6a34916d554d0c2eab0cf7505/deepcell_toolbox/deep_watershed.py)
- [utils.py](https://raw.githubusercontent.com/vanvalenlab/deepcell-toolbox/e8c1277ee4243bc6a34916d554d0c2eab0cf7505/deepcell_toolbox/utils.py)
- [stein.py](https://raw.githubusercontent.com/BodenmillerGroup/steinbock/v0.16.3/steinbock/segmentation/deepcell.py)

```sh
python -I -B -X utf8 docs/literature/mesmer-masks/verify.py --source /path/to/references \
  --java /path/to/java --jar /path/to/omicsmatic.jar --out new-report.json
```

The independent reference uses NumPy 2.4.4, SciPy 1.17.1, scikit-image 0.26.0 and tifffile 2026.3.3. It compares every label in both compartments at default smoothing and at sigma zero, then checks registered marker means, areas, centroids, axis lengths and eccentricities. The synthetic fields exercise touching shapes, a weak peak, holes, an isolated small object and peaks outside the foreground. No original DeepCell runtime, trained weights or study images were used.
