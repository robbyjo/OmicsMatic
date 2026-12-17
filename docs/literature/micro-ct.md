# Micro-CT morphometry of prepared bone volumes

[Chai et al., Nature Genetics, R016](https://doi.org/10.1038/s41588-026-02640-9) used a SCANCO μCT50 and the SCANCO Medical software suite. The [micro-CT methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364720/) describe 10 µm voxels at the femoral mid-shaft centered at 56% of length, 5 µm voxels for a 1 mm region proximal to the distal growth plate and 1 µm voxels for cortical porosity and canal diameter. They also describe comparing volume distributions by Kolmogorov–Smirnov analysis.

**Scope.** The native Java commands quantify already reconstructed isotropic regions. Supply the segmentation, anatomical landmarks and calibration. The paper does not establish the scanner's internal thickness, number, diameter, connectivity or density conventions. The choices below have been validated on synthetic volumes. The commands have no vendor software dependency.

## Prepare one region

Use separate files for cortical and trabecular regions. `--dims X,Y,Z` gives three positive integer dimensions. Store headerless bytes with x varying fastest. The zero-based index is `x + X*(y + Y*z)`. Set `--voxel-um` to the physical edge length of one cubic voxel in micrometres. Supply correctly oriented transverse sections for the endosteal diameter calculation.

| Value in `--input` (one unsigned byte per voxel) | Compartment |
|---|---|
| 0 | Excluded region, including exterior |
| 1 | Segmented bone |
| 2 | Internal void, including intertrabecular space or untyped cortical pores |
| 3 | Endosteal marrow for cortical analysis, excluded from cortical tissue volume |
| 4 | Vessel canal within the cortical compartment |
| 5 | Osteocyte lacuna within the cortical compartment |

Use only 0, 1 and 2 for trabecular measurements. Canal and lacuna identities must be supplied. For `--density`, store one finite, little-endian IEEE float32 in mg hydroxyapatite per cm³ for **each** location, including excluded locations. Raw grayscale values need external calibration first.

The default uses the segmentation unchanged. With `--threshold`, the density file is mandatory. The command reassigns voxels carrying label 1 or 2 to bone at or above the given threshold and to internal void below it. Typed pores must be below the threshold. No threshold was inferred for R016.

```text
java -jar omicsmatic.jar micro-ct cortical --input cortex.u8 --density cortex.f32 --dims 240,240,150 --voxel-um 10 --out cortex --no-config --no-log
java -jar omicsmatic.jar micro-ct trabecular --input metaphysis.u8 --dims 240,240,200 --voxel-um 5 --out trabeculae --no-config --no-log
```

Replace the illustrative files, dimensions and pitch with those of the prepared regions. Each run requires a new output directory. The arrays use roughly 9 bytes per voxel plus line buffers and JVM overhead. Use `-Xmx` before `-jar` if needed. Runtime increases for large radii.

## Measurements

`metrics.tsv` gives each metric, value and unit. Fractions use 0–1. The compartment contains labels 1, 2, 4 and 5.

| Metric | Definition |
|---|---|
| TV, BV, BV/TV | Compartment volume and bone volume in µm³, and their bone fraction. Each voxel contributes the cube of the pitch. |
| Ct.BMD or Tb.BMD | Mean calibrated density over all compartment voxels including voids. |
| Ct.TMD or Tb.TMD | Mean calibrated density over segmented bone only. |
| Ct.Th, Tb.Th | Voxel-weighted mean local diameter of the bone phase in µm. |
| Tb.Sp | Voxel-weighted mean local diameter of internal voids in µm. |
| Tb.N_plate | [Parallel-plate estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC3672237/) of number per mm, computed as (BV/TV) × 1000 / Tb.Th in µm. |
| Ct.Po | Fraction of the cortical compartment occupied by untyped pores, canals or lacunae. |
| endosteal_equivalent_diameter | Unweighted mean of 2√(area/π) over slices with labelled marrow. This represents a circle of equal area. |
| canal_diameter | Mean local diameter of voxels specifically labelled as canals. |
| canals, lacunae | Separate counts of 26-connected components within each typed label. Voxels touching only at corners are connected. |

Local thickness follows the [largest inscribed sphere definition](https://doi.org/10.1046/j.1365-2818.1997.1340694.x) described by [BoneJ](https://bonej.org/thickness). For each phase voxel, the default `--radii euclidean` computes the distance to the closest voxel centre outside that phase. The frame is surrounded by one layer of exterior centres. A sphere covers all voxel centres **strictly** nearer than its radius. Each covered centre gets the diameter of the largest covering sphere. The optional `--radii integer` floors candidate radii before coverage to reproduce integer morphological openings.

**Resolution matters.** A one-voxel object has a digital diameter of two voxel pitches with this centre convention. Cropped edges truncate available spheres. Use consistent masks, radii conventions and resolutions across comparisons. `diameters.tsv` gives each squared radius in voxel units, physical diameter and frequency. `slices.tsv` records zero-based slice indices with `NA` for missing marrow diameters. `objects.tsv` lists voxel count, volume and frame contact for each typed object. IDs are local to a type and run. Objects touching the frame remain in the tables.

## Compare object volumes

```text
java -jar omicsmatic.jar micro-ct compare --input groupA/objects.tsv --other groupB/objects.tsv --type lacuna --permutations 9999 --seed 1 --out volumes --no-config --no-log
```

Select `canal` or `lacuna`. Both tables must contain the selected type and positive `volume_um3`. The command writes `comparison.tsv` with sample sizes and the maximum absolute difference between empirical cumulative distributions. Equal volumes enter the cumulative counts together. It shuffles object labels while preserving group sizes, counts statistics at least as large as observed and reports (extreme + 1)/(permutations + 1). This calibration is a project choice.

**Keep the experimental unit clear.** Objects within an animal can be dependent. A pooled object comparison is descriptive and assumes exchangeability for permutation calculations. Retain animal identity and biological replication for inference across animals.

## Diagnostics and validation

**SKIP3** means an explicitly requested file is unavailable. Restore it and retry. **FAIL2** means valid results could not be computed. Check byte counts, dimensions, calibration, positive pitch, labels, threshold and heap. Regions without bone fail. Optional measurements are omitted with warnings when inputs are absent. Review stderr, `analysis-status.json` and `WARNINGS.md`. Failed and skipped runs publish no partial tables.

For [the verifier](micro-ct/verify.py), save [PoreSpy _lt_methods.py](https://raw.githubusercontent.com/PMEAL/porespy/f07cc80dd57355080866bb3489896a3e05626ddc/src/porespy/filters/_lt_methods.py) in the source directory without newline conversion. Required SHA-256 is `6847d430f2e2528ffcd8261318d52bc0eb1885c20a6934987e809c3cb9e71dc0`. Use Python 3.11 or newer with NumPy and SciPy (tested with NumPy 2.4.4 and SciPy 1.17.1).

```text
python -I -B -X utf8 docs/literature/micro-ct/verify.py --source reference --java /path/to/java --jar omicsmatic.jar --out micro-ct-check.json
```

The verifier runs the pinned [PoreSpy integer-radius algorithm](https://porespy.org/autoapi/porespy/filters/local_thickness.html) and two helpers with the SciPy distance transform and progress display disabled. For full Euclidean radii, it computes independent morphological openings at every distinct squared distance. It checks six synthetic cases, 57 metric values, 57 diameter histogram bins, connected object volumes, both Kolmogorov–Smirnov statistics, permutation accounting and skip/failure behavior. No study scans or proprietary software were used.
