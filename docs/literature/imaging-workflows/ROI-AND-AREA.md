# Session registration, calibrated geometry and nonnegative fitting

[Commands and input tables](../../imaging-workflows.md) · [Scope by study](PUBLIC-STUDY-USES.md)

## Matching labelled regions across sessions

[P018](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823447/) describes affine registration. The [ROIMatchPub source](https://github.com/ransona/ROIMatchPub/blob/8a407c89f902c9b389317f12d0601f882034d49f/roiMatchPub.m) uses projective registration. Both are available. The saved maps provide a way to check the difference.

Start with an integer, single-channel mask per session. Use zero for background. The first data row in the sessions table identifies the fixed session. For unregistered masks, supply corresponding landmarks in one-based pixel-center coordinates. The projective fit estimates the inverse pixel mapping by normalized least squares and resamples labels with nearest neighbors. Select `registered` for equal-sized masks already in a common frame.

For each source region the program finds the most frequent destination label under the region. Background participates in that decision. A tie goes to the smallest label. The score for a foreground partner is the intersection divided by the larger area. The program scans the sessions and source labels in order, honoring the inclusive threshold and using each region at most once. Inspect the masks, overlays and `overlaps.tsv` before treating any row of `candidates.tsv` as a match. Copy the candidate table and set every decision to `accept` or `reject`. Rerun with the same inputs and `--decisions` to produce `accepted.tsv`.

### Comparison with the deposited masks

[Zenodo deposit](https://zenodo.org/records/17156454) · [Independent NumPy and SciPy comparison](../../../tools/literature/imaging_registration_check.py)

The 12 distinct animal files in `Twophotondata.zip` contained 278 landmark pairs. With a cutoff of 0.50 chosen for this comparison, the Java CLI and independent contingency tables agreed on all 5,689 directional overlaps and all 840 ordered candidates. Of these, 838 also appear in the 1,065 saved all-session pairs. Two candidates were absent from the saved set, and 227 saved pairs were outside the candidate set. The original thresholds and individual review decisions are unknown. These comparisons do not estimate biological accuracy.

For L013, the D6 file provided a second check starting from 208 original regions and 11 landmarks. Independent Python calculations and Java agreed on both registrations. The two variants produced the same candidate count despite boundary differences.

| Transform | Pixels compared | Different labels vs deposit | Candidates at 0.50 |
| --- | ---: | ---: | ---: |
| Affine | 407,552 | 4,497 | 33 |
| Projective | 407,552 | 0 | 33 |

Place each animal’s `Matchfile.mat` or `matchcells.mat` in one directory, named by animal, for example `L013.mat`. Use the original L013 D6 `Fall.mat` separately. The script requires NumPy, SciPy, Pillow and Java on the path. All destinations must be new.

```sh
python tools/literature/imaging_registration_check.py --jar omicsmatic.jar --sessions animal-files --fall L013/D6/Fall.mat --out registration-check
```

## Tissue areas

[R046](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) · [Quantification notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/10_image_quantification/2_cell_quantification_v2_all.ipynb#L1949-L1953) · [R comparison](../../../tools/literature/imaging_workflows/check_pracma_areas.R)

Use ordered pixel vertices in the `Points` column and the measured pixel scale. Closing the polygon is implicit. The signed area depends on orientation. The absolute area reproduces the notebook convention. A self-intersection can cancel area, so inspect such annotations. For the six complete printed polygons the absolute areas agreed to the three reported decimal places at 0.4983437248734626 micrometres per pixel. Region 36304 had negative orientation.

| Region | Absolute area in square micrometres |
| --- | ---: |
| 36302 | 15,503.442 |
| 36303 | 10,198.113 |
| 36304 | 8,226.983 |
| 36305 | 3,481.188 |
| 36306 | 5,498.356 |
| 36307 | 2,935.451 |

```sh
java -jar omicsmatic.jar pracma polyarea --regions regions.tsv --um-per-pixel 0.4983437248734626 --out areas
Rscript tools/literature/imaging_workflows/check_pracma_areas.R regions.tsv 0.4983437248734626 reference.tsv areas/regions.tsv
```

## Nonnegative component fits

[P042](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) fitted a fixed basis to sample profiles. Supply each matrix with an identical, ordered `feature` column. Each sample is fitted independently. The Java solver selects active columns and solves the unconstrained subproblem by QR. Rank-deficient active sets require inspection. Read the raw fitted weights, their fractions, residuals, residual sum of squares and cosine. Zero totals have undefined fractions. Review a cosine below 0.90 or an undefined cosine before any decision to refit.

The [published examples](https://github.com/RyulKim-Inocras/breast_cancer/tree/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Example_data) include two tables of fitted proportions with ten rows each. Those proportions do not establish the original inputs. The [numerical check](../../../tools/literature/imaging_workflows/check_pracma_nnls.R) compares the Java implementation with [pracma](https://github.com/cran/pracma/blob/cdbf2d271faf031bc28bed3389de81a9fabc3504/R/lsqnonneg.R) 2.4.4 on 70 generated controls with 96 × 9 and 83 × 7 bases. The largest absolute coefficient difference was below 5.3 × 10⁻¹⁴. The largest residual sum of squares difference was below 2.2 × 10⁻¹³. Both implementations gave the same 45 review flags under the stated rule. Run the script in a fresh directory.

```sh
Rscript /path/to/tools/literature/imaging_workflows/check_pracma_nnls.R /path/to/omicsmatic.jar
```

## Nearest punctum assignments

[P145](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553309/) describes matching each HOMER1 punctum to its nearest synaptophysin partner within one micrometre. The `matlab-synapses density` command takes spot coordinates, field areas and an explicit field quality decision. It searches within each image and time point. The cutoff is inclusive and equal distances resolve in input order. Multiple queries assigned to the same Syp spot count once per field. The well density divides summed distinct assignments by summed retained field area. This pooling choice and the supplied field exclusions should be checked against the intended analysis. There is no automatic outlier removal or plate normalization.

The [SciPy comparison](../../../tools/literature/imaging_workflows/check_synapses.py) uses generated geometry including ties, boundary hits and an excluded field. All 960 assignments per dimension matched exhaustive distances. In two dimensions the retained fields had 495 distinct assignments and in three dimensions 322. The control tests the geometry independently of microscopy detection and the original field-level measurements.

```sh
python tools/literature/imaging_workflows/check_synapses.py omicsmatic.jar
```
