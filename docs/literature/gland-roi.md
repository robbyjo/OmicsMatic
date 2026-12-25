# Manual gland outlines and T-cell density

For comparisons across sections use [gland-roi density](gland-density.md). Add an image identifier to the per-gland counts or read the original R046 regions.csv file.

[R046, Oliver et al., Nature (2024)](https://doi.org/10.1038/s41586-024-07571-1) used PathViewer 3.4.0 to trace whole gland cross-sections in MUC6-positive and neighbouring control epithelium. The [image quantification methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) describe separate cell segmentation and marker measurements. This workflow implements manual tracing, calibrated region measurements and counting from existing cell contours and marker means. It uses a local browser for tracing and Java for analysis. It requires no PathViewer account.

**Scope.** The inputs cover one image from one section. The implementation does not perform autofluorescence correction, segmentation, staining interpretation, donor-level inference or the paper's regression. The cell inputs must already be registered to the same image. The operator determines which neighbouring epithelium represents control. The editor provides no automatic MUC6 classification.

## Trace and reopen

```sh
java -jar omicsmatic.jar gland-roi outline --input tissue.png --spacing-um 0.5,0.5 --out drawing
```

1. Use one PNG, JPEG or single-plane TIFF readable by Java ImageIO. Replace the example spacing with measured micrometres per pixel along X and Y, in that order. Supply the displayed, aligned orientation. The editor uses the stored pixel axes.
2. Open `drawing/annotate.html` in a modern browser with `section.png` beside it. The generated preview and annotations stay local. Keep the directory private when working with sensitive images.
3. Assign the gland ID and group. Trace the entire gland by dragging freehand or clicking successive vertices. Use Zoom and the scrollbars for fine detail. **Finish** joins the last vertex to the first. Repeat for the next gland.
4. **Export outlines.tsv** before closing the tab. Check the download and keep it with the original image. Finished rings exist only in the tab until export. Remove and retrace an incorrect ring.
5. Reopen the downloaded TSV with the command below. Java validates the image binding, calibration, ring order and geometry. The new folder contains a normalized outline table and a separate editor for revision. Export revisions again.

```sh
java -jar omicsmatic.jar gland-roi outline --input tissue.png --outlines outlines.tsv --out reviewed
```

The TSV carries the original image SHA-256, `um_x`, `um_y`, `gland`, `group`, `ring`, `role`, `vertex`, `x` and `y`. The first column name is `image_sha256`. Coordinates use continuous pixel edges with the origin at the upper left. X increases to the right and Y downwards. The bottom right edge is (width, height). Do not repeat the first vertex. Within each ring use consecutive one-based indices in file order. IDs start with an ASCII letter or digit and may contain letters, digits, underscores, hyphens and periods up to 64 characters. Ring IDs must be unique across the image.

Use one `include` ring per whole gland for the reported procedure. Additional rings are optional editing features. All `include` polygons for one gland form a union and all `exclude` polygons are subtracted from it. Each exclusion must fit within that union. This permits correction of a region without summing overlapping areas twice. The article does not specify lumen removal or a union policy. Each gland must retain positive area and exactly one group, either `MUC6+` or `control`. Different glands may touch along edges. Positive-area overlaps, self-crossings and repeated vertices are rejected.

## Count measured cells

```sh
java -jar omicsmatic.jar gland-roi count --input tissue.png --outlines reviewed/outlines.tsv --cells markers.tsv --vertices cells.tsv --out density
```

The marker table contains one row per segmented cell. Supply the measured diameter in micrometres and corrected mean intensities in the study's measurement scale. Values from a differently normalized assay can change all calls.

```tsv
cell	diameter_um	cd3	cd4	cd8	tcrd
C1	7	26	21	10	9
```

The vertex table contains one simple polygon for each matching cell ID, in the same pixel coordinates as the gland outlines. A centroid alone cannot establish the fraction of the cell inside the region. A header-only pair represents zero measured cells.

```tsv
cell	vertex	x	y
C1	1	12	16
C1	2	24	16
C1	3	24	28
C1	4	12	28
```

The published diameter exclusion is below 5 µm. Marker positives use strictly greater than 25 for CD3, 20 for CD4, 10 for CD8 and 10 for TCRδ. The tables give a CD3-positive total and all eight disjoint combinations of the three remaining markers among CD3-positive cells. Each cell contributes to one combination and to the total. Select the combination appropriate to the question before comparing groups.

The authors refer to centroid position and majority of cell area. This implementation requires both. Java clips the continuous cell polygon against the gland, including any holes, and computes signed polygon areas and centroids. An assignment requires more than half the cell area inside and the centroid strictly inside. A fraction within 10⁻¹² of one half and a centroid within 10⁻⁹ pixel of a boundary are treated as ties. These numerical conventions are implementation choices. The largest overlap is shown for review even for excluded cells. Equal shares use the first matching gland in outline order for the audit only.

| Output | Contents |
| --- | --- |
| `membership.tsv` | Per-cell marker calls, centroid, best overlap, overlap fraction, decision and final assignment |
| `glands.tsv` | Gland areas, counts and cells per mm² by phenotype, including zero counts |
| `groups.tsv` | Number of glands, summed areas and counts, and pooled density for each represented group |
| `outlines.tsv` | Validated calibrated outlines |
| `manifest.yaml`, `analysis-status.json`, `WARNINGS.md` | Input provenance, status and review instructions |

Area in µm² equals polygon area in pixel units multiplied by both pixel spacings. Density is the count multiplied by 1,000,000 and divided by area in µm². Group density is calculated from summed counts and summed areas in the image. Keep the per-gland output for downstream statistical modelling.

**SKIP3** means a required file is missing. Restore that file. **FAIL2** indicates an invalid image, calibration, geometry, ID, measurement or option. Review the console and `WARNINGS.md`, correct the inputs and retry with a new output directory. An existing output directory is preserved.

## Reproduce the offline checks

The [open-access article XML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11578898/fullTextXML) reviewed for the methods had SHA-256 `f5794d90200e823f391ca8f4867942efef1bfa96793c1e26b770a8c4d47d4a92`. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578898.1/41586_2024_7571_MOESM2_ESM.pdf) specifies PathViewer 3.4.0.

```sh
python docs/literature/gland-roi/verify.py --source scratch --java /path/to/java --jar omicsmatic.jar --out comparison.json
```

Use a local Edge or Chromium installation, supplying `--browser /path/to/browser` if necessary. The Python verifier uses only the standard library and constructs a synthetic grayscale image. It exercises the generated editor in a temporary browser profile with simulated pointer clicks, dragging, undo and zoom. It captures the exported TSV in memory and passes it back to Java. Independent rectangle calculations cover 20 vertices, five rings, three glands, nine cell decisions and 45 density rows. Expected results are one CD3-positive cell over 3,056 µm² for the MUC6-positive group and two over 1,536 µm² for control. The checks also cover missing files, invalid images and a mismatched image hash.

These are synthetic software checks. No licensed PathViewer run or participant-level image comparison was performed.
