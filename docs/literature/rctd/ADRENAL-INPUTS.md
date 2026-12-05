# Adrenal atlas RCTD inputs

All four Visium fits completed on the reconstructed GEO reference. Across all 69,830 weights, the maximum direct-versus-packaged error was 6.65 × 10⁻¹². The dominant type matched the authors’ atlas in 6,905 of 6,983 spots (98.9%). [Aggregate comparison across all sections](ADRENAL-VISIUM-SUMMARY.json)

All 6,983 published Visium spots matched their GEO barcode, tissue coordinates, total UMI count and number of detected genes. The four sections contributed 1,216 (A1), 2,608 (B1), 1,361 (C1) and 1,798 (D1) spots. GEO marks one additional B1 spot as in tissue. The comparison follows the spots in the published atlas. [Count audit](ADRENAL-COUNT-AUDIT.json)

**The single-cell reference differs from the processed atlas.** All 60,146 published cell identifiers and their ten broad cell-type annotations matched the eleven GEO matrices by sample and barcode. The GEO total for every reference cell exceeds the published `nCounts`, by 3 to 14,305 UMIs. The authors describe ambient RNA correction in their code. The reference available for this test uses the original integer GEO values. The comparison can evaluate agreement with the public spot weights but cannot establish exact replay of the authors’ processed single-cell reference. [Count audit](ADRENAL-COUNT-AUDIT.json) · [Archived analysis methods](ADRENAL-SOURCE.json)

The author-provided H5AD matrices contain normalized, noninteger expression. We used the published atlas for reference-cell labels, spot membership and comparison weights. All expression values supplied to the four full-mode Visium fits were read from GEO's raw feature-barcode H5 files. The count preparation checks gene order against the atlas and pairs coordinates with the exact barcode. All 22 original inputs have generation-pinned GCS restore commands and verified SHA-256 digests. [Public reference manifest](ADRENAL-REFERENCE-GCS.json)

The ten-class Visium comparison uses one spatial object per donor, original `Reference` constructor defaults and full-mode RCTD. The constructor sampled the largest reference class from 38,557 to 10,000 cells and retained 31,589 reference cells overall. We fixed the sampling seed at 117 for the direct and packaged runs. The authors’ scripts normalize fitted spot weights before comparison and compute expected gene expression in a separate downstream operation. [Original scripts and exact line numbers](ADRENAL-SOURCE.json)


## Visium section A1

All 1,216 spots were fitted. Across ten cell types, the largest absolute difference between direct spacexr and the packaged command was 1.16 × 10⁻¹² or less. After the authors’ row normalization, the leading cell type agreed with the published atlas in 1,207 of 1,216 spots (99.3%). The mean absolute difference across the 12,160 public proportions was 0.00302. This comparison uses the raw GEO single-cell reference described above. Direct and packaged fits for sections B1, C1 and D1 are tracked separately. [Per-type comparisons and private retention checksums](ADRENAL-VISIUM-A1.json)

## Segmented Stereo-seq cells

The three published Stereo-seq sections contain 225,177 segmented cells. Their displayed expression values decode to integer counts when the inverse log transform is scaled to each cell’s published UMI total. Across all 61,112,412 nonzero entries, the largest distance from an integer was below 1e-12. Reapplying the forward transform reproduced the displayed expression, and every cell’s detected-gene count matched. The donor-specific display coordinate transforms were verified against the packed cell identifiers. [Count and coordinate checks](ADRENAL-STEREO-COUNTS.json)

For the 40-year donor, the original GEO cell-bin file independently confirmed the decoded counts across 75,402 cells and 20,830 exactly matching gene symbols. All 1,570,623,660 entries agreed, including 8,961,745 nonzero entries. The two full gene lists differ following gene renaming and filtering in the authors’ workflow. These checks qualify the count input for the high-resolution model. Reproducing successive RCTD reference fits and the final annotations is a separate study comparison. [Independent GEO comparison](ADRENAL-STEREO-COUNTS.json) · [Original reference restore manifest](../stereopy/ADRENAL-REFERENCE-GCS.json)

After all three donor inputs were prepared, the 783,480,125-byte copy of the published high-resolution atlas was removed from the analysis host. The exact GCS generation was read back in full immediately before removal. The measured free-space gain was 783,319,040 bytes. The donor fits use their prepared counts and R objects. [Cleanup and restore command](ADRENAL-STEREO-INPUT-CLEANUP.json)

After the four-section comparison, every sparse index, pointer, count, gene name, spot identifier and coordinate matched the four retained R input objects. Removing 16 redundant intermediate files recovered 197,005,312 bytes on the analysis host. All private numerical fits and the ongoing donor inputs were preserved. [Verified removals and restoration](ADRENAL-VISIUM-CLEANUP.json)
