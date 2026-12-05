# Gviz original-render comparison

The calibration compares independent R calls with the normal packaged `gviz render` command for two historical editions. Both paths use original Gviz constructors and `plotTracks`. The checks cover the track data, their coordinates, visible exon glyphs and final rasterized graphics. [Numerical comparison](ORIGINAL-COMPARISON.json) · [Verified runtimes and source versions](RUNTIME.md)

All ten figures matched at every one of the 7,688,880 pixels compared. The comparison also passed for 32 input tracks, 2,518 stored coordinate ranges and 2,040 numerical matrix values. The original gene-track image maps contain 25 drawn glyphs for SGIP1, 10 for the chr12 sashimi view and four for the constructed regional gene model in each tested format. Eight runs completed without warnings. Each of the two sashimi renders reported the two documented source-environment warnings below.

| Control | Inputs and checks |
| --- | --- |
| Human CpG islands and BigWig | The Gviz release’s ten hg19 chr7 CpG intervals and its BigWig example. The plotted window includes two CpG islands and 1,000 signal values. |
| Human SGIP1 gene model | The release’s original UCSC GTF on hg19 chr1. We independently count overlapping source exon records and check the original drawn feature boxes. |
| Human alignment and gene tracks | Gviz’s hg19 chr12 `gapped.bam` and `alTrackGenes` vignette model. All 126 input feature tuples and both coordinate boundaries are checked. Thirty features and 1,603 alignments overlap the window. Gviz resolves spliced reads into multiple blocks. A constructed highlight exercises the P227 display style. |
| Regional tabular plots | Constructed plus- and minus-strand genes, annotations on chromosome boundaries, signed signal values, points and a two-series heatmap. Every S4 data matrix value and exon tuple is compared. |
| Interaction arcs | Four constructed cis interactions are drawn as count-one arcs and then with P153’s score styling. The score-styled case preserves both ordered anchors, strand, original score stored on the first anchor, derived FDR and line width, and the colors of arcs, anchor outlines and anchor fills. |

The human reference examples come from the unmodified Gviz package. The controls that use P153 or P227 display settings exercise the software on public examples or constructed data. A constructed highlight carries no claim about a biological breakpoint. P175’s reported figure uses separate software for pairwise LD. [Gviz upstream vignette](https://bioconductor.org/packages/3.18/bioc/vignettes/Gviz/inst/doc/Gviz.html) · [P153 plotting function](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/5.Prediction_Properties/locus_plots/plot_enhancer_heatmap.R)

## What the checks measure

The normal-entry verifier checks axis order, track names and classes, chromosome and locus row counts, nonempty constructed ranges for populated inputs, and each output checksum. An independent R program compares coordinates, strands, transcript and exon IDs, gene symbols, feature types and data matrices against the original track objects and input tables. For GTF-backed and tabular gene plots, the direct check reads the image map returned *after* plotting and requires exon glyphs in the drawing area. This catches a blank gene track even when its title and the other tracks render successfully.

The P153 calibration supplies scores 0.1, 0.177, 0.7 and 0.95 in shuffled input order. The authors’ transformation sorts them, stores FDR values of 1, 1, approximately 0.318361 and 0.166964, and draws each arc at width `1 − FDR`. The first two scores remain in the interaction object at zero width. The upper two have widths approximately 0.681639 and 0.833036. The color check includes both anchors as well as the arcs. [P153 plotting source](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/5.Prediction_Properties/locus_plots/plot_enhancer_heatmap.R#L109-L190)

The pixel comparison decodes PNGs at their native resolution and independently renders each single-page PDF at 108 DPI using PDFium. It counts every differing pixel and the maximum RGB-channel difference. PDF creation timestamps and compression settings can differ even when the page is identical. The verifier reports residuals and exits unsuccessfully if any reference pixel differs.

Two supplementary PNG controls distinguish missing identifiers from literal text in both Gviz editions. An empty exon or symbol field represents R’s `NA_character_`. A field containing the two letters `NA` remains that literal identifier. Each test checks four original and packaged gene rows, including each exon’s internal ID, then compares the rendered PNG pixels. These eight row checks and two additional images are recorded separately from the ten plots in the main calibration.

## Warnings and version limits

The P227 source script references an undefined title-background value. The packaged profile retains the installed Gviz default and reports that choice. With the current GenomicAlignments dependency, the historical alignment display also emits a deprecation warning for `sequenceLayer()`. Inspect the output plot and its run warnings, particularly when reproducing font sizes, labels or sashimi layouts on another system. P153 names both Gviz and GenomicInteractions for its locus plots. P227 specifies Gviz 1.38.4, while the Gviz edition used by P175 was unreported. [Study roles and versions](../p153-code-availability/README.md)

## Reproduce

Use the two verified R libraries, Python 3.11 or newer, samtools, Pillow and pypdfium2. The comparison used Pillow 11.3.0 and pypdfium2 4.30.0. The source phase generates a fresh work directory with example TSVs, original figures and original S4 objects. The packaged phase repeats the same ten figures, checks the records and writes the aggregate report. [Source packages and exact-generation restore commands](REFERENCE-GCS.json)

```sh
python3 -B tools/literature/gviz/qualify.py original work
python3 -B tools/literature/gviz/qualify.py packaged work --jar "$JAR" --report ORIGINAL-COMPARISON.json
```
