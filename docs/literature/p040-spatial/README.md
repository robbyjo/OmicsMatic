# Spatial imaging with imcRtools and cytomapper

Use the Java commands to measure intensities in segmented cells, review cell labels, count neighboring phenotypes and calculate cell distances. The R adapters run the original packages for Delaunay graphs, label permutations, neighborhood clustering, image rendering and explicit rectangle gates. [imcRtools options](IMCRTOOLS.md) · [cytomapper options](CYTOMAPPER.md)

**If a step skips or fails.** Exit code 3 (`SKIP3`) identifies missing inputs, R or a required package. Restore the file listed in `WARNINGS.md` or supply `--rscript` for a compatible R library. Standard Bioconductor installations can install the original packages with `BiocManager::install(c("imcRtools","cytomapper"))`. Exit code 2 (`FAIL2`) identifies malformed or incompatible inputs, a runtime error or a failed subcommand. Inspect `WARNINGS.md` and the original process log, correct the named problem and retry in a new output directory. [Bioconductor imcRtools](https://bioconductor.org/packages/imcRtools/) · [Bioconductor cytomapper](https://bioconductor.org/packages/cytomapper/)

## Follow the human study

Restore the three versioned study objects. The authors’ numerical sample IDs group cells within images. Their displayed names identify ROIs and their integer object numbers link cells to segmentation labels. The export keeps all three. [Source objects and checksums](STUDY-REFERENCES.json)

```sh
Rscript tools/literature/p040-spatial/export_study.R spe_TDLN_Mela.rds exported
java -jar omicsmatic.jar imcrtools dyads --cells exported/cells.tsv \
  --type-column celltype_level1 --out dyads
java -jar omicsmatic.jar imcrtools neighbors --cells exported/cells.tsv \
  --edges exported/delaunay_interaction_graph.tsv --type-column celltype_level2 --out neighbors
Rscript tools/literature/p040-spatial/figure1i.R exported/cells.tsv \
  docs/literature/p040-spatial/P040-FIG1I-PUBLISHED.tsv dyads/dyads.tsv figure1i
```

To run the same ROI-level statistics on the deposited labels and distances, replace the `dyads/dyads.tsv` argument with `DEPOSITED`. The resulting tables retain the individual ROI fractions, group medians, both two-sided t-tests and the published rounding thresholds. [Study comparison](PAPERS.md)

For mask-based measurements, supply a one-based TIFF page and a label sheet scoped to one image. The command reports each segmented object’s area, mean and median for every requested marker and flags cells whose IDs occur in only one input.

```sh
java -jar omicsmatic.jar cytomapper marker-review --mask labels.tif \
  --channels channels.tsv --labels labels.tsv --out marker-review
```

The authors’ composite images depend on channel scaling, color, and whether multiple ROIs are rendered together. The study settings and examples in the cytomapper guide preserve these choices. The original 0.1.8 imcRtools installation and the operators’ manual gating boundaries remain unavailable. The gate command replays the explicitly supplied rectangle. [Display and gate settings](CYTOMAPPER.md)

The released imaging scripts also compute phenotype means with scuttle and estimate marker signal-to-noise with mclust. Run the study operations with the R script below and a published spatial object. The second calculation uses the authors’ per-cell expression inputs. Read the accompanying source notes before interpreting it as a pixel-level measurement. [Marker commands and warnings](MARKER-SUMMARIES.md) · [Eight additional package roles](COMPANION-TOOLS.md)

```sh
Rscript --vanilla tools/literature/p040-spatial/marker_summaries.R group-means --spe spe_TDLN_Mela.rds --out phenotype-means
Rscript --vanilla tools/literature/p040-spatial/marker_summaries.R snr --spe spe_TDLN_Mela.rds --out marker-snr
```
