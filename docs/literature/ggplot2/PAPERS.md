# Published ggplot2 uses and recoverable figures

The fixed corpus contains 37 papers that attribute visualization to ggplot2 and four more that list the package without assigning a figure (P101, P120, P162 and P177). P220 cites survminer for survival plots. The citation’s title contains “ggplot2”. P133 separately supplies direct ggplot2 code for a volcano plot. Each of the 41 catalog entries represents one study. [All 42 decisions, source locators and evidence digests](STUDY-ROLES.json)

Nineteen studies document a recognizable geometry. The other 18 describe the analyses being plotted or identify ggplot2 among their visualization packages. The tags can overlap. They include four maps, three box plots, three heatmaps, three smoothed curves, two line plots, two scatterplots, two volcano plots, and one each for a density contour, violin plot, sequence tile bar chart, enrichment dot plot and interval plot. [Corpus and code audit](../temr/COMPANION-TOOLS.json)

## Human retina in P064

The Figure 2 notebook computes class-average counts for marker genes, divides each average by the gene’s maximum across classes in that species, and plots the values as tiles. The released Figure 2a sheet has 4,080 entries in the notebook’s exact gene, species and class order, including 528 explicitly missing entries. The 240 values from 40 genes and six human retinal classes are all finite and span 0 to 1. The human RGC, BC, AC, HC, PR and MG rows occupy positions 1, 18, 35, 52, 69 and 86 in the full plot. The human-only figure retains their order and places them in six adjacent rows. It uses the authors’ white-to-green gradient and white tile borders. Recomputing the upstream averages from individual cells requires the species-specific Seurat objects. [P064](https://doi.org/10.1038/s41586-023-06638-9) · [Figure 2 code](https://github.com/shekharlab/RetinaEvolution/blob/8a9bd8dd225157d813255f8e86160f51424c17ea/Figure%20Scripts/Figure%202.Rmd#L50-L129) · [Figure 2 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC10719112.1/41586_2023_6638_MOESM8_ESM.xlsx)

## Observed and simulated cancer genomes in P129

The authors released plot-data workbooks, an R notebook and underlying R data objects. The notebook gives the plotting calls and leaves the ggplot2 version unspecified. [P129](https://doi.org/10.1038/s41588-023-01540-6) · [Figure notebook](https://github.com/mskilab/loose_ends_2023/blob/f68a5d7f539970b80650b0fb160b4ad3e6a17aa6/notebooks/figures.ipynb) · [Workbook and data-object hashes](STUDY-REFERENCES.json)

| Panel | Measured values and geometry | Independent check |
|---|---|---|
| 1c | The worksheet contains 1,015 observed cancer-sample count pairs. All sample identifiers are blank. The authors double the junction count to obtain junction breakends and apply `log1p` on both axes. | Both original ggplot2 releases fitted regression on the transformed points. At 80 positions, the line and its 95% mean-response confidence limits agreed with an independent least-squares calculation to within 9.16 × 10⁻¹⁶. |
| 2b | Two lines show normalized counts of repetitive bases at 100 positions in total across loose ends and random comparison sites. The x coordinate is signed distance in kbp. | Values agree with `count / norm.factor` within 4.45 × 10⁻¹⁶. |
| 2c | There are 400 normalized tumor and normal profile values across two strand facets. The source object has 800 rows, including 400 in the somatic subset used for the figure. | Five numeric fields matched the workbook within 4.45 × 10⁻¹⁶. **The notebook labels x in bp, but the worksheet stores x = −bin / 1,000.** Coordinates span ±4.95 for original bins spanning ±4,950 bp. The figure checks preserve the released coordinates. |
| 1b | This simulation benchmark yields six method-specific precision–recall points and an interquartile interval in each direction. The R data object uses a custom method order. The worksheet replot imports text method names. Our comparison reproduces that replot under C-locale text ordering. | All 36 medians and interval endpoints match a new calculation on 2,979 simulation records within 5.56 × 10⁻¹⁷. **The notebook heading says high purity, but the calculation includes purities from 0.1 to 1.** Restricting the data to purity ≥ 0.5 changes one or more plotted endpoints by as much as 0.2204. |

The Figure 1b comparison covers central interval endpoints. The authors also draw caps of width or height 0.01. The generalized point renderers produce uncapped segments. The direct Figure 1c R plot includes the identity line. Its packaged smooth comparison covers the fit and confidence band. Fonts, text placement, figure assembly and the notebook’s ggpubr correlation annotation were outside the numerical checks.

The final package rendered 22 figures across ggplot2 3.4.2 and 4.0.3. For Figure 1c we gave both backends the original 1,015 pairs and requested log1p on each axis. There were 79 zero breakend counts and 81 zero loose-end counts. Observed ranges were 0–3,326 breakends and 0–548 loose ends. The original R adapter reproduced every tabulated point, regression coordinate, confidence bound and standard error from the direct R build. Java’s maximum absolute coordinate difference was 5.33 × 10⁻¹⁵. Across the five main study layers, each release checked 1,761 rows, 12 interval endpoint pairs, 240 tile fills and their borders. The categorical checks used the authors’ original colours. The earlier qualification accepted coordinates already transformed by R. [Final raw-count results](STUDY-FIGURES-FINAL.json) · [Earlier figure results](STUDY-FIGURES.json)

**Check the domain before applying log1p.** In separate numerical controls, both backends accepted −0.5, zero and positive inputs. Original ggplot2 retained a missing coordinate for −2 and negative infinity for −1. Native rendering returned FAIL2 with a domain diagnostic when either coordinate was outside the finite range. Use finite inputs greater than −1 for native rendering. Supply the original R runtime when preserved upstream nonfinite layer coordinates are needed. [Transform-domain controls](STUDY-LOG1P-DOMAIN.json)

## Further identified plots

P133’s Extended Data Figure 9 script maps effect magnitude and transformed significance to position and maps groups to fill and outline. It reads two prior analysis R objects. This review verifies the volcano plotting call. [P133 figure code](https://github.com/haolongli87/ptges3_resources/blob/3aeb503348e52b1f0b88d47839427380250c0ea5/atacseq_sgPTGES3/scripts/04_volcanoplot_extended_data_fig_9.R#L74)

P189’s GO and KEGG scripts plot enrichment results. The GO dots encode hit counts by size and −log₁₀(P) by colour. The GO script reads a local table at `~/res`; the KEGG script expects its gene column in memory. The 13 released supplementary tables do not include the plotted GO or KEGG term statistics. Reproducing those values requires the input gene table and matching annotation releases. [GO code](https://github.com/Feidani/PCOS_Drug_targets/blob/5269424e435931b583d52d5cc25eb37e9ea2f7ea/GOplot.R#L86) · [KEGG code](https://github.com/Feidani/PCOS_Drug_targets/blob/5269424e435931b583d52d5cc25eb37e9ea2f7ea/KEGGplot.R) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC11639085.1/mmc2.xlsx)

## Reproducing the checks

From the project root, set `STAGE` to a new study directory. `RSCRIPT342` and `LIB342` select the historical R executable and ggplot2 3.4.2 library. `RSCRIPT403` selects an R installation exposing ggplot2 4.0.3. The R executable used for preparation needs readxl and jsonlite. `JAR` points to the packaged OmicsMatic CLI.

```sh
python3 tools/literature/ggplot2/study_sources.py "$STAGE" --fetch
Rscript --vanilla tools/literature/ggplot2/study_prepare.R "$STAGE"
R_LIBS_USER="$LIB342" "$RSCRIPT342" --vanilla tools/literature/ggplot2/study_layers.R "$STAGE" "$STAGE/direct-342"
"$RSCRIPT403" --vanilla tools/literature/ggplot2/study_layers.R "$STAGE" "$STAGE/direct-403"
python3 tools/literature/ggplot2/study_verify.py "$STAGE" "$JAR" "$RSCRIPT342" "$LIB342" "$RSCRIPT403" "$STAGE/packaged" \
  --first-qualification docs/literature/ggplot2/STUDY-FIGURES.json
python3 tools/literature/ggplot2/study_log1p.py "$JAR" "$RSCRIPT342" "$LIB342" "$RSCRIPT403" "$STAGE/domain"
```

The reference manifest gives a generation-specific restore command for the five author data files. The plotting scripts are available from their pinned author URLs. [Source archive](STUDY-REFERENCES.json)
