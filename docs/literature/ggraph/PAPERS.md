# ggraph in the two study figures

Two of the 250 archived articles report ggraph 2.1.0. The author scripts identify five linear arc diagrams in P032 and one force-directed diagram in P100. The source audit records the article paragraphs, the author-code locations and their checksums. [Source roles](PAPERS-SOURCE-ROLES.json)

## P032 human T-cell network figures

The two Figure 3 diagrams contain 12 and 9 vertices and 22 and 20 edges. The three Figure 4 diagrams each contain eight vertices, with 13, 14 and 14 edges. The comparison keeps the published vertex and edge order and assigns opaque vertex IDs. The independent renderer reads all five workbook sections, constructs each ordered directed graph and uses the original ggraph linear layout, arc paths, width and colour scales, node styles, open arrows and circular end caps. The source worksheet already contains the transformed edge-width values. One infinite value in Figure 3 and four missing values in Figure 4 enter the original scales. The output preserves their treatment by ggplot2. [Paper](https://doi.org/10.1038/s41586-024-08314-y) · [Author scripts](https://doi.org/10.5281/zenodo.13924126)

The typeset figures provide independent checks of node position and fill colour. Across the five panels, all 45 printed circular marks match their expected left-to-right positions within 0.00576 PDF point after calibrating each axis to its first and last mark. Every printed fill agrees with the expected colour within two levels per 8-bit channel, including the 60% opacity in Figure 3. The PDF check concerns physical node locations and fills. Arc coordinates from the plotting layer precede the device's clipping of arrow ends and end caps. [Numerical comparison](STUDY-COMPARISON.json)

The direct and packaged original renderers returned identical pixels for all five anonymized panels. Native Java matched every ordered layout coordinate, arc sample, mapped width and signed colour against the original R layers, including the missing and infinite widths. [Complete layer checks](STUDY-COMPARISON.json)

## P100 liver macrophage network

The authors selected up to 50 interactions per regulator using dplyr’s tie-inclusive `top_n(50, wt=importance)`. The notebook uses the unweighted Fruchterman–Reingold layout and maps importance to edge width. It styles target-only nodes by the adjusted P value and fold change. Both branches use the literal positive cutoff 0.1. Source Data Figure 4d supplies 325 directed rows covering nine source vertices, 189 distinct targets and 197 distinct vertices across both columns. The source table and notebook permit independent reconstruction of styles and labels for all 197 vertices. A seed of 1 makes the workbook comparison repeatable. The notebook does not record the random state used to lay out the published panel. [Paper and source data](https://doi.org/10.1038/s41588-025-02407-8) · [Author notebook, cell 11](https://github.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/blob/85767ada483db0d326477b7b3d5d8d355426664b/single_cell_analysis/LAMs_Functional_analysis.ipynb)

The PDF reveals a larger network than the worksheet. Figure 4d contains 313 black-outlined vertex marks and 450 grey link paths. Both ends of every path match a unique node centre within 0.00337 PDF point. Nine source nodes each have 50 outgoing links. The paper and worksheet agree on the counts of dark-red, dark-green and blue vertices (9, 98 and 69). The figure has 137 grey vertices and the worksheet has 21. This accounts for the 116 additional vertices. The full internal adjacency table named in the notebook, including the original importance values for the 125 additional edges, was unavailable in the checked workbook and notebook. For the full-panel path comparison, anonymous node centres and ordered edges come directly from the typeset PDF. The workbook comparison separately uses the published identities, importance and expression columns. [Paper comparison](STUDY-COMPARISON.json) · [Pinned article and workbook](STUDY-REFERENCES.json)

Native Java matched the seeded R layout to within 4.80 × 10⁻¹⁴ layout units and returned the same styles for all 197 workbook vertices. It reproduced all 45,000 printed path points from the recovered node positions within 0.00453 PDF point. The two worksheet groups with all 50 interactions also calibrate a width-to-importance comparison. Holding the fitted slope and intercept fixed, a one-to-one match of the remaining 225 workbook weights to printed widths within groups gave a maximum difference of 0.00224 point. This checks how the published line thickness relates to source importance. Rounded widths alone cannot identify every target. [Full numerical results](STUDY-COMPARISON.json)

The original and packaged source renderers returned identical layout, path, node and label-anchor data. At 1,500 × 1,500 pixels, two draws with the same direct renderer and seed differed on 56,504 pixels. Two packaged draws differed on 57,287. Four direct-versus-packaged comparisons spanned 49,662–58,520 differing pixels. With empty labels, the original and packaged figures had identical pixels throughout. These tests isolate the observed variation to the repelled-text drawing step. The original ggrepel 0.9.5 settings allow 0.5 seconds and 10,000 iterations to place labels on the device. [Repeated raster comparison](STUDY-RASTER-REPEAT.json)

## Reproduction

Restore the eight original public files to one directory using each entry’s `restore` argument list and verify its complete SHA-256. The study scripts use Python 3.12, openpyxl 3.1.5 and PyMuPDF 1.26.6. The direct renderer uses ggraph 2.1.0, igraph 2.0.3 and the dependency versions in the original runtime record. Run the following from the project root with a new analysis directory. [Reference generations](STUDY-REFERENCES.json) · [Original runtime](ORIGINAL-RUNTIME.json)

```bash
tools=tools/literature/ggraph
python "$tools/study_prepare.py" --refs "$REFS" --out "$STUDY/inputs"
python "$tools/study_figures.py" --refs "$REFS" --inputs "$STUDY/inputs" --out "$STUDY/figures"
mkdir "$STUDY/original"
for panel in "$STUDY"/inputs/P0* "$STUDY"/inputs/P100-*; do
  name=$(basename "$panel")
  case "$name" in
    P032-fig3-*) style=p032-fig3 ;;
    P032-fig4-*) style=p032-fig4 ;;
    P100-fig4d) style=p100-fig4d ;;
  esac
  "$RSCRIPT" --vanilla "$tools/study_original.R" "$panel" "$style" "$STUDY/original/$name" 1
done
python "$tools/study_compare.py" --jar "$JAR" --sha256 "$JAR_SHA256" --rscript "$RSCRIPT" \
  --inputs "$STUDY/inputs" --original "$STUDY/original" --figures "$STUDY/figures" --out "$STUDY/replay"
python "$tools/study_rasters.py" --jar "$JAR" --sha256 "$JAR_SHA256" --rscript "$RSCRIPT" \
  --inputs "$STUDY/inputs/P100-fig4d" --original "$STUDY/original/P100-fig4d" \
  --packaged "$STUDY/replay/P100-fig4d/render" --out "$STUDY/raster-repeats"
```
