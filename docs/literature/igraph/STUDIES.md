# Reproducing the published mouse-brain and human-liver graphs

These two comparisons start from published graph inputs. They test graph construction, edge attributes, vertex attributes and degree using two different releases of R igraph. Each original run saves the igraph R object and ordered tables for comparison with the native CLI. The mouse study also has an independent figure check.

**Verified results.** The packaged Java command matched both original mouse-brain graphs and the directed human-liver graph in every ordered vertex, edge, degree and missing-value position. The maximum observed difference across numeric attributes was zero binary64 units in the last place. Both mouse-brain threshold conventions recovered all eight labels in the published figure. [Technical qualification](P055-P100-QUALIFICATION.json)

## Mouse brain, P055

The authors studied which genes had activity patterns correlated with *Fos* across mouse brain regions. Supplementary Table 9 gives a rank followed by a correlation in parentheses. For each of its 406 genes, the code reads the correlations for 12 excitatory and 12 inhibitory regional populations. It constructs an undirected bipartite graph with weight \(1+r\), removes edges with weight below 1.3, then counts each remaining incident edge once. The authors selected genes with degree greater than 18. The four additional neuromodulatory columns in the table belong to other populations. Including them changes the selected set. [Article methods](https://doi.org/10.1038/s41586-023-06818-7) · [Supplementary Table 9](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41586-023-06818-7/MediaObjects/41586_2023_6818_MOESM12_ESM.txt)

The original runner independently parses Table 9 in R and calls igraph 1.2.7 on the full dense matrix. It retains isolated vertices after pruning. A separate Python reader extracts the eight red gene labels directly from the vector text of panel b on PDF page 24. Both graph implementations are checked against those names. [Extended Data Figure 6b](https://pmc-oa-opendata.s3.amazonaws.com/PMC10719111.1/PMC10719111.1.pdf#page=24)

**Threshold warning.** Nine released coefficients equal 0.300 at the table’s precision. The main comparison follows the paper and includes equality. A second run drops equality to measure the effect of rounding on the degree-based selection. Recovering the precise original decision for each of those nine edges requires the unrounded coefficients. The paper’s figure script in the linked repository is a placeholder. [Author repository](https://github.com/MacoskoLab/brain-atlas/blob/c478f73b5dc6e222275c4671e232f9ae1a6abab0/figures/main_figures/fig4.R)

## Human liver, P100

The authors represented a transcription factor and its predicted target as a directed edge. Their notebook constructs the graph with igraph 2.0.3. Sheet `Fig. 4d` of the public Figure 4 source workbook provides 325 directed edges, nine transcription factors, 197 vertex names and 189 target genes with log fold change and adjusted P value. Every target name in the attribute column agrees with its edge endpoint. Repeated attributes for a target are checked for consistency. The eight vertices that only appear as transcription factors retain missing expression attributes. The independent R path uses readxl to read the original numeric worksheet, and the native preparation uses openpyxl. The comparisons check vertex and edge order, names, direction via endpoints and in/out degrees, missing values, edge importance, and both numeric vertex attributes. [Paper](https://doi.org/10.1038/s41588-025-02407-8) · [Figure 4 workbook](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-025-02407-8/MediaObjects/41588_2025_2407_MOESM8_ESM.xlsx)

**Selection and layout warning.** The notebook selects the highest 50 importance entries per transcription factor from its upstream adjacency file. The published worksheet has between 15 and 50 rows per factor. Rerunning the selection requires that full adjacency, including ties, before the figure-table reduction. The released sheet supports verification of its complete listed graph. The ggraph visualization also positions nodes with a Fruchterman–Reingold layout. The published notebook does not identify the original random state for that call. Plot coordinates and full upstream network inference are outside this comparison. [Author notebook](https://github.com/OMIC-coding/Spatial_multiomics_analysis_MASLD/blob/85767ada483db0d326477b7b3d5d8d355426664b/single_cell_analysis/LAMs_Functional_analysis.ipynb) · [Archived notebook](https://doi.org/10.5281/zenodo.17192831)

## Run the comparison

Run from the repository root using Python 3.11 or newer with openpyxl 3.1.5 and pdfminer.six 20251230. Set `JAR` to the packaged OmicsMatic JAR, `R127` and `R203` to Rscript executables that load the specified releases, and `RREAD` to an Rscript with readxl. Use a fresh work directory. The GCS receipt lists restore commands and checksums for the four public originals. [Source and recovery receipt](P055-P100-REFERENCES.json)

```sh
set -eu
tools=tools/literature/igraph
mkdir "$work" "$work/original-graphs"
python3 -B "$tools/study_references.py" "$work/originals"
python3 -B "$tools/study_prepare.py" "$work/originals" "$work/prepared"
"$RREAD" --vanilla "$tools/study_original.R" workbook "$work/originals" "$work/readxl"
"$R127" --vanilla "$tools/study_original.R" brain "$work/originals" "$work/original-graphs/brain"
"$R203" --vanilla "$tools/study_original.R" liver "$work/readxl" "$work/original-graphs/liver"
python3 -B "$tools/study_compare.py" "$JAR" "$work/prepared" "$work/original-graphs" "$work/native"
```

Both igraph releases declare GPL version 2 or later. For 1.2.7, the tested private library was built from the unchanged CRAN archive using R 4.0.5, magrittr 2.0.3, Matrix 1.4.1 and pkgconfig 2.0.3. The archived source SHA-256 is `25c1a03273359e012e2625d0d8826264c805037f247785e0b432e02c2aae1be5`. The build used the existing toolchain’s zlib soname in a private linker directory. GMP, libxml2 and GLPK are optional for this release. R 4.6.2 failed to load the old `PREXPR` symbol. Select a compatible private R if that error appears. [igraph 1.2.7 source](https://cran.r-project.org/src/contrib/Archive/igraph/igraph_1.2.7.tar.gz)

The tested igraph 2.0.3 installation uses R 4.2.3, cli 3.6.3, lifecycle 1.0.4, magrittr 2.0.3, Matrix 1.6.5, pkgconfig 2.0.3, rlang 1.1.4 and vctrs 0.6.5. A source build requires cpp11 0.4.7 or later. libxml2 and GLPK are optional. The separate workbook reader uses readxl 1.4.5 and exports an RDS that R 4.2.3 can read. [igraph 2.0.3 source](https://cran.r-project.org/src/contrib/Archive/igraph/igraph_2.0.3.tar.gz)

**Required action for skipped or failed comparisons.** Supply the exact igraph release and the original files listed in the receipt. If installation is prohibited, skip that edition and retain its skipped status. Missing annotations in the source sheet must stay missing. A mismatch in ordered graph records, degree, figure membership or numeric tolerance causes the comparison to fail. Inspect the affected file and row in the private work directory. [Preparation](../../../tools/literature/igraph/study_prepare.py) · [Original R runner](../../../tools/literature/igraph/study_original.R) · [CLI comparison](../../../tools/literature/igraph/study_compare.py)
