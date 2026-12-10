# RANN in P051

P051 reports RANN 2.6.2 for spatial neighborhoods in human lung tissue. The authors searched the two planar coordinates of each spot for six nearest neighbors, excluded edges whose Euclidean distance exceeded 250 units, and constructed an undirected igraph weighted by physical distance. This is the only direct RANN use in the 250 frozen articles. The article describes first-order neighbor counts for each focal cell and a second procedure that pools each focal cell with its neighbors, excludes unassigned labels and summarizes composition by hub. The paper cites a scDAVIS visualization portal. Its Methods and supplement leave the RANN call, the handling of the self rank, ties, reciprocal edges, loops and analysis partition unspecified. [Primary study](https://www.nature.com/articles/s41586-025-09807-0) · [Corpus audit and exact paragraph locator](STUDY-SOURCE-ROLES.json) · [Native neighbor search](NATIVE.md) · [Original RANN](ORIGINAL.md)

## What the two published figures establish

The 11 integer labels printed above the bars in Extended Data Fig. 9e total **35,162 neighbor occurrences**. Each is reproduced by multiplying its published mean by 2,931 and rounding. All 11 reported SD/SE ratios independently give the same rounded denominator of 2,931. Their confidence bounds agree with mean ± 1.96 SE to within 1.7 × 10⁻⁷. [Extended Data Fig. 9e, physical page 35](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823425.1/PMC12823425.1.pdf#page=35) · [Extended Data Fig. 9 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823425.1/41586_2025_9807_MOESM21_ESM.xlsx)

Figure 5e shows how pooling changes the denominator. The summed counts for nine named cell types stay identical. The neutrophil count rises from 7,814 to 10,745, an increase of one for each focal cell. Removing the 3,811 undetermined occurrences yields **35,162 − 3,811 + 2,931 = 34,282** assigned occurrences. All 50 percentages in the five-hub table agree with their counts and denominators within 5 × 10⁻⁷ percentage points. These totals validate the study’s published aggregation without identifying any individual edge. [Fig. 5 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823425.1/41586_2025_9807_MOESM13_ESM.xlsx) · [Bar-by-bar reconciliation](STUDY-FIGURE-CROSSWALK.json) · [Both workbook checks](STUDY-PUBLISHED.json)

## Actual study coordinates and graph results

The authors deposited TMA9 human lung cell centroids as `obsm/spatial` in the Bin2cell AnnData object. The coordinates are in full-resolution image pixels. Both axes agree within 0.126 pixel with a coordinate transform independently fitted to 11,222,500 deposited acquisition bins. The cropped embedding changes the origin by constant offsets. On this slide 250 full-resolution pixels correspond to 55.164 µm. The manuscript specifies 250 coordinate units and does not publish its analysis transform. The raw Visium grid has 4,218,944 in-tissue bins. Graph calculations below use segmented human cell centroids. [Human GEO sample GSM9021740](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9021740) · [Coordinate and filter checks](STUDY-COORDINATES.json)

| Source panel | Vertices | Undirected edges at k=6 | Undirected edges at k=7 |
| --- | ---: | ---: | ---: |
| Human, all deposited cell centroids | 132,864 | 381,322 | 453,566 |
| Human, primary segmentation labels | 85,890 | 250,558 | 298,362 |
| Human, reconstructed first-pass subset | 80,412 | 234,502 | 279,181 |
| Healthy mouse lung, original in-tissue spot centers | 2,087 | 5,743 | 6,717 |

The RANN self-query places each unique point at distance zero. Removing it leaves up to five external neighbors for k=6 or six for k=7. The table uses the same 250-pixel cutoff and collapses reciprocal edges in both runs. For the full human panel the distance cutoff removes 40 directed ranks at k=6 and 56 at k=7. The mouse specimen is the study’s independently deposited healthy control. The human AnnData does not label healthy, adjacent or tumour areas, patients, tissue cores, final cell types or hub assignments. [Mouse GEO sample GSM8260103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8260103) · [Numerical validation](STUDY-QUALIFICATION.json)

The first-pass sensitivity uses source primary labels, at least 10 summed deposited counts and 10 detected genes, at least 8 µm² (four square micrometres per contributing 2-µm bin), and at most 15% mitochondrial signal. The area calculation is a reconstruction. The source matrix contains fractional destriped measurements. The paper’s later outlier selection, clinical groupings and final annotations are unavailable in this object. Restoring exact typed neighborhoods would require the authors’ retained cell IDs, labels, partition keys and graph-construction call. [Data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823425/) · [Original GEO deposition](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298732)

The final JAR reproduced all **3,916,289 ordered neighbor ranks** in each of the native and original R routes against an independent RANN 2.6.2 run. All 1,909,951 undirected edges across the eight panels matched, including their weights and every vertex degree. A second check exhaustively measured 77,120,768 Euclidean distances for 128 prespecified query positions per panel and k. Its largest discrepancy from the original distance was 2.84 × 10⁻¹⁴ pixel. [Full rank, distance, edge and degree comparisons](STUDY-QUALIFICATION.json)

## Which graph conventions can explain the figures?

The source figure implies **11.9966 neighbor occurrences per focal cell**. Across all six tested human simple graphs, the highest attainable mean degree for any 2,931 distinct cells is 9.62744, obtained by taking the highest-degree vertices. Adding one focal cell per neighborhood would raise that bound to only 10.62744. These reconstructions cannot produce the published occurrence count under simple unique-neighbor counting.

Six additional multigraph calculations retained reciprocal directions as separate undirected edges. One convention requested six ranks and retained self loops. The other requested seven ranks and removed self, leaving six potential external neighbors. All 3,588,975 edge occurrences, their weights and their vertex degrees matched independent counts from the original RANN ranks. The published mean lies between the attainable lower and upper bounds in every tested multigraph. This is a necessary consistency check. The bounds alone cannot identify the authors’ graph construction, focal set or final quality filtering. [Graph multiplicity and degree bounds](STUDY-MULTIPLICITY.json)

## Restore and run

The compact GCS reference contains the original public human x,y values with generic source-row labels, the original healthy mouse position table, both slide scale files and the two published figure workbooks. The receipt gives each original GEO URL, compressed and decompressed checksums, and byte sizes. The raw human expression matrix and calculated cell subsets stay outside this bundle. [Pinned GCS reference and per-member checksums](STUDY-REFERENCES.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/rann/p051-spatial-v1/p051-public-coordinate-reference.zip#1796928224091495' coordinates.zip
printf '%s  %s\n' 8ec5dae7c940b81296529ac7bf8ef541bcf5be26c224e8d4f60bd4305465dc2d coordinates.zip | sha256sum --check
unzip -q coordinates.zip -d coordinate-reference
java -jar "$OMICS_JAR" rann nn2 --data coordinate-reference/human-all.tsv --k 6 --treetype kd --searchtype standard --eps 0 --out neighbors
java -jar "$OMICS_JAR" rann graph --data coordinate-reference/human-all.tsv --neighbors neighbors/neighbors.tsv --max-distance 250 --self drop --reciprocal collapse --out graph
```

For the full comparison, set `REPO` to the checkout, `OMICS_JAR` to the validated JAR, and `RANN_LIB` to a directory containing RANN 2.6.2. Run the following from a new private directory with Python 3, NumPy, h5py, PyArrow, R and its readxl/jsonlite packages available. Use new output paths. [Acquisition driver](../../../tools/literature/rann/study_fetch.py) · [Study comparison driver](../../../tools/literature/rann/study_compare.py)

```sh
drivers="$REPO/tools/literature/rann"
python3 "$drivers/study_fetch.py"
python3 "$drivers/study_prepare.py" --sources source --out panels --receipt coordinates.json
mkdir direct
for panel in human-all human-primary human-first-pass mouse-healthy; do
  for k in 6 7; do
    R_LIBS_USER="$RANN_LIB" Rscript --vanilla "$drivers/study_direct.R" "panels/$panel.tsv" "$k" "direct/$panel-$k.tsv"
  done
done
python3 "$drivers/study_run.py" --jar "$OMICS_JAR" --panels panels --lib262 "$RANN_LIB" --out packaged
python3 "$drivers/study_compare.py" --panels panels --direct direct --packaged packaged --out qualification.json
fig5=coordinate-reference/41586_2025_9807_MOESM13_ESM.xlsx
ed9=coordinate-reference/41586_2025_9807_MOESM21_ESM.xlsx
Rscript --vanilla "$drivers/study_reported.R" "$fig5" "$ed9" published.json
Rscript --vanilla "$drivers/study_figures.R" "$fig5" "$ed9" crosswalk.json
python3 "$drivers/study_graph_sensitivity.py" --jar "$OMICS_JAR" --panels panels --direct direct --packaged packaged --figure crosswalk.json --work sensitivity --out multiplicity.json
```
