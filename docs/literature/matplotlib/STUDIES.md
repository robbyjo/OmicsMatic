# Matplotlib study comparisons

The original Matplotlib releases reproduced the coordinates for two published human studies, with 87 biomarker bars in the UK Biobank and 12,965 fetal-kidney gene points. Independent measurements of the published PDF figures also agreed closely with the source tables. The [results](STUDY-RESULTS.json) retain the original figure discrepancies, omitted points and rendering settings. The [source inventory](STUDY-SOURCES.json) gives the exact files and versions.

## P250 · Feature importance in three diseases

Figure 4b of the MILTON study compares time-agnostic feature importance scores across European, South Asian and African ancestry groups. The authors released a dedicated workbook. Sheet `4b` contains nine aggregate disease-by-ancestry rows, 67 biomarkers and the disease and time-model fields. We matched the printed feature labels to the worksheet and used the published ordering for type 1 diabetes (E10), chronic renal failure (N18) and congestive heart failure (I50.0). The paper lists Matplotlib 3.8.0 for analysis and visualization. The release has a general plotting module. We found no figure-specific script that identifies which plotting call produced Figure 4b. [Figure 4 and caption](https://pmc.ncbi.nlm.nih.gov/articles/PMC11390475/#Fig4) · [Source data, Figure 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11390475.1/41588_2024_1898_MOESM7_ESM.xlsx) · [MILTON release](https://zenodo.org/records/13134143)

| Panel | Printed features | Ancestry bars | Positive-width rectangles in the PDF | Largest absolute difference in importance, measured from the printed axis |
|---|---:|---:|---:|---:|
| E10 | 9 | 27 | 27 | 0.00000734 |
| N18 | 10 | 30 | 30 | 0.000868 |
| I50.0 | 10 | 30 | 28 | 0.00000390 |

Two I50.0 entries for forced expiratory volume (FEV1) have importance exactly zero in the source table and no positive-width rectangle in the published panel. In N18 the largest difference concerns European-ancestry cystatin C, with 0.291339 in the workbook and 0.292207 from the original PDF path. The N18 axis has unevenly spaced intermediate tick marks. Each panel’s calibration uses the printed zero and last numbered tick, independently of all bar values. The result file includes the measured tick coordinates and all 87 comparisons. [Published PDF, physical page 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC11390475.1/PMC11390475.1.pdf#page=6)

The packaged `render-original` command and a separate stock Matplotlib 3.8.0 `Axes.barh` calculation agreed exactly on every width, baseline and group center. The three color keys agreed with the corresponding printed vector paths. The test includes the two actual zero values. It uses published model scores. Fitting MILTON on individual UK Biobank records would require separately authorized data.

## P161 · Gestational-age effects in fetal kidney

The article reports PyDESeq2 0.4.4 for age-dependent analysis of pseudobulk cell populations and Matplotlib 3.6.3 for plotting. The V1.1 figure script asks seaborn to draw `log2FoldChange` against `−log10(padj)`. It uses Matplotlib for the axes, dashed reference lines at zero effect and y=2, selected gene-label anchors and title. A different script uses `plt.plot` to overlay four pyGAM curves for the loop of Henle, proximal tubule, distal convoluted tubule and podocyte lineages. The latter curves require processed input data beyond the reported gene tables. [Study Methods](https://doi.org/10.1038/s41588-026-02665-0) · [Endothelial plotting code](https://github.com/jlevins2010/Fetal_atlas/blob/eba46c75fd46ab1d19611f07516253f643cab0e2/F_pseudo_bulk/gAgeDEseq.py#L506-L527) · [Four fitted lines](https://github.com/jlevins2010/Fetal_atlas/blob/eba46c75fd46ab1d19611f07516253f643cab0e2/N_Downstream_ligand/FetalProject_s11_analyze_ligand_score_pyGAM.py#L180-L183)

Supplementary Table 9 contains 16,083 endothelial genes. An adjusted P value is available for 12,965, with 100 below 0.01. All nine genes selected for annotation in the authors’ source have finite values. The other 3,118 rows lack a reported adjusted P value. The proximal-tubule sheet has 16,462 genes and entirely omits the adjusted-P column. Its released effect and raw P values alone cannot establish the historical y coordinates. [Published supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447095.1/41588_2026_2665_MOESM4_ESM.xlsx)

We extracted all 12,965 finite coordinates from Matplotlib 3.6.3 using the original script’s seaborn scatter call. The largest difference between that reference and the packaged scatter was 1.78 × 10⁻¹⁵ across the two axes. Seaborn 0.11.2 was our explicit comparison edition. The paper reports only the Matplotlib edition for this step. The packaged scatter reproduces point data. The direct source-style check also verified nine label anchors and the two reference-line values. Final label placement depends on adjustText.

Supplementary Figure 2c on physical PDF page 3 contains a raster image of the plotted points. Two printed x-axis ticks and two y-axis ticks calibrated its native 1,543 × 1,841 pixel image. For seven isolated named gene markers, every measured center lay within 1.51 pixels of the position predicted by its released effect and adjusted P. EMCN and PET100 lie among overlapping near-baseline points, so their individual dots were not assigned an image coordinate. The supplement caption calls the volcano panel “d”. The graphic labels it “c”. [Supplementary Figure 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447095.1/41588_2026_2665_MOESM1_ESM.pdf#page=3)

## Reproduction

Set `TOOLS` to this checkout’s `tools/literature` directory. Put the two publisher workbooks in `DATA` as `P250-fig4.xlsx` and `P161-tables.xlsx`, and the corresponding article and supplement PDFs there as `P250.pdf` and `P161-supp.pdf`. The P161 workbook also contains a mixed sample-information sheet. The helper reads only the two named gene tables. Use a fresh private output directory. The source inventory contains checksums and the reusable reference generation.

```sh
python3 "$TOOLS/matplotlib_study_tables.py" "$DATA" "$WORK/tables"
python3 "$TOOLS/matplotlib_study_figures.py" "$DATA" "$WORK/tables" "$WORK/print-checks.json"
python3 "$TOOLS/matplotlib_study_check.py" "$WORK/tables" "$JAR" "$PY_MPL_380" "$PY_MPL_363_SEABORN" "$WORK/qualified"
```

The table and comparison drivers require Python 3.11 or newer. The PDF reader uses numpy and pypdfium2 (checked with 5.13.0). The bar oracle requires Matplotlib 3.8.0 and numpy. The volcano oracle uses Matplotlib 3.6.3, pandas, numpy and seaborn 0.11.2.

## Additional catalog evidence

All 250 immutable article XML files were checked for Matplotlib, pyplot and pylab. Eight papers name the package in 12 body paragraphs. The nine previously reviewed rolling supplements had no additional matches. P011 contributes a ninth paper through released code that creates axes, marks genomic intervals, builds legends and saves figures. The separate review of ten previously pinned analysis scripts and notebooks found direct figure calls in P100, R008 and R020, bringing the catalog total to 12 papers. [Script review and line spans](CATALOG-AUDIT.json) [Complete source locators](STUDY-SOURCES.json) · [P011 deposited code](https://doi.org/10.5281/zenodo.21725678)

| Paper | Reported version | Plot attribution and scope |
|---|---|---|
| P009 | 3.5.1 | Mouse brain ageing study. Software listed for general analysis and plotting. |
| P062 | 3.9.2 | Software inventory for the Alzheimer’s study. The primary passage does not identify a specific Matplotlib panel. |
| P072 | 3.5.1 | Parkinson’s disease GWAS attributes forest and QQ plots to seaborn and Matplotlib jointly. Public full-summary and restricted-cohort QQ figures are distinguished in the earlier comparison. [Parkinson’s figure evidence](../seaborn/PAPERS.md#p072--multi-ancestry-parkinsons-disease-meta-analysis) |
| P098 | 3.9.2 | The chromatin-enrichment Methods credit Matplotlib for visualizations in that analysis. |
| P157 | 3.3.4 | Blood eQTL and pQTL analysis lists the plotting package. Its paper-specific discovery-curve comparison has a separate project operation. |
| P161 | 3.6.3 | Pseudobulk differential gene expression and fitted trajectories, as described above. |
| P250 | 3.8.0 | Analysis and visualization inventory and released disease-level feature scores, as described above. |
| R025 | 3.8.4 | Human thymus atlas lists Matplotlib for analysis and visualization. Its developmental concordance plot has a separate project operation. |
