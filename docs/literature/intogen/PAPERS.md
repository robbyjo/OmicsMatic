# IntOGen in two cancer genomics studies

The 250-article source audit found two studies that name IntOGen. A third, P036, cites the published driver compendium when describing mutation frequencies used to select regions for a 30-gene sequencing panel. P084 cites it in an introductory example. The audit records each reference and the exact analysis paragraphs. [Archived source audit](PAPERS-SOURCE-ROLES.json)

## P042 · Breast cancer driver discovery and external recurrence

The authors report running IntOGen v2023 on 1,364 breast cancer genomes. Their seven methods were dNdScv, OncodriveFML, OncodriveCLUSTL, CBaSE, MutPanning, HotMaps3D and smRegions. They describe selecting each method’s top 100 genes, weighting methods by enrichment for tier 1/2 Cancer Gene Census genes, combining ranks by Schulze voting and combining significance by weighted Stouffer analysis. They also describe classifying genes with `(wmis − wnon) / √2` above or below 0.1. Exactly 0.1 is unspecified. [Paper and methods](https://doi.org/10.1038/s41586-025-09812-3)

**The primary seven-method refit was skipped.** The released v2023 combination entry point uses the strict top-40 parser default and a rank-depth constant of 40. The study repository contains figure code and example subsets. Its oncoprint script expects a local `drivers/merged.tsv`. The 47-entry source tree does not provide that table, the seven full method tables, fitted weights or an override implementing the paper’s top 100. For an exact primary rerun, obtain those files, its implementation of the stated rank cutoff and the historical annotation release from the authors. WGS CRAM access is controlled through EGA. [Study code](https://github.com/RyulKim-Inocras/breast_cancer/tree/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe) · [IntOGen v2023 source](https://github.com/bbglab/intogen-plus/tree/ac28bb1326985aa49103914ef3c6b8474e063d89/combination/intogen_combination) · [EGA dataset](https://ega-archive.org/datasets/EGAD50000001994)

The **external recurrence annotation** can be tested directly. Supplementary Table 11 identifies 14 breast cancer cohorts with sample sizes. Figure 1 prints a count for every one of the 41 genes. Positional extraction pairs each rotated gene label with the integer in the same column. The 20 September 2024 archive matches **all 41 counts and all 14 cohort names and sizes**. This fingerprint identifies a compatible external database snapshot. The paper specifies v2023 for the primary driver software. Using the 31 May 2023 database with the exact 14 requested identifiers selects 13 cohorts and matches 14 of 41 counts. Its Hartwig cohort has 800 samples and a 2020 identifier. The reported 2023 Hartwig cohort has 826 samples. [Figure 1](https://www.nature.com/articles/s41586-025-09812-3/figures/1) · [Supplementary tables, ST11](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/41586_2025_9812_MOESM3_ESM.xlsx) · [IntOGen releases](https://www.intogen.org/download)

The paper calls four candidates novel. Figure 1’s affected-case bars, measured against the five vector axis ticks, round to the reported counts for RREB1 (26), BCL11B (23), RAF1 (5) and SPECC1 (5). These four plus PTPRT and FOXO3 have zero in the plotted 14-cohort recurrence row. External absence alone therefore does not recover the authors’ novelty annotation. The bar/paragraph check is an independent reading of two reported quantities within the same paper. [Figure 1 and article text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/)

## P169 · Colorectal driver annotation of 208 prioritized genes

The authors queried the 1 February 2020 IntOGen catalog for pre-existing colorectal driver calls. Their Figure 4 source file contains 208 distinct gene symbols under `genename`. The text lists BCL9L, CDH1, SMAD3, SOX9, TBX3 and TCF7L2 as six established colorectal drivers. [Study methods](https://doi.org/10.1038/s41588-024-01900-w) · [Figure 4 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525171.1/41588_2024_1900_MOESM7_ESM.txt)

**Five of the six named genes reproduce.** The 2020 cohort disease code is `COREAD`. The literal filter `COADREAD` returns no cohorts. `TCGA_WXS_COADREAD` is the name of one included cohort. All seven `COREAD` cohorts together have 147 driver rows for 72 genes. Fifteen rows intersect the published target list. BCL9L, SMAD3 and SOX9 each occur in three cohorts, TBX3 in one and TCF7L2 in five. The TCGA cohort alone recovers these same five genes among its 45 driver calls. CDH1 occurs in Figure 4 and in the compendium for other cancers. Its colorectal driver count is zero in both the filtered and unfiltered 2020 tables. Resolving the sixth requires the authors’ historical lookup or additional evidence for CDH1. [Original legacy release](https://www.intogen.org/legacy/download?file=IntOGen-Drivers-20200201.zip) · [Current serving archive of that release](https://www.intogen.org/download?file=IntOGen-Drivers-20200201.zip)

The contemporaneous archive’s driver table retains February 2020 ZIP-entry timestamps. The current serving copy contains March 2026 driver and README timestamps and a revised set of annotation columns. The cohort archive is byte-identical from both endpoints. Each driver archive independently yields the same colorectal membership. The comparison checks each query, including the absent genes, alongside every selected cohort and driver output field in original order. [Full comparison](STUDY-COMPARISON.json)

## Restore and repeat

Use Python with `openpyxl`, Poppler `pdftotext`/`pdftocairo`, the project JAR and a destination with access to the reference bucket. The restore command verifies every generation, size and SHA-256. It fetches the complete P042 workbook directly from the publisher into the chosen private directory and checks its SHA-256. Only ST11 is needed for the analysis. The workbook also contains individual clinical data and germline findings. [Reference manifest](STUDY-REFERENCES.json)

```sh
python tools/literature/intogen/study_references.py --references "$STUDY_DIR/references" \
  --restore docs/literature/intogen/STUDY-REFERENCES.json
python tools/literature/intogen/study_compare.py --references "$STUDY_DIR/references" \
  --jar "$OMICS_JAR" --out "$STUDY_DIR/new-comparison"
```

The driver runs eight separate `intogen lookup` commands, writes the full queried rows to the chosen study directory and produces the aggregate `STUDY-COMPARISON.json`. A zero-cohort selection is recorded explicitly. To check the original 250 archived JATS files, run `study_sources.py --xml-cache "$XML_CACHE"`. [Comparison script](../../../tools/literature/intogen/study_compare.py) · [Source audit script](../../../tools/literature/intogen/study_sources.py)
