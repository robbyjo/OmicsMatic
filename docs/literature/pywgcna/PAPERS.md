# P062 mouse hippocampal coexpression

P062 used PyWGCNA 2.2.1 to identify ten modules in excitatory neurons from the hippocampi of six mice. The study mapped module scores to excitatory clusters and displayed a gene dendrogram in Extended Data Fig. 5c,d. Clusters 5–9 were enriched in the three-month 5×FAD group and had elevated scores for the turquoise module. In an independent seven-month cortical cohort, the authors reported a firebrick module. These colors label modules in two separately fitted networks. [Article and Methods](https://doi.org/10.1038/s41586-026-10964-z) · [Versioned full text](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668712.1/PMC13668712.1.xml)

## Discovery mice and deposited data

Each GEO discovery sample represents one hippocampal library from one mouse. The 18 processed source files contain counts, feature identifiers and barcodes for the six untreated discovery libraries. Each matrix has 32,285 mouse gene-expression features. GEO lists an SRA record for each library. The other 12 libraries in the same series belong to a separate four-month CA1 experiment. The GEO data-processing field gives mm10-2020-A for the discovery cohort and GRCm39-2024-A for the four-month cohort. [GSE292137](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292137) · [Official sample metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE292nnn/GSE292137/soft/GSE292137_family.soft.gz) · [Verified source references](P062-REFERENCES.json)

| Cohort | GEO samples | Deposited count columns | Fig. 2a nuclei | Fig. 2b excitatory nuclei |
| --- | --- | ---: | ---: | ---: |
| Two-month 5×FAD | GSM8850983, GSM8850984 | 22,718 | 22,718 | 10,231 |
| Three-month wild type | GSM8850985, GSM8850986 | 23,217 | 23,217 | 9,069 |
| Three-month 5×FAD | GSM8850987, GSM8850988 | 36,035 | 33,623 | 14,044 |
| All six mice | | 81,970 | 79,558 | 33,344 |

The three-month 5×FAD deposit has 2,412 more barcodes than the paper’s all-cell analysis. The deposited matrices do not identify those barcodes or the authors’ 33,344 excitatory nuclei. Supplementary Fig. 1 shows inferred CA1, CA2 and CA3 identities and marker-based molecular annotations of excitatory clusters. It provides drawings and cluster labels but no complete barcode assignments or quantitative membership rules. Main Fig. 2 distinguishes dentate granule cells from the analyzed excitatory clusters. [Supplementary Fig. 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668712.1/41586_2026_10964_MOESM1_ESM.pdf)

**Historical module reconstruction is limited by missing fitted data.** The Extended Data Fig. 5 source workbook contains sheets for panels a, f, j and n. The main Fig. 2 source workbook contains panel h. Neither supplies the PyWGCNA fit, the full gene-to-module assignments, eigengenes or the clustering table for panels 5c,d. The Methods report Scanpy filtering, doublet removal, Pearson-residual preprocessing and SysVI integration. They cite a generic PyWGCNA Quick Start without specifying the expression layer, input observation unit, gene roster, soft threshold or tree-cut and merge settings used for the historical network. The separately reported MAGIC imputation concerns violin plots. [Extended Data Fig. 5 source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668712.1/41586_2026_10964_MOESM13_ESM.xlsx) · [Fig. 2 source workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668712.1/41586_2026_10964_MOESM5_ESM.xlsx) · [Quick Start cited in the Methods](https://github.com/mortazavilab/PyWGCNA/blob/main/tutorials/Quick_Start.ipynb)

Extended Data Fig. 5e–h uses 17,996 cortical excitatory nuclei from six seven-month mice in the independently published Zhou cohort. Its three wild-type samples are GSM4173504–GSM4173506 and its three 5×FAD samples are GSM4173510–GSM4173512. Panel l compares 5×FAD and Trem2-deficient 5×FAD mice in the same external series. These samples are outside the discovery matrix. [Zhou et al.](https://doi.org/10.1038/s41591-019-0695-9) · [Seven-month series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140510)

## Six-library computational qualification

The qualification uses one row per nucleus and records its mouse in a separate roster. Mice are the independent biological replicates. A transparent screen enriches for glutamatergic nuclei. It requires 200–8,000 detected genes, at most 5% mitochondrial UMIs, at least two Slc17a7 UMIs and zero detected Gad1 and Gad2 UMIs. These numerical marker cutoffs are qualification choices. The screen can retain dentate granule cells and is sensitive to dropout. It omits the historical doublet and SysVI steps. Its membership does not reproduce the deposited paper figures. [Mouse hippocampal cell-type markers](https://pmc.ncbi.nlm.nih.gov/articles/PMC12210849/) · [Selection and independent numerical check](P062-STUDY.json)

The count criteria retained 81,955 of 81,970 deposited nuclei. Of those, 13,857 passed the marker screen. The six libraries contributed 1,450, 1,445, 3,249, 2,512, 1,787 and 3,414 eligible nuclei in ascending GSM order. The qualification selects 128 per mouse by sorting SHA-256 hashes of the seed, library accession and barcode. It uses 768 of the 13,857 eligible nuclei. It retains each selected nucleus’s total UMI count over all features, then applies log1p to counts normalized to 10,000 UMIs per nucleus.

Variable-gene selection excludes the three screen markers and mitochondrial genes and requires detection in at least 5% of the selected nuclei from every mouse. Within each mouse the procedure assigns genes to 20 abundance bins and standardizes the variance-to-mean ratio in each bin. It averages these six standardized dispersions and selects the top 512 of 8,328 candidates, with ties broken by Ensembl ID. This makes gene selection independent of disease labels and deposited gene order. The expression header uses unique Ensembl IDs, and the feature roster carries the corresponding symbols. [Preparation program](../../../tools/literature/pywgcna/study_prepare.py) · [Independent replay](../../../tools/literature/pywgcna/study_check.py)

## Reproduce the input

Obtain the 18 original compressed assets from the URLs in the reference receipt or from the project reference custodian. Place them in one directory. Six wild-type files reuse the previous MAGIC reference generations. The additional archive contains the 12 files for the other four mice. The recorded generation was downloaded in full and all twelve member sizes and SHA-256 values matched the original downloads. The six retained wild-type generations were also read in full. The study process verified 630,000,475 original compressed bytes. [Reference inventory](P062-REFERENCES.json) · [Original wild-type storage evidence](../magic/STUDY-REFERENCES.json)

With Python, NumPy and SciPy installed, run the following commands from the project checkout. The qualification used NumPy 1.26.4 and SciPy 1.13.1. `--out` must name a new directory.

```sh
python tools/literature/pywgcna/study_prepare.py \
  --assets "$asset_dir" --reference-files docs/literature/pywgcna/P062-REFERENCES.json \
  --cell-filter marker --nuclei-per-mouse 128 --genes 512 --seed 20261212 --out "$study_output"
python tools/literature/pywgcna/study_check.py --assets "$asset_dir" --bounded "$study_output"
```

The output contains `expression.tsv`, `nuclei.tsv`, `features.tsv` and `selection.json`. The first column of the expression table is `sample`. Use `--cell-filter qc` to omit the marker gate or `--cell-filter none` to retain all deposited barcodes before sampling. Use `--nuclei-per-mouse 0` to retain the entire selected population and `--genes 0` to retain every original feature. Combining all three unrestricted settings produces a dense text export of 81,970 × 32,285 expression values and requires sufficient disk space. The historical paper did not provide a full input with those dimensions. [Original-cohort preparation](../../../tools/literature/pywgcna/study_prepare.py)

**If preparation stops, check the accession, file length and SHA-256 reported for the named asset.** Restore that exact generation or redownload its original GEO file and retry. If a gate retains fewer nuclei than requested, record the changed sampling choice when reducing the requested number. The private scientific input archive holds the bounded expression matrix and its nucleus and feature rosters. The project custodian holds its restore location. [Input and archive verification](P062-STUDY.json)
