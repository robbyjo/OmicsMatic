# Giotto 4.0.5 expression preparation

**Choose a profile explicitly.** The [R014 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364664/) and its public human marrow scripts use different thresholds. The table lists the minimum cells per gene, minimum genes per cell or spot, library size factor and Giotto statistics layer. Detection means at least one raw count.

| Profile | Cells | Genes | Factor | Statistics | Evidence |
| --- | ---: | ---: | ---: | --- | --- |
| `marrow-script` | 100 | 200 | 6,000 | Raw | [Adult bone marrow scRNA script](https://github.com/xhNorthwestern/Spatial-biology-of-hematopoiesis/blob/ce5ab17641211505c12c97da6f0b779006d73f5b/Human%20bone%20marrow%20Sc-RNA%20sequencing%20data%20analysis.R) uses Giotto’s default minimum cells. No mitochondrial filter. |
| `scrna-paper` | 50 | 500 | 6,000 | Normalized | Methods specify a 15% mitochondrial ceiling. Check the layer and feature list below. |
| `visium-script` | 20 | 70 | 6,000 | Normalized | [Normal marrow Visium script](https://github.com/xhNorthwestern/Spatial-biology-of-hematopoiesis/blob/ce5ab17641211505c12c97da6f0b779006d73f5b/Human%20normal%20BM%20visium%20analysis.R) for NMB21-141C1 |
| `visium-paper` | 50 | 1,000 | 6,000 | Normalized | Visium methods |
| `xenium` | 3 | 5 | 5,000 | Raw | [Normal marrow Xenium script](https://github.com/xhNorthwestern/Spatial-biology-of-hematopoiesis/blob/ce5ab17641211505c12c97da6f0b779006d73f5b/Human%20normal%20bone%20marrow%20Xenium%20analysis.R) and Xenium methods |

For the two paper-only profiles, normalized summary statistics follow the Giotto default. The article does not specify that layer.

## Run

Use a prepared raw count matrix in tab-separated text, optionally compressed with gzip. The first header must be `GENE` followed by unique cell or spot IDs. Use one unique gene ID per row and nonnegative integer counts. Use only in-tissue spots for Visium and a cell-level RNA matrix for Xenium. The Java command does not read spatial images, construct boundaries or assign transcripts to cells.

```
java -jar omicsmatic-<version>.jar giotto prepare --profile marrow-script --counts GSM3943045_Adult-Bone-Marrow1_dge.txt.gz --out bm
java -jar omicsmatic-<version>.jar giotto prepare --profile scrna-paper --counts cells.tsv --mito mt.txt --mito-layer raw --out paper
```

For `scrna-paper`, supply curated mitochondrial IDs in the same naming system as the count matrix, one per line without a header. Choose `--mito-layer raw` or `--mito-layer normalized` explicitly. The paper gives no list or layer. The difference matters. In the synthetic comparison, the raw layer kept 96 cells and the normalized layer kept 108.

## Interpret results

1. Read `feature-filter.tsv` and `cell-filter.tsv`. Giotto filters genes first and then counts detected genes per cell among retained genes. It does not repeat the gene filter after dropping cells.
2. `normalized.tsv` contains log₂(1 + count ÷ retained library total × factor). `scaled.tsv` applies sample standardization across cells per feature and then across features per cell. A constant row can make all scaled values undefined. Preserve NaN and investigate before dimensionality reduction. Dense output grows with retained genes times cells.
3. The paper scRNA profile computes the mitochondrial share among retained genes after normalization and scaling, using the specified measurement layer. It rounds percentages to two decimals before excluding values above 15%. It does not rerun scaling. One matching mitochondrial feature can be summed directly in Java. For a dense R matrix, Giotto’s single-row subset can lose dimensions.
4. `features.tsv` and `cells.tsv` report Giotto feature and cell summaries for the retained population. The feature detected mean uses only positive observations. An empty detected set yields NaN. The scope ends before variable-feature selection, PCA, neighbor construction, Leiden clustering and marker tests.

**If a run stops**, read `WARNINGS.md` and `analysis-status.json`. SKIP3 means restore the required matrix or feature list, or skip the analysis if unavailable. FAIL2 means correct the reported input, threshold mismatch or execution problem. Retry with a new output directory. Neither failure publishes partial tables.

## Reference comparison

The [public GEO matrix](https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3943nnn/GSM3943045/suppl/GSM3943045_Adult-Bone-Marrow1_dge.txt.gz) contains 17,396 genes and 10,000 cells. The released marrow script settings retained 3,027 genes and 2,904 cells. All identifiers and 17,604,663 numerical values agreed with the original R calculations. The largest absolute difference was below 0.000000000001. Other profiles were compared on synthetic data.

[verify.py](giotto/verify.py) checks the source hashes before loading [Giotto 4.0.5](https://github.com/giotto-suite/Giotto/blob/9e2b03b4f1b085f93258c83a6e132fb2d775f8d3/R/auxiliary_giotto.R) and [GiottoClass 0.2.4](https://github.com/giotto-suite/GiottoClass/blob/9039f910a72c7edf95c6c5ccc0dd3a37053c79c9/R/flex_functions.R). The comparison uses the original filter, normalization, scaling, mitochondrial percentage and statistics functions with simple matrix storage replacing Giotto’s object accessors. The package commit and GiottoClass version from the study are unknown. The check used R 4.6.1 with matrixStats 1.6.0 and data.table 1.18.6.1. The article reports R 4.3.3. The check covers numerical processing on a dense matrix.

Put both linked R sources in one folder with their original names. Use Python 3.11 or newer and an R library containing matrixStats and data.table. Omit `--marrow` to run synthetic checks only.

```
python docs/literature/giotto/verify.py --source R-files --rlib R-library --jar omicsmatic-<version>.jar --marrow GSM3943045_Adult-Bone-Marrow1_dge.txt.gz --out checked.json
```
