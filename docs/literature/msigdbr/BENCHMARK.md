# Checking human gene-set retrieval against msigdbr 7.5.1

The native command reproduced all **4,331,807 membership rows across 32,880 gene sets** from the archived R release. All 15 fields, row order, missing values and duplicate identifiers agreed over 1,281,082,978 UTF-8 bytes. Seven more queries checked collection selection. Two invalid requests reproduced the original diagnostics and left no result file. [All ten comparisons](ORIGINAL-COMPARISON.json) · [Java command](NATIVE.md) · [Original msigdbr functions](https://github.com/cran/msigdbr/blob/7.5.1/R/functions.R)

| R query | Membership rows | Gene sets |
| --- | ---: | ---: |
| All human collections | 4,331,807 | 32,880 |
| H (Hallmark) | 8,209 | 50 |
| C8 (cell-type signatures) | 130,604 | 700 |
| C2 (curated sets) | 594,903 | 6,366 |
| C5 (ontology sets) | 1,424,471 | 15,473 |
| C5 / GO:BP, C5 / BP, or BP across collections | 721,379 in each query | 7,658 |

### Reproduce the comparison

1. Download the archived msigdbr 7.5.1 source. The benchmark ran the original R package on Linux with R 4.6.2, babelgene 21.4, dplyr 1.2.1, magrittr 2.0.5, rlang 1.2.0, tibble 3.3.1 and tidyselect 1.2.1. babelgene 21.4 was already released when msigdbr 7.5.1 was published. The human operation uses the package's human gene identifiers. [msigdbr archive](https://cran.r-project.org/src/contrib/Archive/msigdbr/msigdbr_7.5.1.tar.gz) · [babelgene archive](https://cran.r-project.org/src/contrib/Archive/babelgene/babelgene_21.4.tar.gz)
2. Set `R_LIBS_USER` to a writable private R library. Install the dependencies and the original packages. The expected SHA-256 for babelgene is `c0f91ec94312baff35116f328fe47a43a01518f72128635a0c19eab146bd65be`. The expected SHA-256 for msigdbr is `dc30487bdf3594425ae9faec1ca0d7d0cd7278f4f177689133f92880e74acaca`. The reference exporter needs only base R and the original msigdbr archive.
3. With a Java 21 JAR at `$JAR`, Python 3.11 or later, and an existing private directory at `$WORK`, run the following commands from the project root. Each output directory must be new.

```sh
R CMD INSTALL --library="$R_LIBS_USER" babelgene_21.4.tar.gz
R CMD INSTALL --library="$R_LIBS_USER" msigdbr_7.5.1.tar.gz
Rscript --vanilla tools/literature/msigdbr/export_7_5_1.R msigdbr_7.5.1.tar.gz "$WORK/bundle"
LC_COLLATE=C Rscript --vanilla tools/literature/msigdbr/original_human.R "$WORK/original"
python3 tools/literature/msigdbr/compare_human.py --jar "$JAR" --bundle "$WORK/bundle" --original "$WORK/original" --out "$WORK/comparison"
```

**Warnings and required action.** The command reproduces human membership retrieval. Downstream enrichment statistics require the study's ranked genes, gene identifiers, software and settings. P032 selected gene symbols. P092 selected Entrez IDs. Keep each study's identifier column when preparing its enrichment input. The complete database includes collections with additional terms. Obtain the intact source from the official archive. The reusable H and C8 tables include attribution and restore commands for their exact GCS generations. [Terms and attribution](ATTRIBUTION.md) · [Reference receipt](PUBLIC-REFERENCES.json)
