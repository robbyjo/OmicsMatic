# Ranked enrichment plots and label extraction

Use the native Java `enrichment-tools gseaplot` command to draw a term from an existing ranked result. The separate `str-extract` command extracts the first matching text from a column. Both commands run without R. Use Java 17 or later, UTF-8 tab-separated files and a fresh output directory for each operation.

**P032 limits.** The [authors’ scripts and tables](https://zenodo.org/records/13924126) include the reported scores and example labels. The two published curves remain unverified. [Review the study inputs](#p032-study-inputs) before using any plotted results.

## Draw a ranked enrichment plot

```sh
java -jar omicsmatic.jar enrichment-tools gseaplot --ranking ranking.tsv --memberships memberships.tsv --term TERM_ID --results results.tsv --by all --title "Ranked enrichment" --out plot
```

| Option | Required data |
| --- | --- |
| `--ranking` | Columns `gene`, `statistic` with unique names and finite statistics in descending order. Preserve the exact order of ties. |
| `--memberships` | Columns `term`, `gene` with the full original set membership. The intersection uses exact identifiers. The command reports repeated or unranked members. |
| `--term` | One exact identifier, matched in both the membership and result tables. |
| `--results` | Columns `ID`, `enrichmentScore` from the R result or `term`, `enrichment_score` from the existing native score command. Use `--condition NAME` to select one unique record from a table with a `condition` column. |
| `--reported-es` | Supply the raw enrichment score directly in place of `--results`. The normalized score (NES) has a different meaning. |
| `--exponent` | Use the value from the original calculation. The default is 1. Zero gives an unweighted walk. |

Open `plot.svg` in a browser. Use `--by preranked` for the hit metrics alone or `--by runningScore` for the curve alone. The default `all` stacks them. In `curve.tsv`, each row gives a one-based rank, gene, statistic, hit flag, running score and tick bounds. In `summary.tsv` compare the computed ES with the supplied ES.

The running score subtracts the cumulative fraction of misses from the cumulative normalized hit weight. Each hit contributes the absolute statistic raised to the exponent before normalization. With equal absolute extrema the negative score wins. The dashed marker uses the first point closest to the **reported** ES, which can be a miss. The tick half-height is one twentieth of the score range. The command calculates no P values or normalized scores. Rows with tied statistics, near-equal extrema or near-equal distances to the reported ES deserve special attention when changing platforms.

## Extract one match per row

```sh
java -jar omicsmatic.jar enrichment-tools str-extract --input samples.tsv --column label --pattern '[^-]+' --out labels
```

The [stringr extraction rule](https://stringr.tidyverse.org/reference/str_extract.html) returns the first complete match. The study pattern matches the first nonempty run of characters other than ASCII hyphen. For example, `--ABC-D` yields `ABC`. An empty field or a field of only hyphens has no match. The single repeated character class can also use ranges such as `[A-Za-z0-9_]+`. Put a literal hyphen first or last. Alternatively use `--fixed LITERAL` for case-sensitive literal text. Unsupported expression syntax fails validation.

Read `labels.tsv` for the one-based data row, original value, match and `matched` flag. False means no match. Only `--na-value TOKEN` designates a missing value, recorded with `NA` in the flag column. Spaces and Unicode characters are preserved. The supported subset uses no general regex engine.

## P032 study inputs

[The Nature article](https://doi.org/10.1038/s41586-024-08314-y) and [the released analysis code](https://zenodo.org/records/13924126) support separate uses of these two tools. Download the two ZIP files and run the [offline audit](../../tools/literature/gseaplot/study.py) from the repository root with Python 3.11 or later.

```sh
python3 tools/literature/gseaplot/study.py --tables data_tables.zip --scripts Statistical_analyses.zip --out study
java -jar omicsmatic.jar enrichment-tools str-extract --input study/labels.tsv --column label --pattern '[^-]+' --out extracted
```

Script 02 uses stringr on six condition labels. All six extracted values matched the original R call. Script 10 draws both panels for `MYC_UP.V1_UP` in two conditions. The audit verifies all 573 S18 rows covering 525 distinct terms. It writes the two reported raw scores in `study/reported.tsv` and the evidence and limitations in `study/study.json`.

| Condition | Excel row | Set size | Distinct leading-edge tokens | Reported ES | S18 rank |
| --- | ---: | ---: | ---: | ---: | ---: |
| Resting | 44 | 159 | 92 | −0.5169806995 | 3,485 |
| Stimulated | 442 | 161 | 104 | −0.4689928310 | 9,327 |

**Before recreating the plots**, recover the saved GSEA objects or the complete original fold-change rankings and exact gene-set release. Script 10 sorts the complete nonmissing log2 fold changes, naming them by gene. S6 omits nonsignificant genes. S18 includes only the leading edge, and eleven rows have repeated tokens in that field. Its rank column cannot locate the plot marker without the complete running curve. After restoring the correct data, supply the corresponding ranking and memberships and select `--term MYC_UP.V1_UP --results study/reported.tsv --condition Resting` or `Stimulated`. Check the intersection size against the table.

### Other roles from the archive

The [catalog](catalog-20261223/tool-uses.tsv) records twelve additional script roles with file and line anchors. These counts include operations beyond the current CLI coverage.

| Role | Scope available here |
| --- | --- |
| Visualization and text parsing | Native enrichplot panels and stringr extraction as described above. General ggrepel label placement remains unverified. |
| Transformation and batch adjustment | See [DESeq2 VST](deseq2-vst.md) and [limma batch removal](limma-batch.md). The archived plotPCA and BiocParallel MulticoreParam runs remain unverified. |
| Import and reshaping | The existing table tools include text import, renaming and pivoting. Check type inference and ordering before comparing to readxl, readr, dplyr and tidyr. The complete filtering expressions and tibble row-name conversion remain unverified. |
| Annotation | [Native GTF import](gtf-import.md) matches P032’s GENCODE v41 gene lookup. Its separate GEO control keeps all RNA libraries. The full differential results are still needed for the historical plot. |

## Verification and troubleshooting

The [comparison helper](../../tools/literature/gseaplot/verify.py) requires Python 3.11 or later and R with stringr 1.6.0 and ggplot2. The validation used R 4.6.1 and ggplot2 4.0.3. It checks the five release file hashes before executing the [R comparison](../../tools/literature/gseaplot/reference.R). Replace `--download` with `--sources DIRECTORY` for offline use. The local filenames, versioned URLs and hashes appear in the [validation record](gseaplot/RESULTS.json). Omit `--labels` to run only the independent controls.

```sh
python3 tools/literature/gseaplot/verify.py --jar omicsmatic.jar --download --labels study/labels.tsv --out checks
```

The reference calls the released [DOSE scoring function](https://github.com/bioc/DOSE/blob/f2882c1bf60496619a3ff40b434ade673ee0c460/R/gsea.R) and [enrichplot panel functions](https://github.com/bioc/enrichplot/blob/ae4470158b2c3e423ef997cb2b7e2ae423ac5b01/R/gseaplot.R) using a minimal R object. The checks build each panel separately and compare data, positions and markers. They do not check pixel identity or the original aplot layout. These release-era versions are controls. The scripts omit both exact releases. Older ggplot2 aesthetics in the released functions produce deprecation warnings.

* **SKIP3** means a required file or runtime is unavailable. Restore the named file, or install the comparison packages where permitted. Leave the dependent check skipped if installation is prohibited.
* **FAIL2** means input or validation failed. Check the schema, identifiers, ranking order, score type, exponent, missing values and output path. A term must contain a positive hit weight and leave at least one miss. Retry in a new directory.
* **Completed with warnings** requires review of `WARNINGS.md`, `analysis-status.json` and `manifest.yaml`. Check the intersection, ties and any discrepancy between reported and computed scores. For failed or skipped operations never use partial output. Check the terminal when the destination could not be created.
