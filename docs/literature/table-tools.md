# Import and reshape summary tables

Use `table-tools` for quoted, tab-separated tables with a header. The native Java commands join, rename, bind, reshape and summarize existing measurements. Only `import` needs R. Use a new directory for each run. The examples use `omicsmatic.jar` as the package filename.

**Check the exit code and read WARNINGS.md when present.**

* **SKIP3** means the requested analysis did not run. Restore the input file, point `--rscript` to an installed Rscript executable, or install the named R package if permitted. Leave that analysis skipped while its prerequisite is unavailable.
* **FAIL2** means an option, file, reader or calculation failed. Review the reported column, key relationship, worksheet or value. Correct the problem and retry in a fresh output directory.
* A successful run writes `table.tsv`, `analysis-status.json` and `manifest.yaml`. Check warnings even on success. A failed or skipped analysis produces no result table.

## Import an existing table

```sh
java -jar omicsmatic.jar table-tools import --reader readxl --input study.xlsx --sheet "Table S7" --skip 5 --out measurements
java -jar omicsmatic.jar table-tools import --reader readr --input counts.tsv --out counts
java -jar omicsmatic.jar table-tools import --reader data.table --input totals.csv --delimiter comma --out totals
```

These adapters use the actual [readxl](https://readxl.tidyverse.org/reference/read_excel.html), [readr](https://readr.tidyverse.org/reference/read_delim.html) or [data.table](https://rdatatable.gitlab.io/data.table/reference/fread.html) reader. Install only the package you need in the R library visible to Rscript. For example, run `install.packages("readxl")` in R if installation is allowed. The import command records the package and R versions. It does not install software at run time. Set `--timeout` in seconds, default 300.

The default Excel worksheet is the first one. Supply a sheet **name** to select another. For delimited files choose `tab` (default) or `comma`. `--skip` defaults to zero. Columns are read as text. Inspect blank cells, dates and display-only number formatting after Excel conversion. Excel may already have discarded leading zeroes. The readers have different empty-cell and quoted-field conventions.

For native commands the literal field `NA` denotes a missing value, including when quoted. An empty string remains distinct. Check that `NA` is not a real identifier. Text matching preserves case, leading zeroes and whitespace. Headers must be unique and nonblank. Specify column lists by name, separated by commas. Rename columns containing a literal comma before using them as selectors. Tables must fit available Java memory.

## Join, rename and stack

```sh
java -jar omicsmatic.jar table-tools join --input stats.tsv --second key.tsv --by cluster --right-by biosample --type left --relationship many-to-one --out enriched
java -jar omicsmatic.jar table-tools join --input stats.tsv --second key.tsv --by cluster --right-by biosample --type anti --out unmatched
java -jar omicsmatic.jar table-tools rename --input totals/table.tsv --columns chrom,type --to chr,COPY_CHANGE --out renamed
java -jar omicsmatic.jar table-tools bind --input first.tsv --second second.tsv --id-col source --labels first,second --out combined
```

`join` matches keys by name or by the ordered pairs in `--by` and `--right-by`. The default left join retains each left row, expanding matches in right-table order. Choose `inner`, `right`, `full`, `semi` or `anti` to change which rows are retained. Unmatched right rows are appended for right and full joins. Key columns use left names. Shared non-key names get `.x` and `.y` suffixes. Resolve remaining name collisions explicitly. By default missing keys match each other. Use `--na-matches never` to prevent that.

For [dplyr-style joins](https://dplyr.tidyverse.org/reference/mutate-joins.html), verify the expected relationship. `many-to-one` means each left row may match at most one right row. `one-to-many` reverses that constraint. `one-to-one` enforces both. The default `warn` reports unexpected many-to-many expansion for mutating joins. Select `many-to-many` only if you intend all matches. Semi and anti joins filter the left table without multiplying its rows.

`rename` applies the requested replacements simultaneously in the original column positions. `bind` aligns columns by name, appending rows in file order. Use `--fill true` to accept different column sets and fill absent fields with `NA`. With `--id-col`, default source labels are 1 and 2. To alternate corresponding rows from equal-length tables choose `--order alternate`. This is a positional operation, so check the key order first. The [data.table comparison](https://rdatatable.gitlab.io/data.table/reference/rbindlist.html) uses explicit name matching.

## Reshape and summarize

```sh
java -jar omicsmatic.jar table-tools wider --input measurements/table.tsv --names-from metric --values-from value --out wide
java -jar omicsmatic.jar table-tools longer --input wide/table.tsv --columns n_genes_with_enh,n_enh_gene_links --names-to metric --values-to value --out two-metrics
java -jar omicsmatic.jar table-tools wider --input counts.tsv --names-from group --values-from frequency,n --out frequencies
java -jar omicsmatic.jar table-tools stats --input wide/table.tsv --axis columns --columns n_genes_with_enh,n_enh_gene_links --out column-stats
```

* [Longer](https://tidyr.tidyverse.org/reference/pivot_longer.html) retains every unselected column as an identifier. Each input row yields the selected values in the order supplied. Choose `--vary slowest` to keep each measurement column together, as in `reshape2::melt`. Use `--drop-na true` to omit missing measurements.
* [Wider](https://tidyr.tidyverse.org/reference/pivot_wider.html) preserves first-seen row and column order. Provide `--id-cols` to specify a subset of identifiers. Multiple value columns produce names such as `frequency_first`, `frequency_second`, `n_first` and `n_second`. Duplicate cells fail by default. Choose `--aggregate count`, `sum` or `mean` only after reviewing duplicates. Count includes missing values. Sum and mean propagate them. `--fill` applies to absent combinations only.
* `stats` defaults to rows. Give `--id` to retain supplied row labels. For columns, each selected name identifies a result. Output includes present and missing counts, mean, median, sample variance, standard deviation, MAD scaled by 1.4826 and R type 7 quartiles. Missing measurements propagate unless `--na-rm true` is set. Undefined results use `NA`. Compare measurements with compatible units. Use the [matrixStats reference](https://cran.r-project.org/package=matrixStats) for the package conventions.

## Evidence and scope

[Verification code](table-tools/verify.py) compares 37 results against an [independent R script](table-tools/reference.R). This includes 9,993 data rows across the outputs, or 60,409 cells. Names, text, order, missingness and row counts are checked exactly. The maximum scaled numerical difference was below 5 × 10⁻¹⁵ using absolute error divided by the larger of one and the absolute reference value.

| Study | Checked operation | Limits |
| --- | --- | --- |
| [P153 released code](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/5.Prediction_Properties/plot_stats_across_cell_types.R#L102-L106) and [long table step](https://github.com/anderssonlab/scE2G_analysis/blob/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/5.Prediction_Properties/plot_stats_across_cell_types.R#L165-L169) | [Table S7](https://doi.org/10.1038/s41588-026-02695-8) has 1,368 rows. Widening yields 114 rows with 12 measures. Pivoting back recovers every row in order. We also checked joins to S6, column statistics and 684 paired summaries. | The authors' private key file was unavailable. Of 62 S6 and 57 S7 labels, 52 match exactly, ten occur only in S6 and five only in S7. The test preserves all spellings. It does not assert that similarly named entries are equivalent. |
| [R043](https://github.com/andersonlab/IBDVerse-sc-eQTL-code/blob/da2d09ca13e3c468807719877d899327518b0522/qtl_plot/helper_functions.R#L56-L60) | The three published text files contribute 367, 227 and 301 rows in IBD, UC and CD order. All 895 source labels and rows were checked. | A separate fixture checks the [two-value pivot](https://github.com/andersonlab/IBDVerse-sc-eQTL-code/blob/da2d09ca13e3c468807719877d899327518b0522/qtl_plot/read_colocs.R#L140-L141). |
| [R019](https://github.com/kbolton-lab/PARPCarbo_CH/blob/a2023efc2d0cf73ba67271f7b58673febd577997/PARPiCarbo_CH.Rmd#L2445-L2447) | A small CSV checks quoting, leading zeroes and the two column renames from the plotting script. | No participant records or original figure calculations were needed. |
| [P013](https://doi.org/10.1038/s41586-024-08333-9) and [P054](https://doi.org/10.1038/s41586-025-09794-2) | Checked alternating table rows and both reported import mechanisms on public summary tables. | These are operation checks. The original inputs were not reconstructed. |
| [R025](https://doi.org/10.1038/s41586-024-07944-6), P021, P025, P094, P130 and P231 | The catalog retains the reported package roles and version strings. | Package listings alone do not establish individual function calls. The ambiguous P094 spelling “tydir” was not assigned to tidyr. |

### Repeat the check

Use Python 3.11 or later and R with the required packages. The comparison used R 4.6.1, data.table 1.18.6.1, dplyr 1.2.1, tidyr 1.3.2, reshape2 1.4.5, matrixStats 1.6.0, readxl 1.6.0 and readr 2.2.0. These versions can differ from the versions recorded by the papers.

```sh
python -B -c "import sys; sys.path.insert(0,'docs/literature/table-tools'); import verify; print(verify.sources())"
python -B docs/literature/table-tools/verify.py --source sources --jar omicsmatic.jar --java /path/to/java --rscript /path/to/Rscript --out verification.json
```

The first command lists filenames, URLs and SHA-256 digests. Save the files under those names in `sources` before running the second command. The verifier checks every digest. It runs the repository's R reference locally and treats downloaded scripts as citation evidence. If the references or packages are unavailable, leave the comparison skipped.
