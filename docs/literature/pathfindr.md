# pathfindR network enrichment

The `enrichment-tools pathfindr` command tests gene sets for enrichment in scored subnetworks. Supply a ranked statistical result, an interaction graph and a single gene-set collection. Java handles mapping, filtering, statistical tests, multiple testing and result aggregation. It can replay existing raw network scores or run the original greedy search bundled with [pathfindR 1.6.4](https://cran.r-project.org/src/contrib/Archive/pathfindR/pathfindR_1.6.4.tar.gz).

**For P032, treat these results as sensitivity analyses.** The [Nature paper](https://doi.org/10.1038/s41586-024-08314-y) names KEGG, Reactome and GO biological processes. The [authors’ archived scripts and tables](https://zenodo.org/records/13924126) leave the inputs and settings unresolved. See [the study audit](#p032-study-audit) before interpreting any overlap.

## Start with existing scores

Java 17 or later is sufficient. Give the command a new output directory. Use UTF-8 tab-delimited files.

```sh
java -jar omicsmatic.jar enrichment-tools pathfindr --input stats.tsv --pin graph.sif --gmt terms.gmt --networks networks.tsv --out replay
```

| File | Format |
| --- | --- |
| `stats.tsv` | Header with `Gene.symbol`, `logFC`, `adj.P.Val`. Use finite changes and adjusted P values between 0 and 1. |
| `graph.sif` | Headerless, three columns. The two endpoints surround the literal `pp`. The union of endpoints defines the background. |
| `terms.gmt` | Headerless, one term per line. Use a unique ID, a description and one column per member. Use a separate file per collection. |
| `networks.tsv` | Header with `iteration`, `score`, `genes`. Each row is a raw scored network before filtering. Iterations start at 1 and must be consecutive. Retain each network's original member order. Commas separate symbols. Escape a literal percent as `%25` and a literal comma as `%2C`. For an empty iteration put `NA` in both score and genes. |
| Optional `--aliases aliases.tsv` | Header with `alias` and `symbol`. Preserve the alias query order, including candidate labels present in the graph. Without this table the workflow disables alias conversion. |

Use gene symbols without whitespace. The CLI rejects networks containing members outside the graph. The supplied graph and rankings must refer to the same search. Changing the statistical input requires a new search. Reuse scores across collections and size checks when the search inputs stay fixed.

## Run the original search

The [setup helper](../../tools/literature/pathfindr/prepare.py) extracts the original Java search engine, the R functions for comparison and the public reference data. It verifies both archive checksums. Put the [software archive](https://cran.r-project.org/src/contrib/Archive/pathfindR/pathfindR_1.6.4.tar.gz) and [data archive](https://cran.r-project.org/src/contrib/Archive/pathfindR.data/pathfindR.data_1.1.2.tar.gz) in a folder and use `--archives FOLDER` in place of `--download` for offline setup. The helper leaves your installed packages unchanged.

The following example starts from the repository root with the CLI available as `omicsmatic.jar`. It uses base R to [export the control tables](../../tools/literature/pathfindr/export.R). You can skip that export when using your own inputs.

```sh
python3 tools/literature/pathfindr/prepare.py --download --out prepared
Rscript --vanilla tools/literature/pathfindr/export.R prepared/pathfindR.data control
java -jar omicsmatic.jar enrichment-tools pathfindr --input control/RA.tsv --pin control/biogrid.sif --gmt control/KEGG.gmt --search-jar prepared/pathfindR/inst/java/ActiveSubnetworkSearch.jar --out found
```

Supply exactly one of `--search-jar` and `--networks`. Only the pinned search JAR is accepted. The original GR method runs sequentially in private temporary folders. Each process uses a Java heap limit of 2 GiB, stack size 4 MiB and a default 600-second timeout. Set `--timeout` to adjust the limit per search. The defaults use ten iterations, both search depths 1, overlap 0.5 and up to 1,000 networks per iteration. Change `--iterations` to request a different number. Separate runs can produce different results. Keep `networks.tsv` to repeat the statistical checks on identical networks.

## Interpret the tables

* **Mapping.** `processed.tsv` shows original and mapped gene IDs, change and P value. The default `--p-threshold 0.05` is inclusive. The first minimum P wins duplicate symbols. Values below 1e-13 are raised to that floor. Graph membership is case-insensitive. Tied aliases depend on the ordered mapping table. Check unmapped counts and duplicate warnings before reporting.
* **Selection.** `networks.tsv` preserves the raw networks. `filters.tsv` identifies the retained ones. Each score must be strictly above its iteration's type-7 quantile, default `--quantile 0.8`. Set `--quantile -1` to disable this criterion. The significant member count must be at least two and at least `--min-sig-fraction` times the mapped count, default 0.02.
* **Testing.** `hits.tsv` contains passing term and network pairs. Inclusive `--min-size 10` and `--max-size 300` apply to the original term sizes before overlap with the graph. Each retained network uses an upper-tail hypergeometric test. The family for adjustment includes all size-eligible terms, even those with zero hits. The default is `--adjust bonferroni` and `--enrichment-threshold 0.05` inclusive. Other choices are `holm`, `hochberg`, `BH`, `fdr`, `BY` and `none`. BH and fdr are synonyms.
* **Aggregation.** `iterations.tsv` keeps the smallest adjusted P per term in each reporting iteration. Support is the fraction of all retained subnetworks in that iteration passing for the term. In `summary.tsv`, occurrence counts reporting iterations. Support is the median across those iterations alone. The lowest and highest P columns are extremes of their best adjusted P values.
* **Annotation.** Fold enrichment divides the fraction of mapped input genes in a term by the fraction of graph genes in that term. Both direction lists follow term membership order. Zero change counts as up. Non-significant members come from the best network in the first reporting iteration. A term's lowest P value need not come from that network.

## Warnings and actions

Read `analysis-status.json`, `manifest.yaml` and any `WARNINGS.md`. Check the terminal too, especially if the directory could not be created.

* **SKIP3** means a file, download or runtime was unavailable. Restore the named dependency or provide existing raw networks. Where installation is prohibited, leave the dependent analysis skipped.
* **FAIL2** means a check failed. Confirm versions and digests, numeric fields, SIF layout, network membership, consecutive iterations, size limits and available memory. Use a new output directory after correcting the problem. Failed and skipped analyses publish no result tables.
* **No enriched terms** means the analysis completed with an empty summary. Review `filters.tsv` for ties, the score boundary and significant-member counts. Keep the recorded threshold and report any alternate settings separately.

## Check against R

Use the [reference script](../../tools/literature/pathfindr/reference.R) and [comparison helper](../../tools/literature/pathfindr/verify.py) with the same input, graph, terms, scores and thresholds as Java. The verifier sources the released functions in a private environment, resolves internal calls there, and uses the supplied alias rows if requested. It checks mapped genes, ordered retained networks, per-iteration rows and summaries. Numeric fields must agree to 1e-10 relative error, with exact zeros. The control uses R 4.6.1. Supplied tables and the installed search runtime stay outside the repository.

```sh
Rscript --vanilla tools/literature/pathfindr/reference.R prepared/pathfindR/R control/RA.tsv control/biogrid.sif control/KEGG.gmt found/networks.tsv original 10 300 0.8 0.02 0.05 bonferroni 0.05
python3 tools/literature/pathfindr/verify.py --reference original --candidate found --out comparison.json
python3 tools/literature/pathfindr/controls.py --jar omicsmatic.jar --source prepared/pathfindR/R --out checks
```

The final command tests ties, duplicates, adjustments, alias mapping, null outcomes and five failure cases. The [validation record](pathfindr/RESULTS.json) contains the release and reference hashes, row counts, numerical errors and overlap checks.

## P032 study audit

Download `data_tables.zip` and `Statistical_analyses.zip` from [Zenodo 13924126](https://zenodo.org/records/13924126). The [offline audit](../../tools/literature/pathfindr/study.py) checks the archives and the embedded spreadsheets and script before writing any candidate inputs.

```sh
python3 tools/literature/pathfindr/study.py --tables data_tables.zip --scripts Statistical_analyses.zip --out cohort
java -jar omicsmatic.jar enrichment-tools pathfindr --input cohort/MED12_Teff_Resting.tsv --pin control/biogrid.sif --gmt control/KEGG.gmt --search-jar prepared/pathfindR/inst/java/ActiveSubnetworkSearch.jar --out candidate
```

Repeat for the other three tables in `cohort`. To check S12 overlap, run the R reference command with each candidate's input and network file, then add `--tables data_tables.zip --condition MED12_Teff_Resting` to the Python verifier with matching paths and condition. Run each collection separately with the same raw networks. Reactome and GO-BP comparisons have no published S12 counterpart.

**Why the study result remains unresolved**

* S6 contains 33,909 rows with adjusted P below 0.05. The archived loop builds 24 composite labels and compares each against the bare label `MED12`. This matches zero rows. Matching the four full S12 labels instead yields 8,202 candidate input rows.
* Script 06 uses a five-gene minimum for a preliminary subset depending on an undefined object. The final loop uses ten and suppresses errors. Both calls pass a vector of three collections to a scalar condition in version 1.6.4. R 4.6.1 rejects that call. Testing a five-gene minimum on complete groups is a sensitivity check only.
* S12 contains 777 data rows with KEGG-style IDs. We excluded 1,583 formatted blank rows. Ten gene and condition pairs in its direction lists are absent from the corresponding S6 rows. The published counts reach ten iterations. The study-specific interaction graph, database snapshot, alias query and raw search outputs are unavailable in these tables.
* For comparison we used pathfindR.data 1.1.2, current when version 1.6.4 shipped, the BioGRID graph and direct symbol matching. Retrieve the analysis environment, resolved gene lists, original network scores and collection-specific outputs from the authors before claiming reproduction.

## Observed results

The table compares the four independent ten-iteration KEGG reconstructions with S12. Each row counts term IDs within one condition. The last column counts shared IDs whose lowest adjusted P values matched to a relative tolerance of 1e-6.

| Condition | S6 rows | Mapped | S12 | Java | Shared IDs | Matching lowest P |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MED12 Teff Resting | 1,444 | 1,300 | 174 | 177 | 172 | 9 |
| MED12 Teff Stimulated | 2,141 | 1,929 | 208 | 209 | 206 | 30 |
| MED12 Treg Resting | 2,001 | 1,786 | 186 | 186 | 178 | 8 |
| MED12 Treg Stimulated | 2,616 | 2,356 | 209 | 209 | 207 | 7 |
| **Total** | 8,202 | 7,371 | 777 | 781 | 763 | 54 |

Of the 777 published pairs, 14 appeared only in S12. The candidate summaries contained 18 additional pairs. Although 763 pairs overlap, only 54 lowest P values meet the agreement criterion. The overlap does not establish reproduction of the published statistics.

A separate single-iteration check reused the same scores across four settings for each group. For KEGG, the ten-gene minimum yielded 697 term and condition pairs, including 690 shared with S12. The five-gene minimum yielded 696 pairs, including 689 shared with S12. The adjustment covered 312 eligible terms at ten genes and 320 at five. The Reactome and GO-BP runs with a ten-gene minimum yielded 2,608 and 690 pairs respectively.

**Software agreement.** Java and the original R functions agreed on 194,368 numeric comparisons across 32 cases using identical scores within each comparison. The largest relative difference was 3.87e-15. We checked the ordered mapped genes, selected networks, per-iteration hits after aggregation and summaries. For the four ten-iteration runs we checked 40,000 raw networks against the input to the R checks, evaluated each iteration separately and combined the results with the original summarization and annotation functions. In a two-iteration control, the split and uninterrupted R runs gave identical tables.

**Network results.** For a second check, [check_hits.R](../../tools/literature/pathfindr/check_hits.R) independently recomputed the default filters, all Bonferroni-adjusted tests and passing annotations in base R. Across 23 runs it checked 69,000 network rows, 11,473 retained rows, 5,266,248 term tests and 123,143 hits. Reusing the same networks across collections counts them in each run. A deliberately altered P value failed this check. To check the example, run the following command. The final argument accepts a minimum size of 10 or 5. Keep all other statistical options at their defaults.

```sh
Rscript --vanilla tools/literature/pathfindr/check_hits.R found control/biogrid.sif control/KEGG.gmt 10
```

The packaged RA example gave 109 and 113 summary terms in independent two- and ten-iteration searches. Replaying each search in the other build produced six identical TSV files. These counts depend on the search draws. A new search is not expected to reproduce them exactly.

The [validation record](pathfindr/RESULTS.json) also lists twelve statistical software calls from the archived scripts for review. These entries are separate from the catalog totals.
