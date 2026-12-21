# Check gene burden results across studies

**Check the source before interpreting an overlap.** In [Wilcox et al., AJHG, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081281/) the seven GWAS Catalog deposits and the first seven supplementary sheets disagree on eight study–gene selections at *p* < 0.001. The melanoma file gives DCX a Z score of −72,971,065.6316161 and *p* = 0. Preserve this row for reconciliation. Review its numerical reliability before drawing conclusions or taking logs.

The authors list HGNChelper, gtools, tibble and dbplyr for data manipulation and analysis. Their statement gives no function calls, database or exact map. The operations below are independent checks of the deposited summaries. They cannot establish the original code or reproduce the participant-level analysis.

## Run the Java audit

Use a new output directory for every command. Supply a plain UTF-8 TSV with exactly these four columns, no quoting or padding, one row per study and original gene key and at least two studies. Give a finite Z score and a probability from 0 through 1. The map is a separate, ordered, two-column TSV with headers `Symbol` and `Approved.Symbol`. Keep duplicate mappings. Use the R export below to obtain the historical map, or provide a map with a documented date.

```text
STUDY	Gene	Z_score	pval
A	ATM	4.1	0.00004
B	ATM	3.6	0.00032
B	BRCA2	2.0	0.0455
```

```sh
java -jar omicsmatic.jar burden-table audit --input burden.tsv --map hgnc.tsv --out native --no-config --no-log
```

* `symbols.tsv` reports exact approval and a suggestion for each distinct label using the default human rules in [HGNChelper 0.8.9](https://github.com/waldronlab/HGNChelper/blob/7f76944919a56e3059f25814299ceb4689ecf041/R/checkGeneSymbols.R). Review the map date, case changes, ambiguous targets separated by ` /// ` and unmapped suggestions marked `NA`. The literal input alias `NA` is a valid key in the historical map. Chromosome-specific and mouse rules are outside this command.
* `pairs.tsv` enumerates unordered pairs in first-seen study order, equivalent to [gtools](https://cran.r-project.org/package=gtools) `combinations(n, 2)` on integer indices. Only exact gene keys tested in both studies enter `SHARED`. `HIT1` and `HIT2` count strict *p* < `--threshold` (default 0.001) within that intersection. `BOTH` counts shared hits and `CONCORDANT` counts shared hits with the same nonzero Z sign. Pairs with no common genes get zeros. Suggestions never merge or rename keys.
* With `--rscript` the [R adapter](../../src/main/resources/org/jlinalg/cli/burden-table.R) constructs a typed tibble with unique names, translates the join and grouped counts through dbplyr, collects them from in-memory SQLite, orders them using gtools and checks every field against Java. Review `audit.sql`, `audit-versions.txt` and `audit-counts.tsv`. Study indices are one-based in encounter order.

## Recheck the public data for R052

Use Python 3 with openpyxl. The optional [downloader](../../tools/literature/wilcox/fetch.py) checks the sizes and SHA-256 hashes of 18 public files. For offline use, put the same four [article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081281/#associated-data) files and the seven pairs of [GWAS Catalog](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90503001-GCST90504000/) TSV and YAML files in `refs` with the names in [study.py](../../tools/literature/wilcox/study.py). Accessions run from GCST90503274 through GCST90503280. Never replace a failed checksum with a new one without checking the source revision.

For the precise comparison use R 4.3.3 with [HGNChelper 0.8.9](https://github.com/waldronlab/HGNChelper/tree/7f76944919a56e3059f25814299ceb4689ecf041), gtools 3.9.5, tibble 3.2.1, dbplyr 2.5.0, dplyr 1.1.4, DBI 1.2.3 and RSQLite 2.3.9. The reported dplyr 1.0.9 is below the [dbplyr 2.5.0 minimum](https://raw.githubusercontent.com/cran/dbplyr/2.5.0/DESCRIPTION). SQLite and the compatible dplyr version are validation choices. The package's human map is dated 4 April 2022. Use the full Rscript executable path in place of `/path/to/Rscript`.

```sh
python -B tools/literature/wilcox/fetch.py --out refs
python -B tools/literature/wilcox/study.py --refs refs --out study
Rscript --vanilla tools/literature/wilcox/oracle.R hgnc.tsv
java -jar omicsmatic.jar burden-table audit --input study/burden.tsv --map hgnc.tsv --out checked --threshold 0.001 --rscript /path/to/Rscript --no-config --no-log
Rscript --vanilla tools/literature/wilcox/oracle.R rechecked-map.tsv checked/symbols.tsv
python -B tools/literature/wilcox/compare.py --input study/burden.tsv --audit checked --threshold 0.001 --require-r
```

The [symbol check](../../tools/literature/wilcox/oracle.R) calls the original package. The [decimal comparison](../../tools/literature/wilcox/compare.py) checks raw keys and pair counts independently. For another threshold, change both threshold arguments and use new output names. The Java command works without R when a map is available. Omit `--rscript` and `--require-r` for that route.

**If dependencies are missing**, restore the file or install compatible packages in the R library visible to `Rscript --vanilla`. When installation is unavailable, skip the dependent check. A requested but unavailable runtime returns `SKIP3`. Invalid values, duplicate keys and disagreements return `FAIL2`. Read stderr, `analysis-status.json` and `WARNINGS.md` before using results. Correct the cause and retry with a new output directory.

## Validation findings

All 107,275 rows cover 15,351 distinct gene labels, all approved in the historical map. Each of the 21 study pairs was checked at all three Table 2 cutoffs. All 21 single-study counts also match Table 2.

| Strict cutoff | Study pairs | Joint hits summed over pairs | Concordant |
| --- | ---: | ---: | ---: |
| 0.001 | 21 | 16 | 16 |
| 0.0001 | 21 | 3 | 3 |
| 0.0000025 | 21 | 0 | 0 |

A gene can contribute to multiple pairs. Inspect `study/published.tsv` and `study/study.json`. The supplementary sheets contain 614 entries, the Catalog selects 618 and 612 occur in both selections. Only 326 workbook rows agree exactly with the deposited Z and *p* values after numeric parsing. PHF8, REPS2, SLC9A7, M1AP, GPSM3 and DCX pass only in the Catalog selection. ZNF442 and CHEK2 occur in the workbook but lie above the Catalog cutoff.

The article gives GSCST90503278 for kidney. The [kidney metadata](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90503001-GCST90504000/GCST90503278/GCST90503278.tsv-meta.yaml) specifies GCST90503278. The kidney table prints EX0C7 with a zero and the Catalog uses EXOC7. The ST 6 sheet and opening caption specify bladder while a repeated caption mentions kidney. Keep these differences visible when reconciling the sources.
