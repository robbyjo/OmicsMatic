# iDEP count preprocessing and original-session adapter

Start with a feature-by-sample count matrix. The native command implements the count filtering and log transformation in the iDEP 2.4.4 profile. The optional adapter uses a separately installed Windows Shiny session for differential expression. Neither command establishes equivalence to the legacy iDEP.96 deployment.

## Preprocess with Java

Use a plain or gzip-compressed TSV file with distinct feature identifiers in column one, sample names in the header, and at least two sample columns. Supply the full set of features used to calculate library sizes after any identifier mapping. This small example uses synthetic data.

```tsv
feature	A	B	C
g1	1	2	4
g2	2	4	8
g3	3	6	12
g4	4	8	16
g5	5	10	20
g6	6	12	24
g7	7	14	28
g8	8	16	32
g9	9	18	36
zero	0	0	0
```

Save as `counts.tsv` and replace `omicsmatic.jar` with the path to your built JAR.

```sh
java -jar omicsmatic.jar idep preprocess --counts counts.tsv --out prep
```

1. The input must contain finite nonnegative counts or missing cells. The default `--missing geneMedian` uses a feature's observed median. A completely missing row has no median. Alternatively choose `--missing treatAsZero` when appropriate. Rounding uses ties to even.
2. The CPM denominator includes every rounded feature in each sample. The defaults retain a feature at or above `--min-cpm 0.5` in at least `--min-samples 1` library. Inspect `features.tsv` for the imputation and retention decisions. At least six features must survive. Extremely large counts can trigger the original rescaling rule. Check `large_count_divisor` in the manifest.
3. The median-of-ratios size factors use retained features with positive counts across all samples. Look for the full and filtered library totals and the factors in `samples.tsv`. The example gives factors 0.5, 1 and 2.
4. `raw-counts.tsv` contains the filtered integer matrix. Each cell in `transformed.tsv` is log₂(count / size factor + pseudocount). The default `--pseudocount 4` gives log₂(6) for all three cells of g1. The zero row drops out. Join by feature identifier because the matrices can have different row orders.

## Fit with a separately installed application

Check the [original terms](https://github.com/gexijin/idepGolem/blob/60479c4375ea07bc930dc40b3c85230856f4ad50/README.md#license) before use. The original package describes noncommercial use and requests contact about private-institution installations. The JAR contains the project's [session launcher](../../../tools/literature/idep244_session/run.py) and exporter. Supply an eligible, verified installation and its matching transport. Keep credentials, private provider directories, study files and session traces outside the repository.

```sh
java -jar omicsmatic.jar idep counts-original --counts counts.csv --design design.csv --runtime VERIFIED_PROVIDER --transport VERIFIED_TRANSPORT --python PYTHON --out fitted
```

This route uses the Windows R 4.6.1, Shiny 1.14.0, idepGolem 2.4.4 and DESeq2 1.52.0 profile. Check `idep --help` for the provider environment variables. A [schema-2 request](../../../tools/literature/idep244_session/Request.py) can supply factors, contrasts, blocking, interactions and other settings instead of the count and design options. Confirm sample matching, model and contrast direction. Inspect `session/` and the export status before using `tables/`. An export problem can leave a valid original RDS without a complete table export.

**If the provider is missing or installation is disallowed, skip the original analysis.** Exit 3 indicates an unavailable dependency or input. Restore it only where permitted. Exit 2 indicates a failed analysis or invalid input. Review standard error, `WARNINGS.md`, `analysis-status.json` and any session logs, then retry in a new directory. No original runtime is required for native preprocessing.

The [package check](../../../tools/literature/check_counts_imputation.py) verifies synthetic counts, the missing-provider warning and rejection of a filter that retains too few rows. It does not fit the original model.
