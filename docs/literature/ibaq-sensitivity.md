# Assess how iBAQ results depend on missing values and variance assumptions

Use `protein-groups p230` to read the [published HDAC3 measurements](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339613.1/mmc2.xlsx) from [Yoon et al., AJHG](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/). The [paper](https://doi.org/10.1016/j.ajhg.2024.06.015) describes MinDet and two-sample tests without identifying the variance assumption. The command reports both pooled and Welch tests. It also repeats the tests with observed measurements only.

**The licensed MaxQuant search remains skipped.** Start with the original workbook. This Java analysis uses the reported intensities and does not estimate peptide counts, search raw spectra or require a MaxQuant installation. Check `WARNINGS.md` before interpreting the results.

## Run the analysis

Use a fresh directory for each command. The first reads the original Table S4, whose worksheet is named Table S3. The second shows how to use an independent intensity table and design, here illustrated with the files extracted by the first command.

```sh
java -jar omicsmatic.jar protein-groups p230 --input mmc2.xlsx --out hdac3 --no-config --no-log
java -jar omicsmatic.jar protein-groups ibaq --input hdac3/p230.tsv --design hdac3/design.tsv --reference WT --out from-table --no-config --no-log
```

For your own data use [the iBAQ input format](protein-groups.md). Provide untransformed intensities, unique IDs, exact sample names, at least two groups and at least two independent replicates per group. Choose one reference group. Omit `--reference` to prepare a matrix without testing. Matched or repeated measurements require a different model.

- A blank, `NA` or zero indicates a missing intensity. Negative values fail validation. At least two thirds of the measurements must be observed in **each** group to retain a protein group.
- Log2 transform the positive observations. By default each sample uses the first percentile of retained observed values, with R type 7 interpolation, to fill missing cells. Inspect `matrix.tsv`, `quantiles.tsv`, `imputed.tsv` and `excluded.tsv`.
- Read `contrasts.tsv` by group in design order, then protein group in source order. Use the full `protein_id`, `group` and `reference` to match [Perseus comparisons](perseus.md), whose row order differs. Keep semicolon-delimited accessions together.
- `observed_group` and `observed_reference` count original measurements in each arm. `filled_*` includes the MinDet values. `observed_*` omits missing measurements independently in each arm while retaining the same eligible protein groups.
- For each version, `pooled` assumes equal variances and `welch` estimates separate variances. Read the difference in mean log2 intensities (group minus reference), standard error, degrees of freedom, t statistic, two-sided P value and decision. The nominal rule requires an absolute difference of at least log2(1.5) and P strictly below 0.05. Check zero standard errors separately. The shared test uses t = 0 and P = 1 in that case.

**Check the sensitivity flags.** `variance_changed` compares the two tests on filled values. `pooled_changed` and `welch_changed` each compare filled with observed-only decisions for the same test. A row may have multiple flags. No multiple-testing adjustment is applied. Neither the observed-only analysis nor agreement across tests establishes a biological interaction.

Compare other [MinDet quantiles](ibaq-sensitivity/mindet.md) with `--mindet-grid`. The first and fifth percentiles give the same pooled pass count here, yet ten individual decisions differ.

## Public workbook check

Of 472 protein groups across 15 samples, 168 met the filter. MinDet filled 95 of 2,520 retained cells. The same WT replicates enter all four comparisons. In 134 of 672 contrasts at least one measurement was filled.

| Group vs WT | Filled pooled | Filled Welch | Observed pooled | Observed Welch | Any decision change | Pass all four |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A110T | 52 | 40 | 55 | 44 | 19 | 39 |
| L266S | 43 | 37 | 46 | 38 | 12 | 35 |
| G267S | 29 | 24 | 30 | 26 | 8 | 24 |
| R359C | 12 | 5 | 13 | 5 | 8 | 5 |
| **Total** | **136** | **106** | **144** | **113** | **47** | **103** |

Changing the variance assumption after imputation changed 30 decisions. Omitting filled measurements changed 12 pooled and 13 Welch decisions. Across the three flags, 47 distinct comparisons involving 42 protein groups changed. These are [results of this reconstruction](ibaq-sensitivity/RESULTS.json).

**SKIP3** indicates an unavailable input. Restore the original 81,007-byte workbook with SHA-256 `cde68e462fdc9e2ee81917f55320f1c15d2c6411df3501d28ead1bfae1f38d65`. **FAIL2** indicates an invalid workbook, bad input, invalid settings or a failed calculation. Check the file version, sample assignments, reference name and whether each sample has observations after filtering. Retry in a new directory.

For independent verification install openpyxl in a separate Python environment and supply Java, Rscript and the JAR. The [workbook verifier](ibaq-sensitivity/verify.py) and [base R reference](ibaq-sensitivity/reference.R) check row identities, order, missingness, all retained cells, statistics and flags. The recorded run used openpyxl 3.1.5 and R 4.6.1.

```sh
python docs/literature/ibaq-sensitivity/verify.py --java java --jar omicsmatic.jar --input mmc2.xlsx --rscript Rscript --work verify-p230
```
