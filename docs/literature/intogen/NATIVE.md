# Native IntOGen lookup and driver tiers

## Query the released cancer driver compendium

```sh
java -jar omicsmatic.jar intogen lookup --release 2020 \
  --drivers IntOGen-Drivers-20200201.zip --cohorts IntOGen-Cohorts-20200201.zip \
  --cancer-type COREAD --genes figure4.tsv --gene-column genename --out colorectal-drivers
```

Select `2020` for the February 1, 2020 release, `2023` for May 31, 2023 or `2024` for September 20, 2024. Supply the official ZIPs or their extracted compendium and cohort TSVs. `--cancer-type` matches the release's disease code exactly. Colorectal adenocarcinoma uses `COREAD` in 2020 and `COADREAD` in the later releases. The 2020 cohort ID `TCGA_WXS_COADREAD` identifies one of seven colorectal cohorts. To select specific cohorts, use `--cohort ID` or a comma-separated list. Omitting these options searches the complete compendium. [Official releases and file descriptions](https://www.intogen.org/download)

The optional query is a tab-delimited table. Its gene column defaults to `gene`. Use `--gene-column` for the supplied header. Gene symbols are case-sensitive. No gene identifier conversion is applied. Cohort sample totals, gene-specific mutated samples and mutation counts have different denominators. The output keeps the observed gene-by-cohort rows, with no pooled prevalence calculation.

| File | Contents |
|---|---|
| `cohorts.tsv` | All source metadata columns for the selected cohorts, in release order. Includes eligible cohorts with no matching gene. |
| `drivers.tsv` | Complete original compendium header and matching data rows, in original order. |
| `cohort-gene-evidence.tsv` | Original data-row number, symbol, transcript, cohort ID, cancer type, method evidence, mutations, samples, combined q-value, original role and actual source-field count. |
| `gene-evidence.tsv` | One row per query row in input order, including repeated symbols and genes absent from all selected cohorts. Without a supplied query this table lists each matched symbol once. Cohort evidence and roles retain first occurrence order. |

The currently served 2020 and 2023 archives have variable-width driver rows: their annotation suffixes sometimes omit fields without a placeholder. `drivers.tsv` retains the field sequence as supplied. The normalized output uses the identifiable evidence through `ROLE`. It reports a count of unequal-width selected rows and preserves literal nonstandard role values such as `False`. The alternate official 2020 archive includes two CGC columns after `ROLE` and leaves four driver roles empty. The corresponding four current 2020 records contain `False`. Both spellings are retained. The 2024 release preserves empty annotation fields in the table. An empty selection has zero evidence rows and records the requested scope. [2020 archive](https://www.intogen.org/download?file=IntOGen-Drivers-20200201.zip) · [2020 legacy archive](https://www.intogen.org/legacy/download?file=IntOGen-Drivers-20200201.zip) · [2023 archive](https://www.intogen.org/download?file=IntOGen-Drivers-20230531.zip) · [2024 archive](https://www.intogen.org/download?file=IntOGen-Drivers-20240920.zip)

## Calculate the 2023 pipeline's driver tiers

```sh
java -jar omicsmatic.jar intogen tiers --combined cohort.stouffer.out.gz \
  --threshold 0.01 --threshold-cgc 0.25 --out cohort-tiers-01

java -jar omicsmatic.jar intogen tiers --combined cohort.stouffer.out.gz \
  --threshold 0.05 --threshold-cgc 0.25 --out cohort-tiers-05
```

Use the complete Stouffer table for one cohort. The tagged pipeline writes this in step 4, after calculating its method-specific and combined statistics. Steps 5 and 6 use main thresholds of 0.01 and 0.05. The early `.step3` file contains the ranking and lacks the combined q-values and dN/dS inputs. Default q columns are `QVALUE_stouffer_w` and `QVALUE_CGC_stouffer_w`. Their source header names can be specified with `--q-column` and `--cgc-q-column`. [Upstream pipeline stages](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/combination/intogen_combination/main.py)

The original keeps candidates with a main q-value below 0.5, then excludes all records tied at the maximum remaining rank. It uses the first non-significant and last significant ranking to classify the middle region, keeping the original defaults when either boundary is absent. The ordinary significance comparison is inclusive. The CGC rescue is strictly below its separate threshold and preserves tier 1. dN/dS missense and nonsense estimates, their mutation counts, and the original 0.1 distance threshold determine `Act`, `LoF` or `ambiguous`. [Original classifier](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/combination/intogen_combination/create_tiers_drivers.py)

The result `tiers.tsv` retains symbol, tier, all and significant methods, q-values, ranking, counts and dN/dS fields. A nonempty result also includes `ROLE`. The source returns a 14-column header without `ROLE` when there are too few eligible ranks. A warning identifies this outcome. Results use ascending rank. For equal ranks the native display uses ascending main q-value followed by input order. The original pandas/NumPy quicksort may display these rows in a different order across builds. If repeated rows for the same symbol at its final rank would give different scientific tiers depending on that unstable ordering, the native command reports the ambiguity. The original cohort combination emits one symbol per gene in the ranked comparison.

The release's combination module is Apache-2.0, copyright 2020 Fundació Institut de Recerca Biomèdica (IRB Barcelona). The compendium download licenses identify the public data as CC0. [Combination module license](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/combination/LICENSE.txt) · [Public compendia](https://www.intogen.org/download)
