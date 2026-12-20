# Search the 250-paper catalog offline

Use `omics-catalog search` with the current JAR. The search has no external runtime, network, sign-in or license requirement beyond Java. It reports published uses and implementation status. It does not install tools, check the local environment or execute any study analyses.

```sh
java -jar omicsmatic.jar omics-catalog search --tool PLINK --out plink
java -jar omicsmatic.jar omics-catalog search --paper R038 --id plink2 --edition 2.00a6LM --out editions
java -jar omicsmatic.jar omics-catalog search --search "cross-population" --out matches
java -jar omicsmatic.jar omics-catalog search --status missing --out missing
```

Substitute your JAR name and a fresh output directory. Omit filters to export the complete [December 20 edition](catalog-20261220/README.md). Use `--catalog DIRECTORY` to read a compatible local copy of all four [published tables](catalog-20261220) together. Each table's SHA-256 is recorded in the manifest. Use a trusted copy. Structural checks cannot establish authenticity.

Use `--snapshot 20261215` to search the [previous selection](catalog-20261215/README.md), including P017. The default is `--snapshot 20261220`, including [R047 and its single-cohort locus command](catalog-20261220/README.md#uk-biobank-single-cohort-top-hits). Choose either a bundled snapshot or a local directory. The option `--edition` filters software versions within the selected papers.

## Read warnings first

**SKIP3** means the search lacks a required table. Restore the complete matching edition or use a current JAR. **FAIL2** means the options, destination, catalog format or relationships failed a check. Review the reported cause and retry with a new destination. A missing match produces empty result tables and a warning with exit 0. These statuses refer to the search.

**Before running any analysis**, check `tools.tsv` for the source publication status, public source link and next step. A native or adapter entry applies to a specific documented operation. Other operations, releases or full pipelines may be unavailable. Install a required runtime only where permitted. Otherwise skip that analysis and continue independent work. Keep private runtime files, licenses and credentials outside public inputs and reports. Users supply their own CIBERSORTx and Gurobi licenses. The catalog does not request credentials.

The `skip_labels` count includes missing, unreviewed, user-excluded and pending-publication labels in the current results. A label outside this group can still need a license, reference, software installation or further review. One label can describe several operations. Several labels can refer to one method. Inspect `WARNINGS.md` when present even after a successful search.

## Find and interpret a record

| Filter | Matching rule |
| --- | --- |
| `--paper` | Exact paper ID, DOI, DOI URL, PMID or PMCID |
| `--tool` | Exact display name. A search for CICERO returns two IDs |
| `--id` | Exact tool ID. Use `cicero` or `review-cicero-fusion` to select one |
| `--search` | Phrase in a title, author list, paper ID, tool name, tool ID or use description |
| `--status` | Project status such as `native-subset-validated`, `upstream-adapter-validated`, `missing` or `needs-project-review` |
| `--edition` | Whole version field from either source, including punctuation and any extra text |

Filters ignore case. A result must satisfy all supplied filters. The search keeps every matching observation in the original order. It checks paper and tool references, tool names, per-tool counts and supplementary observation keys before filtering. The original one-based data row excludes the header.

- `summary.tsv` distinguishes papers, labels, unique paper–tool pairs and observations. For PLINK there are 64 observations in 61 papers.
- `papers.tsv` gives bibliographic data for matching papers. Use `paper_id` to join it to observations.
- `tools.tsv` counts papers and observations within the selection. Use `tool_id` to join it to observations.
- `observations.tsv` gives the reported use, primary evidence and link, source row, supplementary version, evidence type and link, comparison and project status. A matching supplementary citation does not add a second observation.

The version comparison uses literal text. A blank primary field stays blank. The literal word `unreported` stays visible. Of 153 supplementary citations, 65 supply a version where the primary field was blank, 81 agree exactly and seven have different strings. A difference may reflect distinct procedures or reports. Check both sources before selecting a release. A free-text version field can contain several releases. To find [P013 reference 92](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/#CR92), use `--paper P013 --id seqpattern --edition 1.16.0`. The supplementary type `jats-reference` records a bibliographic citation. It does not establish which version ran.

## Check a package

Run the [independent comparison](omics-catalog/verify.py) from the repository using Python 3.11 or newer with the standard library.

```sh
python docs/literature/omics-catalog/verify.py --jar omicsmatic.jar --out new-comparison.json
```

It checks each set of packaged tables against the corresponding local edition, verifies the complete export including each citation and repeats targeted queries outside the source tree. The Java search itself does not require Python.

## Perseus search

For the four Perseus uses, search with `--id perseus`. Add `--edition 1.6.15.0` for P020 and P144 or `--edition 2.0.11` for P230. P155 specifies neither a version nor a test. Read the [numerical workflow guide](perseus.md) before choosing a comparison.

## Model comparison searches

Search with `--id proc`, `--id fmsb`, `--id cocor` or `--id boot`. P076 has separate method and software version observations. See the [model comparison guide](model-compare.md) for the inputs, validation data and limitations.

## Study plot searches

Search for `--id locuscompare`, `--id upsetr`, `--id complexupset` or `--id ggupset`. Compare R030 article credit with the linked code. For P073 distinguish the reported software version from the released figure script. See the [study plot guide](study-plot.md) for input examples and verification.

## Flow plot searches

Search for `--id ggalluvial`, `--id circlize` or `--id circos`. P073 has a versioned article mention and an independent source excerpt. P155 retains the printed version as reported. Read the [flow plot guide](flow-plots.md) for tested operations and limits.

## Table tools

Search for `--id dplyr`, `--id tidyr`, `--id data-table`, `--id readxl`, `--id readr`, `--id reshape2` or `--id matrixstats`. P153, R019 and R043 include links to specific lines of released code. Other studies report package names or versions with varying detail. The [table guide](table-tools.md) separates these attributions from the operations tested against R.

## Reference PCA

Search for `--id bigsnpr` and `--id bigstatsr`. P116 describes seven components and OADP projection. P074, P125 and P128 discuss score models. The [PCA guide](pca-project.md) distinguishes the numerical comparisons from those models and explains how to supply a fixed reference.

## Two-factor analyses

Search for `--id emmeans`, `--id multcompview` or `--id graphpad_prism`. P005 reports estimated marginal means after a mixed model. P054 gives a version and threshold for a compact letter display. See the [factorial guide](factorial.md) for numerical scope, an independent comparison to R and conflicts within the P006 source tables.

## Mixed models for counts and proportions

Search for `--id glmmtmb`, `--id dharma` or `--id emmeans`. The [mixed-model guide](mixed-counts.md) compares P005 and P018 source tables with direct R fits. P170 has a controlled numerical check only. P018 has distinct adult and juvenile code citations in the same archive.

## Random forest models

Search for `--id caret` or `--id randomforest`. P168 has two separate code citations that specify inner tuning for classification and regression. See the [forest-model guide](forest-model.md) for the validation design, numeric scope and P086 discrepancies.

## XGBoost classification

Search with `--id xgboost` for the P023 regression use, P083 classifier and P250 repeated ensemble. The [boost-model guide](boost-model.md) explains the two classifier versions, the separate training grid and the checks possible on published reports.

## Boruta feature selection

Search with `--id boruta` for the P168 R wrapper and `--id borutapy` for the P250 repeated selection. See the [Boruta guide](boruta.md) for the different decision rules and setup.
