# Cancer profiles from prepared human gene annotations

[Law et al., P169](https://www.nature.com/articles/s41588-024-01900-w) used oncoEnrichR to characterize candidate genes in a colorectal cancer risk study. The Java command performs exact-symbol joins, retrieves existing annotations, orders published scores and counts qualifying fitness observations. It runs offline. It does not discover gene associations, compute new priority scores, infer drug response or recommend treatment.

**Version warning.** The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525171/) reports oncoEnrichR 1.4.2.1. The public source used for comparison declares [1.4.2](https://github.com/sigven/oncoEnrichR/blob/3a42581a7fdf90ff33d955b0b8135f71217412ec/DESCRIPTION). An exact 1.4.2.1 source was not located. The comparison uses selected functions on supplied records. No historical database snapshot or full oncoEnrichR report is recreated.

## Run

Supply UTF-8 tab-separated tables with headers. Gzip inputs use the `.gz` suffix. Use a fresh output directory.

```text
java -jar omicsmatic.jar cancer-profiles annotate --input genes.tsv --query symbols.tsv --tractability tractability.tsv --priority priority.tsv --out profiles --no-config --no-log
java -jar omicsmatic.jar cancer-profiles annotate --input genes.tsv --fitness models.tsv --max-fitness -2 --out fitness --no-config --no-log
```

The only required input table is `--input`. Blank and `NA` entries represent missing optional annotations. Column names and symbols are case-sensitive. Use one row per gene in the input and query tables. Preserve the original study's annotation versions when comparing summaries.

| Table | Columns and conventions |
|---|---|
| `--input` | Required headers are `symbol`, `drugs_late_phase` and `drugs_early_phase`. The two phase entries may be empty. Optional columns are `genename`, `approved_drugs`, `gene_function`, `depmap_cell_lines`, `reported_tractability` and `reported_priority`. Use nonnegative integer cell-line counts. The two reported summaries accept comma-separated categories or tumour labels. |
| `--query` | One `symbol` per row, in the required report order. Omit to use all input symbols. No automatic case changes, alias expansion or orthologue mapping. |
| `--tractability` | Long-form `symbol`, `category`, `drug_type` and `support`. The two accepted types are `Antibody` and `Small molecules/compounds`. Supply at most one record per symbol and type. |
| `--priority` | `symbol`, `tumor_type` and a finite numerical `priority_score`. Supply the original measurements, with one row per recorded contribution. |
| `--fitness` | `symbol`, `model_name`, `scaled_BF` and `tissue`. Optional fields are `cancer_type`, `sample_site` and `tissue_status`. The inclusive upper limit `--max-fitness` defaults to −2 following the reference function. Missing scores do not qualify. |

## Interpret the results

* `profiles.tsv` preserves query order, the input gene function, reported summaries and reported DepMap counts. `matched=false` identifies symbols absent from the main gene table. Priority and fitness tables join directly to the query and can have observations for such symbols. Blank detail counts mean the corresponding table was omitted. Zero means no qualifying rows were found in a supplied table.
* `target_drugs.tsv` retains genes having at least one nonmissing phase entry, following [target_drug_associations](https://github.com/sigven/oncoEnrichR/blob/3a42581a7fdf90ff33d955b0b8135f71217412ec/R/disease_drug.R#L324-L388). Text is preserved as supplied. The command does not interpret phase labels as approval or clinical evidence.
* `tractability_ab.tsv` and `tractability_sm.tsv` retain all matched gene rows, including blank annotations, sorted by category then descending support-text length. Symbols are plain text. The two modalities remain separate.
* `priority.tsv` preserves every matching contribution in descending numerical order. `fitness.tsv` contains qualifying observations in ascending score order, plus row counts per gene and tissue and per gene. As in the [original functions](https://github.com/sigven/oncoEnrichR/blob/3a42581a7fdf90ff33d955b0b8135f71217412ec/R/gene_fitness.R), repeated measurements count separately. A published count alone cannot recover model-level measurements.
* `summary_check.tsv` compares sets of labels without changing the inputs. For this comparison only, the Table 11 label `Colorectal Carcinoma` is shortened to the Table 9 label `Colorectal`. The priority detail table retains the full name. The statuses are `match`, `summary_subset`, `different` and `not_checked`. A subset may reflect a summary selecting one of two supported categories. Review the modality-specific rows before interpreting a difference.

**SKIP3** means a requested input file is missing. Restore the named table. **FAIL2** means the input or options need correction. Check unique gene IDs, the two allowed modalities, finite numerical scores and integer counts. Read stderr, `analysis-status.json` and `WARNINGS.md`, then retry in a fresh directory. Neither skipped nor failed runs publish partial reports.

## Published-output replay and verification

The [verifier](cancer-profiles/verify.py) reads the [P169 supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525171.1/41588_2024_1900_MOESM4_ESM.xlsx) into memory and checks SHA-256 `47517ece44bcb4c055e07716d3db323935a22f75420b495ed44bb7f37c6a2602`. It extracts temporary tables from published results and deletes them after comparison.

| Publication source | Checks |
|---|---|
| Supplementary Table 9 | 205 unique genes, two late-phase and nine early-phase entries covering ten genes, and 35 nonmissing published DepMap cell-line counts. |
| Supplementary Table 10 | 92 modality records for 75 genes. Across all 205 symbols, 189 sets agree with Table 9, including jointly absent annotations. For 16 genes the Table 9 category is a strict subset of the detail categories. |
| Supplementary Table 11 | 38 nonempty contributions, 30 pancancer and eight colorectal, across 30 genes. The verifier excludes 959 all-null rows. All summary sets agree after the documented label mapping. |

The original R functions produced the same ten phase-association rows, 205 rows for each modality including missing annotations, and 38 priority rows. The verifier supplies missing metadata as missing values and restores the factor levels expected by the priority function. It removes HTML link wrappers for symbol comparison. A **separate synthetic fitness fixture** checks four qualifying model rows against the original function. It does not reconstruct the 35 published counts.

For an independent check, use Python 3.11 or newer with openpyxl and R with dplyr, lgr, stringr, assertthat and assertable. Place unmodified [utils.R](https://raw.githubusercontent.com/sigven/oncoEnrichR/3a42581a7fdf90ff33d955b0b8135f71217412ec/R/utils.R), [disease_drug.R](https://raw.githubusercontent.com/sigven/oncoEnrichR/3a42581a7fdf90ff33d955b0b8135f71217412ec/R/disease_drug.R) and [gene_fitness.R](https://raw.githubusercontent.com/sigven/oncoEnrichR/3a42581a7fdf90ff33d955b0b8135f71217412ec/R/gene_fitness.R) in the source directory with the prefix `onc-` on each filename. The verifier checks the three source hashes before calling R. It requires network access only for the public workbook and never loads RDS files.

```text
python -I -B -X utf8 docs/literature/cancer-profiles/verify.py --source reference --rscript /path/to/Rscript --java /path/to/java --jar omicsmatic.jar --out cancer-check.json
```
