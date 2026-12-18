# R006 caller reports and EnFusion concordance

[Stiff et al.](https://doi.org/10.1038/s41588-024-01929-x) used seven callers in an acute myeloid leukemia study. Two native Java operations check existing reports. A third [exact-breakpoint review](statistical-workflows/ENFUSION.md) handles the additional evidence described in the [supplementary methods, page 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=7).

**Scope.** Use the report commands for retrospective analysis only. They do not execute callers, analyze reads, make diagnoses or establish final study eligibility. The paper does not identify the EnFusion release. The comparison uses [EnFusion 1.0.0](https://github.com/nch-igm/EnFusion/tree/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/SCRIPTS/R). CICERO here is the fusion caller. The single-cell package with a similar name is unrelated.

## Audit published evidence

```text
java -jar omicsmatic.jar fusion-reports published --input lists.tsv --out counts
```

Use a tab-separated table. Start each displayed group with a unique anonymous ID. An empty first field continues the preceding group. Keep each physical cell on its own line. A comma may terminate a cell. Even if it is absent, the following cell starts a new token. An empty token inside a cell is invalid.

```text
event	tools
e01	starFusion, fusionCatcher
	mapSplice, arriba
e02	jaffa, CICERO, fusionMap
```

- `events.tsv` separates physical list count, mentions, distinct callers and whether the group reaches three callers.
- `members.tsv` gives each canonical caller and its multiplicity. Repeated spellings count as one vote.
- `callers.tsv` reports total groups, groups with only that caller, groups that would drop below three without it, and the total still reaching three after removal.
- `pairs.tsv` reports intersection and union counts for all 21 caller pairs. Zeroes are explicit.

[Supplementary Table 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx) contains **49 displayed groups across 80 physical lists**. Columns A through E have matching merged ranges for 31 groups that span two rows. Each pair of lists is disjoint. Thirty first cells end with a comma. F59 and F60 share the same layout but lack that separator. Preserve their cell boundary. The [workbook check](fusion-reports/study.py) compares both interpretations.

| Counting unit | One | Two | Three | Four | Five | Six | Seven | At least three |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Displayed groups | 0 | 0 | 2 | 5 | 13 | 10 | 19 | 49 |
| Physical lists | 11 | 19 | 3 | 9 | 38 | 0 | 0 | 50 |

Both interpretations preserve 284 mentions. Only 34 distinct partner and position combinations are visible. No participant key is available. Do not interpret these units as counts of patients. Removing any one of FusionCatcher, MapSplice or STAR-Fusion drops two displayed groups below three. Removing any one of the other four leaves all 49 above or at that threshold. These are within-table comparisons. They cannot estimate caller sensitivity or confirm the paper's other review criteria.

## Combine existing reports for one sample

```text
java -jar omicsmatic.jar fusion-reports combine --input reports.tsv --out comparison
```

Use one report per caller. The manifest has two tab-separated fields. Relative paths resolve next to the manifest. A partial set produces an explicit warning. A missing file named in the manifest skips the whole comparison. Keep different samples separate.

```text
caller	file
FusionMap	FusionDetection.FusionReport.Table.txt
JAFFA	jaffa_results.csv
```

The reader selects only labels and numerical evidence. Match each input to the [reference importer](https://github.com/nch-igm/EnFusion/blob/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/SCRIPTS/R/utils_import.R) and [field definitions](https://github.com/nch-igm/EnFusion/blob/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/SCRIPTS/R/utils_equalize.R). Use headered TSV except where indicated. Column numbers start at one. Study versions identify reported software. The available test files do not independently establish the version that produced each file.

| Caller | Study version | Columns used for concordance | Displayed groups |
| --- | --- | --- | ---: |
| Arriba | 1.2.0 | 24 columns. First two labels and the sum of columns 12–14. | 37 |
| CICERO | 0.3.0 | 28 columns or the exact 55-column [0.3.0 final report](cicero-fusion.md). Sum readsA and readsB. Use the first symbol of geneA and geneB. In final reports, NA retains its support rank without voting, even with an alias. | 38 |
| FusionCatcher | 0.99.7c | Partner symbol columns and Spanning_pairs. See the [native 0.99.7c report commands](fusioncatcher.md) for filtering and summary checks. | 47 |
| FusionMap | Unknown | KnownGene1, KnownGene2 and column 3. Mono identifies the runtime. See [human FusionMap filters](fusionmap.md). | 34 |
| JAFFA | 1.09 direct | CSV. Split fusion genes on a colon. Sum spanning pairs and spanning reads. | 44 |
| MapSplice | 2.2.1 | Headerless 62-field report with optional trailing field. Partner labels in 61 and 62 and coverage in 5. [Assign or audit partners](mapsplice.md) before combining reports. | 35 |
| STAR-Fusion | 1.6.0 | Split FusionName on two hyphens. Use JunctionReadCount. | 49 |

Use `--aliases names.tsv` only for a curated, unambiguous mapping with columns `alias` and `symbol`. Use one row per alias. Resolve chains and conflicts first. The comparison preserves other labels exactly and performs no database lookup. Check sample identity, table layout and the label dictionary before interpreting apparent disagreement.

The [ranking rules](https://github.com/nch-igm/EnFusion/blob/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/SCRIPTS/R/utils_add_ranks.R) preserve file order for JAFFA and STAR-Fusion. Other callers use descending evidence with ties in input order. Rank each entire report before removing duplicates. Within each caller the smallest rank wins for an unordered pair, even when the supplied order differs. The [overlap rule](https://github.com/nch-igm/EnFusion/blob/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/SCRIPTS/R/utils_results.R) uses two callers. The separate R006 criterion uses three.

- `ranks.tsv` preserves original labels, one-based data-row index, numerical evidence, rank, total rows and whether that row represents the pair.
- `consensus.tsv` includes singletons and reports distinct callers and mean retained rank. Order is descending caller count, ascending mean rank, then lexical pair. This command uses Java string order regardless of the system locale.
- `evidence.tsv` links each retained vote back to the original caller and row. Within a pair the ordering uses rank, report size, descending support and canonical caller name.

**Do not treat these unordered pairs as matched breakpoints.** Multiple breakpoints can share a pair. For the separate R006 selection criteria use [study-stats enfusion](statistical-workflows/ENFUSION.md) with the required exact coordinates, strands, evidence and background frequencies.

## Failures and offline verification

**SKIP3** means a required local file was unavailable. Restore the named file. **FAIL2** means the invocation or data need correction. Inspect stderr and any `WARNINGS.md` and `analysis-status.json`. Fix the indicated row or file and retry in a new directory. Failed and skipped comparisons publish no numerical tables. Successful runs also record interpretation limits.

The verifiers use Python 3.11+, openpyxl, Java 17+ and R with dplyr, tibble and readr. In a single directory place the original workbook above and the nine files listed in [controls.py](fusion-reports/controls.py). The [offline verifier](fusion-reports/verify.py) checks SHA-256 before comparing results.

```text
python -I -B docs/literature/fusion-reports/verify.py --source DIRECTORY --java JAVA --jar JAR --rscript RSCRIPT --out NEW.json
```

The [upstream examples](https://github.com/nch-igm/EnFusion/tree/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/test_data/test) cover five report layouts. Arriba has synthetic controls only. The additional [CICERO release comparison](cicero-fusion.md) covers the full final table separately. Alias destinations must be resolved symbols. The [R comparison](fusion-reports/reference.R) uses anonymous projections and synthetic reports with pinned import, label, count, ranking and overlap calculations. The Java reader also consumes the five original files directly. Both paths yield 941 rows, 711 retained votes and 650 pairs. Of these, 23 have at least two callers and 14 have at least three. Synthetic controls across all seven layouts yield 44 rows, 23 retained votes and 10 pairs.

[JAFFA report processing](jaffa.md) checks an existing final CSV or rebuilds it from prepared fields. [CICERO ranking](cicero-fusion.md) produces a final report from an annotated table. Original read processing for both remains unverified. [FusionCatcher](fusioncatcher.md) adds prepared evidence merging, final junction filtering and summary verification. [MapSplice partner annotation](mapsplice.md) compares reported labels with same-strand genes in a human GTF. [FusionMap](fusionmap.md) adds human report filters, normalization, fuzzy-group aggregation and paired interval checks. Keep legacy transcript IDs separate from gene symbols. Report compatibility does not establish patient-level predictions or study retraining.
