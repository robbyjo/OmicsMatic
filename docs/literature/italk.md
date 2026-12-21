# iTALK reference and expression matching

**Check the gene symbols, species and assay panel before interpreting a match.** An ordered ligand–receptor pair in a human database establishes overlap only. It does not prove physical contact, identify the source of a row in a combined list, or demonstrate cell communication.

The [lymphoma study](https://doi.org/10.1038/s41588-025-02353-5) used iTALK as one of the sources for a combined reference. Use `italk reference` for that step. The paper does not specify the iTALK revision or attribute individual pairs to sources. The two expression commands below are separate comparisons with the upstream R functions. See the [P167 study notes](spyrrow/P167.md) for the Spyrrow analysis and its limitations.

## Run a checked example

Use the Java CLI jar in place of `omicsmatic.jar` and a fresh output directory for each command. Java uses local tab-separated text. To prepare the four example files, run the [verifier](../../tools/literature/italk/verify.py) from the project root. It compares all 14 cases, including the commands below. It needs Python 3.11 or newer, Java, Rscript and the R packages Matrix, dplyr, tibble and progress. It downloads and checks [seven pinned inputs](../../tools/literature/italk/references.json), including the R functions. Use `--refs DIRECTORY` for an existing set and `--rscript PATH` for a specific Rscript. Keep the example files private and observe the [iTALK license](https://github.com/Coolgenome/iTALK/blob/6d9b3907f00004fcac9514d2726ad68d524a952b/DESCRIPTION).

```sh
python -B tools/literature/italk/verify.py --jar omicsmatic.jar --out comparison.json --examples data
java -jar omicsmatic.jar italk reference --database data/italk.tsv --study data/spyrrow.tsv --panel data/panel.tsv --out selected
java -jar omicsmatic.jar italk top --input data/cells.tsv --stat mean --percent 50 --out ranked
java -jar omicsmatic.jar italk find --database data/italk.tsv --input ranked/genes.tsv --kind mean --class cytokine --out match
```

If you only need the database, use Python and base R to run `python -B tools/literature/spyrrow_sources.py --italk-only --out reference`. Supply `reference/italk.tsv` to Java. If the dependencies cannot be installed, skip data preparation and use an existing verified table. The Java commands run without R. Read stderr, `WARNINGS.md` and `analysis-status.json` before consuming tables. A missing input or an empty reference selection skips analysis with exit 3. Restore the file or check panel overlap. For exit 2, correct the named argument, schema or value and retry in a new directory.

## Select and audit a reference

The exported database has six columns in order, `Pair.Name`, `Ligand.ApprovedSymbol`, `Ligand.Name`, `Receptor.ApprovedSymbol`, `Receptor.Name` and `Classification`. A missing partner symbol marked `NA` excludes that row. Symbols match exactly in ligand-to-receptor order. There is no alias expansion.

* Without `--study`, the command emits distinct complete pairs in first-seen order. With `--study`, supply columns `ligand` and `receptor`. Study order, duplicates and pairs absent from iTALK are preserved. Use `--panel` with a unique `gene` column to require both partners.
* Supply `interactions.tsv` to `spyrrow communication --interactions`. Check `audit.tsv` for the number of matching source rows, distinct classes and retention of every candidate. Inspect `database.tsv` for the original one-based row numbers, classes and membership flags of all complete source records.

| Input | Distinct pairs retained | Also in iTALK | Absent from iTALK |
| --- | ---: | ---: | ---: |
| iTALK alone | 2,575 | 2,575 | 0 |
| Combined Spyrrow reference | 4,026 | 2,572 | 1,454 |
| Combined list with 949 demonstration genes | 727 | 531 | 196 |
| Combined list with 950 panel symbols | 728 | 532 | 196 |

The pinned iTALK table has 2,649 rows, including 17 incomplete records. The remaining 2,632 rows include repeated pairs. Spyrrow supplies 4,028 rows with HLA-E/CD94 appearing three times. The demonstration count object contains 79,364 cells and lacks RAMP2. Adding RAMP2 **to the symbol list only** recovers every one of the 728 published interaction column names in order in both directions. The check uses the released results to identify the panel and compare column identities. It neither imputes RAMP2 expression nor tests the interaction scores.

## Rank expression and find pairs

* `top` accepts `cell_type` and one unique numeric column per gene, with finite values. Groups follow first appearance. Select `mean` (default) or `median` and an integer percentage from 1 to 100 (default 50). The count per group rounds up. Ties use the original gene order and stop at that count. Means use compensated sums. Medians keep cell values in memory. Read `genes.tsv`.
* `find` takes `gene`, `cell_type` and either `exprs` for `--kind mean` or `logFC` and `q.value` for `--kind deg`. Supply finite numbers and q-values in [0, 1]. Choose one class from `cytokine`, `checkpoint`, `"growth factor"` and `other`. With `--other` the two inputs are crossed in both directions. Exact duplicate results collapse. The DEG branch excludes pairs where both logFC values equal 0.0001, following the upstream sentinel rule. Apply any desired significance filter yourself. A successful empty search yields a header and warning in place of matches. Consult `matches.tsv`.

For the [rawParse](https://github.com/Coolgenome/iTALK/blob/6d9b3907f00004fcac9514d2726ad68d524a952b/R/rawParse.R) check, the verifier takes the first 48 cells from each of seven lineages in the demonstration object. Mean at 50% produced 3,325 rows and median at 21% produced 1,400. The [FindLR](https://github.com/Coolgenome/iTALK/blob/6d9b3907f00004fcac9514d2726ad68d524a952b/R/FindLR.R) comparisons cover all four classes. There were 5,118 mean matches and 4,294 matches in a separate fabricated two-table DEG control. Identity and order agreed with R. Maximum absolute numerical difference was below 3.56 × 10⁻¹⁴. The reference run reported 18 many-to-many join warnings. Review repeated symbols and cell types before interpreting match counts.
