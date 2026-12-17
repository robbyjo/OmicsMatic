# GO-Elite pruning for human GO enrichment results

In [R006](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/), the authors used GO-Elite within AltAnalyze to reduce redundancy in Gene Ontology results with the Ensembl 100 database. See [Supplementary Methods, page 13](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=13) and the [GO-Elite method](https://pmc.ncbi.nlm.nih.gov/articles/PMC3413395/). The supplement does not specify the software revision, rank metric or pruning thresholds.

`go-elite prune` implements the ontology filtering, branch selection, cross-path exclusion and result ordering steps in Java. Start from one prepared over-representation analysis (ORA) and its matching GO index. The command does not estimate enrichment, map genes to terms, infer a background population or download a database.

```text
java -jar omicsmatic-<version>.jar go-elite prune --terms human-GO.txt --paths built_go_paths.txt --method z-score --min-changed 3 --min-z 1.96 --max-p 0.05 --max-members 100000 --out pruned
```

Use a new output directory. No Python installation is needed to run this command.

## Inputs and settings

* `--terms` accepts the [MAPPFinder ontology format](https://github.com/nsalomonis/altanalyze/blob/64f77a77fb3c947bd5eaaaf759bfac2ab0a1b498/mappfinder.py#L719-L749), including its optional preamble. Use the 11 tab-separated columns shown below. The tenth field can be `FisherExactP` or `PermuteP`. Supply unique GO IDs with the `GO:` prefix and seven digits. Keep the measurements from one contrast together.
* `--paths` takes the AltAnalyze [built_go_paths.txt](https://github.com/nsalomonis/altanalyze/blob/64f77a77fb3c947bd5eaaaf759bfac2ab0a1b498/import_scripts/OBO_import.py#L246-L258) index with tab-separated `Path` and `ontology_id` columns. A path such as `1.4.12` encodes a hierarchy of nonnegative integers. Each path identifies one term. An ID may have several paths. Preserve them all, in their original order. The index accepts both prefixed IDs and seven-digit IDs. Use the exact ontology release associated with the ORA. For the R006 setting, obtain the corresponding archived AltAnalyze build alongside Ensembl 100.

Example ORA file with synthetic IDs and measurements

```text
Ontology-ID	Ontology Name	Ontology Type	Number Changed	Number Measured	Number in Ontology	Percent Changed	Percent Present	Z Score	PermuteP	AdjustedP
GO:0000001	Parent	biological_process	10	50	100	20	50	4	0.003	0.07
GO:0000002	Child A	biological_process	6	15	20	40	75	6	0.001	0.03
GO:0000003	Child B	biological_process	3	10	25	30	40	3	0.01	0.08
```

Corresponding synthetic index

```text
Path	ontology_id
1	GO:0000001
1.1	GO:0000002
1.2	GO:0000003
```

The example uses the [software command-line defaults](https://github.com/nsalomonis/altanalyze/blob/64f77a77fb3c947bd5eaaaf759bfac2ab0a1b498/GO_Elite.py#L2142-L2180). The [command-line count adjustment](https://github.com/nsalomonis/altanalyze/blob/64f77a77fb3c947bd5eaaaf759bfac2ab0a1b498/GO_Elite.py#L2786-L2790) makes the minimum changed count inclusive. A term passes when at least three genes changed, membership is at most 100,000, Z exceeds 1.96 and the raw P value is below 0.05. `AdjustedP` is carried through. Supply your own cutoffs when the original analysis specifies them.

## Interpreting the output

The [original pruning functions](https://github.com/nsalomonis/altanalyze/blob/64f77a77fb3c947bd5eaaaf759bfac2ab0a1b498/GO_Elite.py#L368-L688) support three scores. `z-score` ranks by Z, `gene` by Number Changed, and `combination` by Z × log₂(Number Changed). A leading ancestor that scores at least as high as every passing descendant wins its branch. Otherwise separate branches compete independently. In an unbranched tail the deeper path wins a tie between descendants. These rules retain both children in the example with Z ranking and only the parent with gene-count ranking.

* `elite.tsv` contains the retained rows, ordered by decreasing Z and then decreasing GO ID, even when another pruning score was used.
* `decisions.tsv` gives one row per input term in input order, including path count, ranking score and outcome. Review `no_path` entries and the first cutoff that failed. `pruned` indicates no winning path. `excluded_related` records the final exclusion across paths. A term that wins on one path can lose on another. A zero count gives an undefined combination score, marked NA on the filtered row.
* Keep both input files with their hashes and order. The original `link_goid` can ignore the first related list when the winner sorts first by ID. Later lists for that winner are merged. Java uses the deterministic passing-leaf order of the checked Python 3 comparison. Historical Python 2 dictionary order may differ for repeated winners.

**Read WARNINGS.md when present and check analysis-status.json.** A completed run with an empty elite table warrants a threshold and database check. SKIP3 means restore the indicated missing input and retry in a fresh directory, or skip this analysis if it remains unavailable. FAIL2 means fix the indicated data or options, including duplicate terms, conflicting passing paths, nonfinite scores or a wholly unmatched index. Failed and skipped analyses do not publish partial tables.

## Reproducing the comparison

Save the pinned [GO_Elite.py source](https://raw.githubusercontent.com/nsalomonis/altanalyze/64f77a77fb3c947bd5eaaaf759bfac2ab0a1b498/GO_Elite.py) byte-for-byte under `SOURCE`. Run [verify.py](go-elite/verify.py) with Python 3.11 or newer and fresh work and receipt paths.

```text
python docs/literature/go-elite/verify.py --source SOURCE --java JAVA_EXE --jar JAR_FILE --work NEW_DIR --receipt NEW.json
```

The verifier checks the source SHA-256 before loading the result importer and pruning functions. It adapts Python 2 print statements and newline mode and supplies compatibility helpers for the synthetic TSV files. The comparison covers all passing identifiers, retained fields and row order over four synthetic ontology graphs with 13,733 input rows and 16,060 paths. The Z, count and combination rankings retained 3,580, 4,204 and 4,590 rows respectively. These are software checks. No patient data or original R006 ontology results were analyzed.
