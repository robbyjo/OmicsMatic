# ukbtools relatedness pruning

[Zou et al., Nature, R041](https://pmc.ncbi.nlm.nih.gov/articles/PMC13083251/) used `ukb_gen_samples_to_remove()` from ukbtools 0.11.3 in the relatedness pruning step. The Java command takes eligible participant identifiers and existing KING kinship estimates. Use it separately for each eligible roster. Kinship estimation, phenotype definition, CNV filtering and association testing are outside this command.

## Run

```sh
java -jar omicsmatic-0.4.1.jar ukbtools prune --samples eligible.tsv --pairs relatedness.txt --cutoff 0.0884 --out selected
```

* Supply a tab-separated `eligible.tsv` with a column named `eid`. Include everyone eligible, even participants absent from the pairs. Keep IDs unique and nonempty. Match them literally in both files, preserving any leading zeros. Missing identifiers and whitespace within identifiers are unsupported.
* Supply a whitespace-delimited pair table with `ID1 ID2 HetHet IBS0 Kinship` or the reduced `ID1 ID2 Kinship` header. HetHet and IBS0 do not affect this selection. Keep the original column order, pair orientation and row order. Both input files can be gzip-compressed with a `.gz` suffix.
* Use a new output directory and protect these outputs as participant-level data. Java runs without R or a network connection.

For example, with eligible IDs 101 through 106, this table removes 101 first, then 105. Participant 106 stays in the roster.

```text
ID1 ID2 Kinship
101 102 0.21
103 101 0.14
103 104 0.0884
104 105 0.09
```

## Decision rules and interpretation

The implementation follows the [0.11.3 source in genetics_qc.R](https://rdrr.io/cran/ukbtools/src/R/genetics_qc.R) and [archived source distribution](https://cran.r-project.org/src/contrib/Archive/ukbtools/ukbtools_0.11.3.tar.gz). It keeps candidate edges only when both IDs are eligible and the coefficient strictly exceeds the cutoff. Equality at the study default of 0.0884 passes the unrelatedness check. Missing kinship values `NA` and `NaN` drop out with a warning.

The greedy step counts endpoints in the surviving rows. While the largest count exceeds one, remove an ID with that count and drop all its edges. Ties use the first surviving occurrence when reading the first ID column from top to bottom, then the second. This order changes as rows disappear. The Java priority queue updates the affected counts and ranks at each deletion. Once only disjoint pairs remain, remove each named `ID2` in surviving row order. This final choice uses no random draw.

**Review the pair table before reuse.** Repeated rows count repeatedly and a self-pair contributes two endpoints. Input reordering or switching the columns can change which individuals are excluded. The result clears all supplied above-threshold eligible pairs. A maximum-size unrelated set is not guaranteed.

## Output and recovery

* `removed.tsv` contains the exclusion vector in source order. `kept.tsv` contains eligible IDs in roster order after exclusions.
* `decisions.tsv` records the step, ID, current endpoint count, rule and supporting column and pair record. Pair records count nonblank data rows starting at 1.
* `summary.tsv` counts exclusions in sequence by missing kinship, cutoff, then eligibility, followed by the number of qualifying pairs and participant totals. Confirm that any zero-pair result makes sense for your sample.
* **SKIP3** means an input file is unavailable. Restore that file and rerun in a fresh output directory. **FAIL2** means incorrect parameters, invalid input or failure during execution. Fix the reported issue and use a fresh directory. Inspect standard error and, when written, `WARNINGS.md` and `analysis-status.json` before using the results.

## Independent comparison

Use Python 3.11 or newer, Rscript with dplyr and tidyr, and a packaged JAR. From the literature directory run the following with a new work path and receipt.

```sh
python ukbtools/verify.py --java /path/bin/java --jar omicsmatic-0.4.1.jar --rscript /path/bin/Rscript --work ukb-check --receipt ukb-check.json
```

The verifier downloads the CRAN archive or accepts `--archive /path/ukbtools_0.11.3.tar.gz`. It checks SHA-256 for the archive and source file before sourcing the original R functions unchanged. The archive hash is `031def0cc9e7959173fc016a4c81cf0146eef7248652255009e8e861af4fb7c8`. The receipt records R and package versions, code hashes, output checksums, case counts and exit codes.

The eleven synthetic cases include overlapping families, changing ties, reordered rows and columns, disjoint pairs, missing or out-of-roster values, the exact boundary, a custom cutoff, duplicate edges, a self-pair and empty input with a header. The verifier compares eligible pair counts, ordered removals and retained IDs, and checks exits 0, 2 and 3. No controlled UK Biobank data were used or reproduced.

The local comparison used R 4.6.1, dplyr 1.2.1 and tidyr 1.3.2. Both packages reported a Windows build under R 4.6.2. Across all cases the two implementations agreed on 668 active rows, 304 removals and 382 retained IDs. Totals count the same test participants again across repeat scenarios.
