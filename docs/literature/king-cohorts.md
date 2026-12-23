# Review duplicate candidates across two cohorts

Use `study-stats king-cohorts` to check a KING report against a complete two-cohort roster. The Java workflow accepts existing reports on any supported platform. It can also run the original private Windows KING 2.2.7 release on a merged human autosomal PLINK dataset.

**Protect the inputs and results.** Genetic similarity alone cannot establish that two records belong to the same person. Identical twins can also match. Confirm identity and eligibility independently. Inspect the cohort labels and report coverage before applying any proposed exclusions. Keep individual reports, manifests, logs, rosters and decisions private.

## Try the example

Use a new output directory for each run. This [synthetic example](../../examples/king-cohorts/) has five records and three pair rows. Run these commands from the repository root with your JAR path.

```sh
java -jar omicsmatic.jar study-stats king-cohorts --source kin0 --input examples/king-cohorts/kin0.tsv --roster examples/king-cohorts/roster.tsv --prefer-group NACC --out preview
java -jar omicsmatic.jar study-stats king-cohorts --source kin0 --input examples/king-cohorts/kin0.tsv --roster examples/king-cohorts/roster.tsv --prefer-group NACC --review examples/king-cohorts/review.tsv --out reviewed
```

The preview writes `review.tsv` with a pending decision per unordered pair and `pairs.tsv` with the original order, groups and repeated pairs. It makes no selection. For your own data, fill in a copy of the review and repeat the run with the same inputs and `--review`. The example confirms one ROSMAP/NACC overlap. The reviewed result removes only `R1 r101` and keeps the other four records. Removing every second ID would instead remove `N1 n101` and `R2 r102`. See the three affected records in `members.tsv`.

## Use your own data

All input tables must have a header and tab-separated fields. Use exact, case-sensitive identifiers without spaces, quotation marks or control characters. Include family IDs even if individual IDs happen to be unique.

* `--roster` requires `FID IID GROUP`. Supply one row per record including isolated samples, two group labels, and the exact preferred group name with `--prefer-group`. Each FID and IID together must be unique. Use an already eligible roster.
* `--source kin0` reads `FID1 ID1 FID2 ID2` from a headered KING kinship report and ignores other statistics. Use the actual column names. Some Windows reports lack a header. Verify their schema independently before preparing a headered copy. The command rejects headerless input.
* `--source con` expects the four ID columns plus `N N_IBS0 N_IBS1 N_IBS2 Concord HomConc HetConc`. Counts must sum to N. The command checks finite concordances and the printed IBS2 fraction. A supplied table alone cannot verify the other two ratios against genotypes.
* `--source seg` expects the four IDs plus `IBD1Seg IBD2Seg PropIBD InfType`. It checks the two fractions and the printed IBD proportion against half of IBD1 plus IBD2. This report and the concordance report are separate from a kinship report.
* `--review` uses `FID1 ID1 FID2 ID2 DECISION`. Supply one row per unique pair, with either orientation. If the roster, study criteria or underlying calls change, review again. The upper bound is two million input pair rows. Check memory before using large files.

| DECISION | Effect for this pair |
| --- | --- |
| `same-person` | A confirmed cross-cohort overlap retains the preferred record. Resolve multiple matches or within-cohort ambiguity separately. |
| `distinct` | No exclusion through this pair. Other decisions involving these records still apply. |
| `keep-first`, `keep-second` | Retain the explicit member of the review row and remove the other. Use only with an independently justified choice, such as a reviewed twin pair. |
| `pending` | Skip selection until every decision has been made. |

The reviewed run writes `keep.tsv` and `remove.tsv` with FID and IID in roster order, including isolated records among those kept. No genotype file is changed. The output review is oriented to the first observation of each pair. The explicit keep label follows that orientation. Multiple matches for a confirmed identity and contradictory requirements to keep and remove one record stop the run. This is a review of supplied candidates. For a separate numerical kinship screen see [PLINK and KING](plink-king.md).

## Generate original reports privately

Obtain your own permitted [KING 2.2.7 Windows executable](https://www.kingrelatedness.com/history.shtml) for research use and follow the [runtime instructions](HISTORICAL_KING_INTEGRATION.md). The runner requires Windows x86-64 and checks the exact executable digest. No program is bundled or automatically installed. Use an already harmonized, QCed PLINK dataset with its .bed, .bim and .fam files together. The FAM must match the complete roster. Supply distinct A/C/G/T alleles, unique marker IDs and strictly increasing positive positions within sorted chromosomes 1 through 22. Check genetic build and marker density yourself.

```sh
java -jar omicsmatic.jar study-stats king-cohorts --source king227 --input cohort.bed --king PRIVATE/king.exe --report con --roster roster.tsv --prefer-group NACC --out duplicate-check
java -jar omicsmatic.jar study-stats king-cohorts --source king227 --input cohort.bed --king PRIVATE/king.exe --report seg --roster roster.tsv --prefer-group NACC --out segment-check
```

The runner stages copies in temporary space, checks file hashes, invokes `--duplicate` or `--ibdseg --degree 2` and preserves the original report and log on success. The default timeout is 3,600 seconds. Set `--timeout` in whole seconds. Java independently recounts the returned duplicate pairs and checks all three concordances against BED. Check the log for coverage. This audit cannot identify missed pairs or independently establish inferred segments. A valid header-only .con with a no-duplicates message gives an empty preview. A missing report cannot support adjudication. To apply a review without rerunning KING, use the saved `original.con` or `original.seg` with the corresponding table source.

## Interpret P130

See [the article and script audit](king-cohorts/PAPERS.md). The article describes retaining NACC for confirmed shared participants. The deposited script comments that no duplicates were found in one check. The original segment command in our controls produced .seg. The R script reads a different .kin0 file. Its provenance and downstream application remain unresolved.

**Do not apply `second-ids.txt` as an automatic exclusion list.** Only the kin0 mode writes this diagnostic. It exports every FID2 and ID2 separated by a space, without a header, including repeats. The reviewed ledger shows the number of appearances and the change if every second ID had been excluded. Digit-only identifiers require particular care. The original R reader wrote `2 3` for the test values `002 003`. Java preserves `002 003` to maintain an exact roster join. Reconcile any conversions at the source.

## Test sensitivity to genotype errors and partial overlap

Run the [additional control](../../tools/literature/king_cohorts/sensitivity.py) on the panel generated by the verifier.

```sh
python -B tools/literature/king_cohorts/sensitivity.py --panel NEW/panel --dest SENSITIVITY --java PATH_TO_JAVA --jar omicsmatic.jar --king PRIVATE/king.exe
```

This 26-record control removes calls and changes some genotypes in one replicate. Another constructed record shares only the first half of a chromosome with its original. These are artificial changes for testing the report readers.

The duplicate screen found the imperfect replicate at 97.675% concordance over 53,425 jointly called SNPs. The segment screen missed that replicate and labeled the partial match `FS` with IBD2 fraction 0.4957. This label reflects the constructed segment. It supplies no evidence of a real sibling relationship. Both screens found two exact duplicates. The review retained both partial-match records. With the same group preference, the duplicate report led to 23 retained records and the segment report to 24. Check which pairs reached review before comparing the lists.

## If analysis stops

Read the terminal, `WARNINGS.md` and `analysis-status.json`. **SKIP3** means a needed input or eligible runtime is missing, or decisions are pending. Restore the input, supply a permitted executable or use an existing report, and resolve the pending reviews. **FAIL2** means a check failed. Correct the named input, roster, conflicting choice, executable hash or report discrepancy. Use a new output path for the retry. Neither outcome publishes a partial partition.

## Reproduce the checks

[The validation summary](king-cohorts/RESULTS.json) records checksums, counts, software and limits. It contains no individual genotype or study records. The [panel builder](../../tools/literature/king_cohorts/panel.py) uses the pinned chromosome 1 European 1000 Genomes Phase 3 reference and the GEUVADIS label intersection. It selects 24 people and 53,960 SNPs, then deliberately repeats four people with separate IDs across groups A and B. These are constructed overlaps. No NACC or ROSMAP genotypes are used.

| Control | Observed result |
| --- | --- |
| [Archived synthetic KING input](king-historical-development/VALIDATION.json), 16 records | Both screens found the known shared pair. Retaining either preferred cohort gave 15 records. |
| Public-genotype control, 28 records | Both screens found all four intended overlaps. Two preferred records were first and two were second. Either preference retained the correct 24 distinct people. |
| First 12 records from that panel | No duplicates. The original .con contained only its header. Preview left decisions open. Reviewing the empty candidate list kept all 12. |
| P130 R step 10 | The original script and Java agreed on 118 archived kinship rows, three example rows and four rows with a repeated pair. The digit-only discrepancy above was preserved. |

The [verifier](../../tools/literature/king_cohorts/verify.py) compares the adapter with direct invocations, checks both orientations, verifies original report bytes and tests recovery. Use a private scratch directory. Supply Python 3.11 with NumPy 1.26.4, a Java executable, the private original KING runtime, Rscript with data.table and magrittr, the [v0.11 code archive](https://zenodo.org/records/11090130) and a data directory with `1000G.EUR.QC.1.{bed,bim,fam}` and `expression.gz`. See the [genotype](cellect/ORIGINAL-REFERENCES.json) and [expression](allelicseries/ADAPTER-REFERENCES.json) reference pins. No extraction of personal identifiers from P130 is needed.

```sh
python -B tools/literature/king_cohorts/verify.py --java PATH_TO_JAVA --jar omicsmatic.jar --king PRIVATE/king.exe --rscript PATH_TO_RSCRIPT --archive np_phewas-v0.11.zip --data REFERENCES --out NEW
```

The R comparison executes the unmodified, hash-checked step 10 using a placeholder for the unused phenotype input. It tests the table projection only. The same results were observed with R 4.4.1, data.table 1.14.10 and magrittr 2.0.3 and with R 4.6.1, data.table 1.18.6.1 and magrittr 2.0.5. Use a compatible R library. The archived Windows data.table binary failed to load under R 4.6.1. Neither environment establishes the original cohort or the full historical analysis.
