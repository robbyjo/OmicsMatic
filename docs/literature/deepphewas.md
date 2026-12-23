# DeepPheWAS phenotype counts

Use `phewas deep` to assign selected non-sex-specific phenotypes from prepared human ICD‑10 records. It runs locally in Java. The comparison uses [DeepPheWAS 0.7.1](https://github.com/Richard-Packer/DeepPheWAS/blob/5674e9c5c9ef7936a05a5917664d2c3ba787ae74/R/phecode_generating.R#L21-L66). [Ray et al.](https://doi.org/10.1016/j.ajhg.2025.06.001) did not report a release. The older `phewas map-codes` operation uses a different R package and different tables.

**Skip replication of R053 without authorized data and matching definitions.** The paper required more than one matching ICD‑10 code. It does not settle how to handle identical observations, repeated dates or duplicated map entries. Review these choices before inferring case status. Keep individual identifiers, dates and outputs in private storage.

## Run locally

Supply these two tab-separated files with headers. Keep the identifiers and codes as text.

* `people.tsv` has one unique, nonmissing `eid` per eligible person, including people without events.
* `events.tsv` contains `eid`, `code`, `date` (YYYY-MM-DD) and `source`. Provide already prepared main and secondary hospital records (`ICD10_1` and `ICD10_2`) and mortality records (`MD`). Matching is exact, including punctuation and case. Other sources, unmapped codes and missing identifiers, dates or codes (empty or `NA`) are counted and dropped with warnings. A nonmissing event identifier outside the roster fails the run.

Download the pinned [ICD‑10 CSV map](https://raw.githubusercontent.com/Richard-Packer/DeepPheWAS/5674e9c5c9ef7936a05a5917664d2c3ba787ae74/inst/extdata/phecode_map_rollup_ICD10.gz) and [definition TSV](https://raw.githubusercontent.com/Richard-Packer/DeepPheWAS/5674e9c5c9ef7936a05a5917664d2c3ba787ae74/inst/extdata/phecode_definitions.gz). Compare the two SHA-256 values with [the verified inputs](deepphewas/RESULTS.json). The command also accepts custom maps with `ICD10,PHECODE` and definitions with `phecode`, `sex_num` (empty or `NA` for the requested targets) and `l1,u1,l2,u2,l3,u3` columns. Use zero pairs for unused ranges. Tables may be gzipped. Supply the numeric identifiers for your selected phenotype panel explicitly.

```sh
java -jar omicsmatic.jar phewas deep --input events.tsv --roster people.tsv --map phecode_map_rollup_ICD10.gz --definitions phecode_definitions.gz --phecodes 250.2,134 --min-records 2 --out assigned
```

## Interpret the files

Read **WARNINGS.md** if present. **SKIP3** means a required file is unavailable or no requested target was observed. Restore readable files and check the target panel, map and source labels. **FAIL2** means the options or input are invalid. Correct the reported problem and use a fresh output directory. Failed and skipped runs yield no assignment tables.

* `phenotypes.tsv` lists each observed target in requested order, then every person in roster order. `package_count` counts joined rows including duplicate map links. Positive matches take priority over exclusions. Those with no match receive `NA` if another mapped phecode falls within any of the three inclusive exclusion intervals, otherwise zero. `earliest_date` is the earliest target match or `NA`.
* `source_records` counts each event row once per target. The default minimum of one treats all positive counts as cases. With `--min-records 2`, a single source record is labelled `below_threshold` and left out of both cases and controls. Repeated input rows count separately, even on the same date. This optional rule is an explicit interpretation. For example, one B83 row joins to phecode 134 twice in the pinned map, yet remains a single source record.
* `summary.tsv` separates cases, controls, exclusions, below-threshold individuals and excess map matches. Review the totals before applying any study-specific case minimum. `manifest.yaml` records input checksums and event counts. Targets without matches are omitted with a warning.

## Reproduce the software comparison

With Python 3, Java 17 or newer, R, dplyr 1.1+ and lubridate available, run `python tools/literature/deepphewas/verify.py --jar omicsmatic.jar`. Use `--sources DIR` for offline input with both compressed references and `phecode_generating.R` in one folder. Otherwise the verifier fetches the three pinned files into temporary storage and checks them before sourcing R. It builds an artificial roster and events spanning every key in the map. It compares counts, earliest dates and exclusions by participant and phenotype with the original R function, then independently checks the two record thresholds. [Comparison results](deepphewas/RESULTS.json) include the input hashes and conditions.

This operation starts with prepared events and a user-selected target panel. Raw hospital extraction, ICD‑9, sex-specific and composite phenotypes, global control exclusions, population selection, the study’s 100-case filter, association testing and Mendelian randomization remain outside this command. The published 1,312 aggregate outcomes cannot validate participant-level assignments.
