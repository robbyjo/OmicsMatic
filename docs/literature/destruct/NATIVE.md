# Reviewing jointly called DeStruct breakpoints

`destruct review` assigns each original breakpoint prediction to the populations that have supporting evidence. It preserves both breakends, strands, positions, source type and every original breakpoint column. Multiple libraries may map to one population. Exclusivity is evaluated across the joint input before the minimum-support filter. Samples called independently require a separate breakpoint-matching analysis.

```sh
java -jar omicsmatic.jar destruct review --profile joint \
  --breakpoints breakpoint_table.tsv --libraries breakpoint_library_table.tsv \
  --populations library_populations.tsv --out review

java -jar omicsmatic.jar destruct review --profile p011 \
  --breakpoints COLO320DM__destruct_breakpoints.tsv \
  --read-cells COLO320DM-destruct-reads-cells.csv.gz \
  --support-column num_reads --out p011-reported-reads

java -jar omicsmatic.jar destruct review --profile p011 \
  --breakpoints COLO320DM__destruct_breakpoints.tsv \
  --read-cells COLO320DM-destruct-reads-cells.csv.gz \
  --support-column evidence_reads --out p011-comment-counts
```

**Warnings and required action.** A missing input returns `SKIP3` and names the required file. Invalid columns, unrecognized libraries, duplicate predictions, or aggregate/library count mismatches return `FAIL2`. Check that the inputs came from the same complete joint run and supply a fresh output directory. A completed run writes `WARNINGS.md` when the column ambiguity affects interpretation, cell-comment counts differ from reported DeStruct counts, or no predictions pass. Skipped and failed runs publish no scientific results.

## What counts as support

- In DeStruct, `num_reads` counts discordant fragment likelihood records. `num_unique_reads` deduplicates those records by prediction, library and the two template lengths. The library totals reconcile to the breakpoint totals for both columns. `num_split` is a separate upstream estimate. A raw read-end pair contributes one fragment, so counting two end rows doubles its evidence. The Java library-table mode consumes the upstream counts. [DeStruct source](https://github.com/amcpherson/destruct/blob/fb57c62ba572af744f4f464581d20e85b3075907/destruct/tasks.py), [upstream output specification](https://github.com/amcpherson/destruct/blob/fb57c62ba572af744f4f464581d20e85b3075907/README.md).
- The joint library table must contain `prediction_id`, `num_reads`, `num_unique_reads` and a library identifier. The exporter writes `library`; the manual names `library_id`. The reader accepts either header. The population roster must have columns `library` and `population`, and every observed library must have a mapping. A zero-support or unobserved library does not make a prediction shared. Exclusivity is relative to the supplied joint populations.
- P011’s alternative cell-read input has `prediction_id,library,cell_id,comment`. The authors globally retained the first row per exact `comment`, then counted retained rows and distinct cells for each library–prediction pair. DeStruct's original `num_reads` and `num_unique_reads` remain in the output. The derived `evidence_reads` counts retained comments and `evidence_cells` counts distinct library/cell pairs. No raw sequence is written. Cell evidence has no deduplicated template-length count, so its `evidence_unique_reads` is `NA`. [P011 authors’ figure code and data](https://zenodo.org/records/21725678).
- Both input modes autodetect tab or comma delimiters by the actual header. A `.gz` suffix enables decompression. P011’s four original `COLO320DM_` library identifiers have a built-in condition mapping. Use `--populations` for other library names. The `joint` profile requires a roster and supports `--min-reads`.

## P011 interpretation

The authors called breakpoints jointly in four human COLO320DM populations. They restricted the analysis to sample-specific events and described a minimum of three supporting reads outside the chromosomes implicated in the amplicon. The released code defines the outside-chromosome subset with both endpoints outside chromosomes 6, 8 and 13, and uses canonical chromosomes 1–22, X and Y. It also analyzes events within precise marked amplicon intervals. The native `p011` selection returns the outside-chromosome subset; inspect the full audit or use `destruct region-summary` for within-amplicon analysis. The command recognizes the standard `chr` prefix for otherwise identical chromosome names. [P011 methods](https://doi.org/10.1038/s41586-026-11048-8), [released analysis](https://zenodo.org/records/21725678).

The methods do not name a support column and the deposited plotting code has no explicit three-read comparison. Applying the inclusive threshold to two plausible published measures changes the number of selected outside-amplicon calls.

| Population | Reported DeStruct `num_reads` ≥3 | Distinct read comments ≥3 |
| --- | ---: | ---: |
| T0 | 3,140 | 3,825 |
| 2month_DMSO | 2,642 | 3,178 |
| 1month_sgFANCM | 1,927 | 2,012 |
| 2month_RP2119 | 1,060 | 1,127 |
| Total | 8,769 | 10,142 |

`num_reads` is the default. Use `--support-column evidence_reads` for the comment-count sensitivity or `num_unique_reads` for the separately named upstream PCR-deduplicated measure. Single-population support is evidence of sample specificity within this joint run. It does not establish that a variant newly arose.

## Outputs and verification

- `results/predictions.tsv` retains the full original table, per-prediction evidence, population count and label, oriented breakends, chromosome partition, chosen support count, and disposition. Intrachromosomal span is the absolute difference of the two original positions. Interchromosomal span is `NA`. Rows with a mixed pair of chromosomes or both chromosomes implicated remain available for interval-based work.
- `results/library_support.tsv` contains sparse counts per library and prediction. `results/selected.tsv` contains the complete source and review columns for selected predictions. `results/summary.tsv` tabulates counts by original type, chromosome partition and disposition. The manifest contains input hashes and the library roster.
- The official Mondrian breakpoint tutorial includes three DeStruct tables whose `.csv` files are actually tab-delimited. Its raw read table is headerless, uses numeric library IDs, and carries a per-end filter flag. Across the two libraries, 7,756 unfiltered end rows form 3,878 distinct paired fragments and agree with all 314 library-support entries. Another 396 filtered end rows are excluded. Treat this as an upstream format control; it covers chromosomes 20 and 21 and its read comments resemble simulator output. [Official Mondrian tutorial](https://github.com/mondrian-scwgs/mondrian/blob/9f028c789c460e6b79c74765acee050629832d7a/docs/quickstart/breakpoint_calling.md).
- The scientific study replay uses the original 193,899 breakpoint rows and 1,420,302 cell-read rows, yielding 710,151 distinct comments. Of 192,013 canonical breakpoint predictions, 111,746 have one supporting population, 66,888 have two, 8,404 have three and 4,975 have four. The independent verifier checks complete source and derived rows, library cell counts, selected IDs, population labels and grouped summaries under both interpretations. This is a post-call replay using released predictions. [Original study data](https://zenodo.org/records/21725678).

`NATIVE-REFERENCES.json` includes generation-specific recovery of the original Mondrian input archive and all member hashes. The study reference manifest gives recovery for the author datasets. Extract the original tutorial members, then run the verifier from the repository root with a new working directory and receipt.

```sh
python tools/literature/destruct/native_verify.py --jar omicsmatic.jar \
  --study restored-study --mondrian restored-mondrian/breakpoint_testdata \
  --work new-qualification --receipt new-results.json
```

`NATIVE-VALIDATION.json` binds the comparison to the exact packaged JAR. The verifier uses SQLite to independently retain the first occurrence of each author read comment and aggregate library support. The original read-level data and temporary SQLite database stay in the working directory during verification.
