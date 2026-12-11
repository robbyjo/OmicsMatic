# Native Mondrian input manifests and breakpoint reports

`mondrian manifest` reads the sample structures declared in Mondrian v0.0.93. `mondrian cell-counts` and `mondrian vcf-records` implement two output transformations used in its DeStruct branch. Both operate on existing breakpoint data. The upstream version of Mondrian used for the COLO320DM study was unreported. [Breakpoints WDL](https://github.com/mondrian-scwgs/mondrian/blob/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb/mondrian/breakpoint_calling_destruct.wdl) · [Nested DeStruct workflow](https://github.com/mondrian-scwgs/mondrian/blob/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb/mondrian/imports/workflows/breakpoint_calling/destruct.wdl) · [Nature study](https://doi.org/10.1038/s41586-026-11048-8)

## WDL inputs

```text
omicsmatic mondrian manifest --inputs alignment.json --out alignment-inventory
omicsmatic mondrian manifest --inputs breakpoints.json --check-files true --out checked-inventory
```

Use fully qualified WDL keys from a single `AlignmentWorkflow`, `DestructWorkflow` or `BreakpointWorkflow` inputs file. `inputs.tsv` contains one row per referenced file role. Alignment rows retain the cell, flowcell, lane and paired FASTQ roles. Primary and supplementary reference files retain their declared genome names and versions. The breakpoint profiles keep the shared matched-normal files, per-sample tumour BAMs and indices, sample metadata, reference assets, and optional blacklist. Source chromosome order is recorded in `manifest.yaml`. Duplicate sample or cell/lane entries remain visible and trigger a warning. [Official alignment example](https://github.com/mondrian-scwgs/mondrian/blob/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb/tests/alignment.json) · [Alignment input types](https://github.com/mondrian-scwgs/mondrian_tasks/blob/fd483ac603a1a001cca8bf8be4d66ac2e9e2c962/mondrian_tasks/types/alignment.wdl) · [Breakpoint input types](https://github.com/mondrian-scwgs/mondrian_tasks/blob/fd483ac603a1a001cca8bf8be4d66ac2e9e2c962/mondrian_tasks/types/breakpoint.wdl)

The default inventory preserves declared paths. With `--check-files true`, relative paths resolve against the input JSON's parent directory and local files must be readable. Remote URIs remain available to the execution backend. For execution, sample, cell, lane, flowcell, reference and chromosome identifiers and the filename prefix must begin with a letter, digit or underscore. Subsequent characters may also include a dot, colon, plus or hyphen.

## Cell support from breakpoint reads

```text
omicsmatic mondrian cell-counts --reads destruct_read_table.tsv.gz --out cell-counts
```

Supply the headerless eight-column read table in upstream order: prediction ID, library ID, fragment ID, read end, sequence, quality, read comment, filtered flag. The operation strips all leading plus signs from the comment, takes the part before the first `:CB_` as the read ID and takes the first following token as the cell ID. With repeated delimiters it uses the token between the first two. It removes filtered rows, deduplicates by prediction, cell and read ID across all libraries, then counts surviving reads per prediction and cell. A private temporary SQLite index bounds memory use. The output `cell-counts.tsv` is sorted by numeric prediction ID and cell ID. QC totals and warnings identify untagged and filtered rows. For a table entirely lacking cell tags, the output contains its header and an actionable warning. [Original ExtractCounts implementation](https://github.com/mondrian-scwgs/mondrian_utils/blob/6930bcb526ccb85542b6e9bb463065a699db3c08/mondrianutils/breakpoint_calling/destruct_extract_cell_counts.py)

## Variant records from existing calls

```text
omicsmatic mondrian vcf-records --breakpoints somatic_breakpoints.tsv --sample-id SA123 --out records
omicsmatic mondrian vcf-records --breakpoints COLO320DM__destruct_breakpoints.tsv --missing-rearrangement true --out released-records
```

The required columns are `prediction_id`, `chromosome_1`, `position_1`, `strand_1`, `chromosome_2`, `position_2`, `strand_2`, `type`, `rearrangement_type` and `num_reads`. Use `--delimiter csv` for comma-delimited files. Plain text and gzip inputs are supported. `records.tsv` contains the ten VCF record columns in source order before reference-dependent headers, sorting, compression and indexing. Deletions and duplications each produce one position-ordered record with signed length. Inversions, foldbacks and translocations each produce two strand-aware breakend records. [Original converter](https://github.com/mondrian-scwgs/mondrian_utils/blob/6930bcb526ccb85542b6e9bb463065a699db3c08/mondrianutils/breakpoint_calling/destruct_csv_to_vcf.py)

**Interpret the source fields carefully.** The original converter uses the current breakend record's own ID for `MATEID`. Use shared `DESTRUCT_ID` and the `_A` and `_B` labels to pair rows. The original `GT:DV` value is always `./.:2`; consult `INFO/SUPPORT` for the supplied number of reads. P011's released joint call table omits `rearrangement_type`. The explicit option `--missing-rearrangement true` writes a missing-value dot for that annotation and reports how many predictions were affected. Review `WARNINGS.md` alongside the records. [Published study deposit](https://doi.org/10.5281/zenodo.21725678)

All commands use a new output directory. Missing local prerequisites produce **SKIP3** with the path to restore. Malformed records produce **FAIL2** with the field to correct. A failed run publishes its status and diagnostics without partial scientific tables.

## Validation on public data

The released COLO320DM table contains 193,899 predictions. Across those predictions, 118,444 deletions and 2,548 duplications each produced one record. The 19,391 inversions and 53,516 translocations each produced two records. The Java output and the unchanged original converter matched in all ten columns and in source order across **266,806 records**. Both comparisons marked the absent rearrangement annotation with a dot. P011's original VCF and historical Mondrian version are unavailable. The private study archive preserves one table labeled `COLO320DM_joint`. [Quantitative comparisons](NATIVE-VALIDATION.json) · [Study archive verification](NATIVE-STUDY-ARCHIVE.json)

The genuine SA123 somatic control supplied rearrangement annotations for 216 predictions. All 350 Java records matched the original converter in order. The same 350 complete records also matched the final sorted, compressed VCF after accounting for sort order. The publicly deposited SA123 raw read table yielded no cell groups in either implementation. Its 7,756 unfiltered rows had no barcode delimiter and 396 rows were filtered. A separate ten-row tagged control gave four groups containing five distinct supporting reads. All 68 file roles in the three official WDL examples matched the independent manifest projection, and every one of the 26 inputs in the materialized alignment control was verified. [Official controls](https://github.com/mondrian-scwgs/mondrian/tree/ee04cc070212faea9ea6b7b3f83cfa97bf7b66cb/tests) · [Source breakpoint data](https://mondriantestdata.s3.amazonaws.com/breakpoint_testdata.tar.gz) · [Independent checker](../../../tools/literature/mondrian/verify_native.py)
