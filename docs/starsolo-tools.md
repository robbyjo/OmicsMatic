# STARsolo original source and native Java audits

[Call cells from a raw matrix with STARsolo EmptyDrops_CR](literature/starsolo-emptydrops.md) in Java. Use full mode for all nonempty barcodes. Standalone compatibility omits the last nonempty column as the original loader does. Check WARNINGS.md for rank-only results.

**Scoped integration with nine qualified source profiles.** This workflow uses the unmodified
original STAR 2.7.11b Linux x86_64 static executable. It is distinct from the bulk
`star-tools` command and from Cell Ranger. Historical paper releases and recipes
are retained as separate catalog gaps; an unresolved author placeholder is never
filled from a modern default.

The [qualification record](literature/starsolo-workflow-validation/QUALIFICATION.json)
identifies the exact retained producer for every profile: whole core counts,
TopCells rank/ties, literal whitelist conversion, directional UMI deduplication,
Uniform/EM fractional quantification, both embedded-barcode mates, WASP BAM tags,
and all nine original reads across two gzip lanes. All nine have matching
Windows/Linux native evidence. There are 29 passing unit tests, a genuine fresh
source replay and ten expected failure/skip controls. A final output-path
preflight change was separately checked with a fresh whole-input source run,
both native hosts and an actual refusal; scientific commands and all other
workflow source were unchanged. This does not qualify every option combination.

```text
java -jar omicsmatic-0.4.1.jar starsolo-tools --request REQUEST.json --out NEW_DIRECTORY --no-config
java -jar omicsmatic-0.4.1.jar starsolo-tools --verify PRIVATE_BUNDLE --scratch NEW_DIRECTORY --no-config
java -jar omicsmatic-0.4.1.jar starsolo-tools --replay PRIVATE_BUNDLE --request REQUEST.json --out NEW_DIRECTORY --scratch NEW_DIRECTORY --no-config
```

Source execution requires Linux x86_64 Java and executable `/usr/bin/setsid` and
`/usr/bin/prlimit`. Supply an existing permitted original executable and an entire
annotated index produced by `star-tools --method index`. The analysis command
does not install software or silently replace releases. Downloads and installs
can be performed separately where the operating environment permits them.
Native saved-bundle verification uses the exact producing JAR and new scratch;
it does not need to execute STAR or reread the external complete index.

**Multiple input lanes require an output directory on a Linux filesystem that
supports FIFO files.** Original STAR creates named pipes for comma-separated
lane lists. A WSL `/mnt/c` or `/mnt/d` output on NTFS can fail with original
source exit 112. Keep all inputs and the whole index unchanged and use a NEW
`--out` on a permitted Linux filesystem. The entire owned analysis stays under
that root; an external temporary-directory escape is not enabled. A complete
saved bundle can be copied with all bytes preserved for portable verification.
The failed NTFS attempt remains retained and is not an admitted analysis.
Original STAR also generates shell-based multi-lane read diagnostics, so the
owned output path must use ASCII letters, digits, `/`, `_`, `.` and `-`.
Unsupported output names are refused before source execution. Original input
paths and biological identifiers remain literal and are not renamed.

## Warnings and required actions

Every run writes **WARNINGS.md** and **analysis-status.json** in its new output.
Failure also writes **FAILURE.json**, a stack trace and original process logs.

| Outcome | Meaning | Required action |
| --- | --- | --- |
| SKIP3, exit 3 | Exact prerequisite missing, forbidden or unsupported on the execution host; dependent source analysis skipped | Supply the exact permitted prerequisite separately, or keep the dependent analysis skipped |
| FAIL2, exit 2 | Invalid original input, failed source process, changed bytes, numerical error or exceeded declared capacity; no complete result | Preserve originals and failed evidence, resolve the named cause and use a new output |
| Complete scoped result, exit 0 | Original source completed and whole native admission checks passed | Review literal input ledgers, all source summaries, filtered barcode populations and warnings before interpretation |

Do not truncate reads, reduce the index, rename identifiers, change a golden
result, replace NaN/Inf with zero, or force cell cardinality to obtain a pass.
Failed checks and source omissions remain evidence, with explicit scope.

* **TopCells is a source rank threshold with ties.** STAR 2.7.11b can retain more
  than N cells for `TopCells N`; the independent `TopCells 1` fixture retained
  two. The failed exact-one expectation is preserved. Read the actual complete
  filtered barcode population; no exact-N guarantee is made.
* **Whitelist conversion can change source identifiers.** Native ledgers retain
  every original token. `canonical-ACGT-required` refuses invalid tokens without
  repair. Explicit `upstream-literal` passes the entire original file unchanged
  and records original STAR conversion, omission, sorting and deduplication.
  For example, original `NNNN` can become an extra `AAAA` column through source
  partial-code behavior. A projected column does not validate the original token.
* **WASP requires BAM in this release.** Only original VCF column 10 is read; the
  explicitly declared sample must match that header, and FORMAT must start with
  GT. All original variants, fields and extra sample columns are retained.
  There is no sample-selection option, column reordering or generated VCF subset.
  Literal passing/failing `vW` tags and absent tags are counted. Missing tags are
  unassessable. No downstream WASP or Picard duplicate filter is applied by Java.
* **Nonfinite descriptive QC stays unassessable.** Source summary strings such as
  `-inf` and `NoMulti` remain literal. Nonfinite QC metrics are listed explicitly
  in the native report and warnings; they are not valid numeric evidence.
  Every matrix count must still be finite and nonnegative.
* **Source omissions are not negative biological evidence.** Unknown/ambiguous
  barcodes, invalid/homopolymer UMIs and unreported reads remain represented in
  captured originals and the full input ledger. Source correction, deduplication,
  cell calling and fractional quantification remain original STAR decisions.

## Explicit request

Requests are closed JSON objects: unknown/missing fields, repeated keys,
unresolved placeholders and nonfinite numeric parameters are refused. Each
artifact has exactly `file`, `bytes`, and lowercase `sha256`. Source paths are
canonical absolute Linux paths; complete original bytes must match the trusted
identity. The original runtime is 7,187,536 bytes, SHA256
`36e94b899a56b0ea5de5d65e722f55bc552b6713bd2d1e83a5c2abbd06c9881a`.
The upstream archive is `STAR-2.7.11b.tar.gz`, SHA256
`3f65305e4112bd154c7e22b333dcdaafc681f4a895048fa30fa7ae56cac408e7`.

| Object | Required fields |
| --- | --- |
| Root | `schema_version` = 1; `version` = `2.7.11b`; `runtime_binary`; `index_manifest`; nullable `whitelist`; `lanes`; `pairing_rule`; `whitelist_policy`; `barcode_geometry`; `scientific`; `capacity`; `process_limits` |
| Each lane | `cdna_read1`; nullable `cdna_read2`; nullable `barcode_read` |
| Barcode geometry | `cb_start`, `cb_length`, `umi_start`, `umi_length`, `barcode_mate`, `barcode_read_length`, `clip5p_bases`, `clip3p_bases` |
| Scientific | `features`, `strand`, `barcode_match`, `umi_dedup`, `umi_filtering`, `multimappers`, `cell_filter`, `two_pass`, nullable `junctions`, `sjdb_overhang`, `alignment`, `wasp`, `threads`, `seed` |
| Cell filter | `mode`; complete numeric `parameters` array |
| Alignment | `format`, `attributes`, `ends_type`, `multimap_max`, `score_min`, `match_min`, `score_fraction`, `match_fraction`, `unique_mapq`, `intron_min`, `intron_max`, `adapter_clipping` |
| WASP | `mode`, nullable `vcf`, explicit `samples` array; `SAMtag` requires exactly the original first sample |
| Capacity | `maximum_file_bytes`, `maximum_decoded_input_bytes`, `maximum_fragments`, `maximum_line_bytes`, `maximum_axis_entries`, `maximum_matrix_entries`, `maximum_numeric_characters`, `maximum_numeric_scale`, `sort_memory_records`, `maximum_sort_bytes`, `maximum_sort_files`, `maximum_workspace_bytes` |
| Process limits | `wall_millis`, `address_space_bytes`, `cpu_seconds`, `file_bytes`, `open_files`, `workspace_bytes`, `file_count`, `processes`, `threads`, `sampled_rss_bytes`, `monitor_millis` |

`pairing_rule` is `exact-token` or explicit `slash-mate`. Literal headers remain
captured either way. `barcode_mate` 0 means a separate barcode read after one or
two cDNA reads; 1 or 2 means barcode bases embedded in that paired cDNA mate.
Clipping arrays must declare one value per cDNA mate. All lanes use the same
layout. The whole original FASTQ bytes are captured; native decompression is
lossless and checks every gzip member, CRC, truncation and trailing garbage.

Typed source choices include Gene/GeneFull variants, SJ, Velocyto, explicit
barcode/UMI algorithms, Unique/Uniform/Rescue/PropUnique/EM multimapping,
None/TopCells/CellRanger2.2/EmptyDrops_CR cell filters, Basic discovery or an entire
supplied junction file, optional retained SAM/BAM and built-in WASP tagging.
Acceptance of an option does not establish every parameter combination or every
historical paper recipe. See the implementation's closed request validation and
the scoped qualification record before relying on a particular configuration.
`adapter_clipping` uses the original names `Hamming` or `CellRanger4`;
Hamming with the source default `-` adapter sequences performs no adapter matching.

None cell calling takes zero parameters; TopCells takes one; CellRanger2.2 takes
three; EmptyDrops_CR takes ten in the original source order. All numeric values
are explicit. Source and native workspace byte limits must agree. A capacity
failure refuses the complete analysis rather than admitting a prefix.

## Retained evidence and native checks

The private bundle retains the exact request and producing JAR identity, captured
original compressed/plain inputs, unchanged staged reads, every fragment's four
literal FASTQ lines as hex, CB/UMI geometry status, every whitelist/VCF/junction
row, original source outputs and process limits/logs. The entire external index
component population is hashed before and after execution. Full gene/contig
metadata remains captured for portable checks; the complete genome is never
replaced by a subset.

Native Java inspects every original raw matrix and every source-produced filtered
matrix, including physical stored zeros, empty barcode columns, duplicate gene
symbols, full feature order and exact decimal totals. It refuses duplicate matrix
coordinates and checks every filtered value against its literal raw barcode and
feature. Original supplemental `UniqueAndMult-*` matrices are raw-only. Matrix
sorting uses bounded disk scratch, removed on successful native admission; failed
scratch remains retained. SJ's original owned feature links remain represented,
with complete literal byte views for matrix inspection.
`filtered: null` means no filtered matrix is available for that quantifier. Its
`all_filtered_values_equal_raw` flag is true only after a real filtered comparison;
a false flag with a null matrix is not a count disagreement or biological result.
Original cDNA-file base totals include embedded barcode bases before clipping.

Saved-bundle verification checks the entire sealed member population, recomputes
literal input ledgers and native count/summary/SAM checks in new scratch, and
leaves the saved bundle unchanged. Fresh replay first verifies that evidence,
then requires the same complete original byte identities, settings and capacities;
only explicit relocation to identical artifacts is allowed. It executes the
original source again. Integrity hashes do not authenticate a producer.

The original STAR MIT notice is included in the JAR and runtime capture. The Java
whitelist projection is attributed to the pinned original `SequenceFuns.cpp` and
`ParametersSolo.cpp`; source quirks are retained deliberately. No original runtime,
genome, private input or raw scientific trace is distributed in the source repository.
