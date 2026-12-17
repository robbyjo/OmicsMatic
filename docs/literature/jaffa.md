# JAFFA 1.09 final tables and audit

[Stiff et al.](https://doi.org/10.1038/s41588-024-01929-x) used JAFFA 1.09 in direct mode as one of seven inputs to EnFusion. See [supplementary methods, page 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=7). These Java commands implement the final reporting step on prepared fields. **Original caller execution remains skipped.** The commands cannot analyze reads, reconstruct omitted candidates or establish a diagnosis.

## Check an existing CSV

```text
java -jar omicsmatic.jar jaffa audit --input jaffa_results.csv --out audit
```

Use a new directory and the original header in this order. Both modes also accept gzip files ending in `.gz`.

```text
sample,fusion genes,chrom1,base1,strand1,chrom2,base2,strand2,gap (kb),spanning pairs,spanning reads,inframe,aligns,rearrangement,contig,contig break,classification,known
```

Audit treats each record as an already merged result. It preserves each `known` flag (`Yes` or `-`), recomputes eligibility and confidence, and writes a newly ranked CSV. Input order breaks exact ties. Check the original against `decisions.tsv` before using a corrected table. A match cannot establish the original version, earlier filters, recurrence or grouping.

## Rebuild a report from prepared rows

```text
java -jar omicsmatic.jar jaffa report --input candidates.tsv --known known.tsv --out report
```

Use these two tab-separated files. The first example merges two anonymous rows into one HighConfidence record with three pairs and three reads. The reverse order of the two labels in the second file still gives `known=Yes`.

```text
sample	transcript	spanning_pairs	spanning_reads	chrom1	base1	strand1	chrom2	base2	strand2	gap	inframe	aligns	rearrangement	contig_break	fusion_genes
S1	id1	1	2	chr1	101	+	chr2	500	-	Inf	NA	TRUE	TRUE	25	A:B
S1	id2	2	1	chr1	101	+	chr2	500	-	Inf	NA	TRUE	TRUE	26	A:B
```

```text
gene1	gene2
B	A
```

- Use the exact header and printable ASCII fields without outer whitespace. Coordinates, contig breaks and counts are nonnegative integers without leading zeroes. Values and support totals must be at most 9,007,199,254,740,991. A dash is allowed for spanning pairs. Supply a nonnegative gap in **kilobases** or `Inf`. Use `+` or `-` for strands.
- Use `TRUE` or `FALSE` for flags. Only inframe and rearrangement also allow `NA`. Provide two gene labels without spaces separated by a single colon. Matching is case sensitive. If you omit the optional pair table, a warning explains why all known flags are dashes.
- Report groups within each sample by the original concatenated key `chrom1base1:chrom2base2`. Distinct coordinates can yield the same key. **Inspect any key_collision warning** and the affected groups before interpretation. The representative is the first gene pair in C locale order, then the largest pair count and finally the first input row. Counts sum over the group with dashes treated as zero. An all-dash group retains a dash.
- A missing rearrangement flag on the representative or a gap of 10 kb or less excludes the group. LowConfidence requires positive pairs and at least two reads. An aligned record with either type of support is MediumConfidence, increasing to HighConfidence with both. Other records default to NoSupport. For a gap below 200 kb, any support and a false rearrangement flag override these labels with PotentialRegularTranscript.
- Both commands exclude NoSupport and by default PotentialRegularTranscript. Add `--keep-regular yes` to include the latter. Results sort by High, Medium, Low, then regular, with decreasing total support and increasing gap within each class. Report ties retain first-seen sample order and then key order.

## Resolve warnings before using results

Read stderr, `WARNINGS.md`, `analysis-status.json` and the input and output hashes in `manifest.yaml`.

- **SKIP3** means a required file is unavailable. Restore the indicated file or correct its path. Java needs no JAFFA or R installation for these commands.
- **FAIL2** means an invalid option, malformed table or output problem. Check the indicated row, header and units. Retry with a new directory. Existing destinations are preserved. Failures and skips publish no result tables.
- **NO_RESULT** returns exit 0 with zero retained rows. Check the input count and exclusion reasons. Java preserves the output schema even for empty results.
- **Audit warnings** identify changed labels, shifts in retained-row positions and exclusions. Check the report version and regular-transcript setting. The audit keeps the source file unchanged.

`summary.tsv` contains totals. `members.tsv` links each one-based data row to its representative. `decisions.tsv` includes exclusions, rank, support, known status and original and computed classes. `jaffa_results.csv` contains retained rows. `jaffa_results.temp` is the headerless sample, gene pair, contig and contig break table. For cross-caller comparison, keep samples separate and follow [fusion-reports](fusion-reports.md).

## Reproduce the comparison

Place [make_final_table.R](https://raw.githubusercontent.com/Oshlack/JAFFA/9a269223d4c62f67b4c2c51c20526bb67d07b138/make_final_table.R), [compile_results.R](https://raw.githubusercontent.com/Oshlack/JAFFA/9a269223d4c62f67b4c2c51c20526bb67d07b138/compile_results.R) and the [EnFusion example CSV](https://raw.githubusercontent.com/nch-igm/EnFusion/82aeb7e95cbde33d0b60f525ed8a9287e492cc91/test_data/test/jaffa/jaffa_results.csv) in a local directory. The [verifier](jaffa/verify.py) checks all three SHA-256 digests before executing the original final-table section and full compilation script. Use paths to Java, the JAR and Rscript. If R is unavailable, skip this independent comparison.

```text
python docs/literature/jaffa/verify.py --java PATH_TO_JAVA --jar omicsmatic.jar --rscript PATH_TO_RSCRIPT --sources DIRECTORY --out comparison.json
```

The two-sample exercise has 1,736 synthetic rows. Java and R retained 327 by default and 495 with regular transcripts included. The verifier compares all 18 CSV fields in order, comparing gaps numerically, and all four auxiliary fields. A separate audit reproduced the public fixture's 491 rows, including 27 high, 437 medium and 27 low labels. The fixture's producing version is unknown. These checks do not reproduce the paper's patient-level analyses.
