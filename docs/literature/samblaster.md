# Duplicate handling in grouped SAM files

Use `samblaster remove` for the duplicate removal step described in [R006](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) and [P180](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/). The Java command uses the [0.1.25 duplicate rules](https://github.com/GregoryFaust/samblaster/tree/89b1ac17303bb7b65b2da062a64b846e0706d36a) on existing alignments. R006 identifies that version in its [supplement, page 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=9). P180 does not specify a release and describes a separate Picard marking step. Neither paper establishes all runtime options.

```sh
java -jar omicsmatic.jar samblaster remove --input aligned.sam --out filtered
java -jar omicsmatic.jar samblaster mark --input aligned.sam.gz --out marked
```

**Read WARNINGS.md and analysis-status.json before using alignments.sam.** No external installation is needed for the command.

## Input and output

Supply a plain or gzip-compressed UTF-8 SAM file. Use a `.gz` suffix for gzip. The native command reads existing records, preserves their order and writes plain SAM with a new OmicsMatic program header. It does not open binary BAM or CRAM files or produce the original tool’s side outputs.

- Provide unique `@SQ` sequence names and positive lengths. Preserve the original dictionary and its order. Supply each query name in one contiguous block. A coordinate-sorted file can split mates across blocks. The command rejects a query that recurs after another block.
- Use one intended duplicate-comparison unit per invocation. Neither read-group tags nor library labels separate otherwise identical signatures. Quality and mapping quality do not choose the winner. The first group with a signature wins.
- `mark` sets bit 0x400 on every record in each repeated group, including associated secondary, supplementary and unmapped records. Existing marks are retained. `remove` drops every record carrying that bit, including pre-existing marks. If only one record of an input pair is premarked, removal can leave its mate behind.
- `summary.tsv` counts groups and records separately. New duplicate groups count repeated signatures. Previously flagged records and newly flagged records are disjoint counts. The output file is `alignments.sam`. `manifest.yaml` records the input digest and settings.
- The engine streams one query block at a time and keeps distinct names and signatures in memory. Heap requirements grow with both counts. If memory is insufficient, provide a larger Java heap. Do not split an analysis unit into independent pieces, since duplicates can span them.

## Duplicate rules and limits

For mapped pairs, primary records determine both ends. Each end uses the reference, strand and unclipped 5′ position. Forward reads use the start minus leading hard and soft clips. Reverse reads use the last reference position plus trailing clips. Deletions and skipped regions consume reference positions, and insertions do not. Swapping mate order leaves a pair’s signature unchanged.

A mapped singleton or the mapped side of an orphan uses the left unclipped position regardless of strand. When a paired record occurs alone it must be mapped and declare its mate unmapped. Doubly unmapped groups create no signature. The command checks the fields needed for this comparison. It is not a general SAM validator. Use canonical decimal integer fields. The Java command rejects ambiguous primary assignments, invalid mapped coordinates and malformed CIGAR lengths.

**Review the version-specific indexing warning.** Version 0.1.25 combines padded reference positions in bins of 2²⁷ bases. The [source’s index calculation](https://github.com/GregoryFaust/samblaster/blob/89b1ac17303bb7b65b2da062a64b846e0706d36a/samblaster.cpp#L671-L706) uses the number of full bins. On a dictionary shorter than one padded bin the normalized first end’s strand can be lost, and the final partial bin can also create collisions. The Java implementation retains that behavior. Inspect `mark` output before using `remove` where this matters. Do not use a reduced reference dictionary for a whole-genome comparison.

| Option | Behavior |
|---|---|
| `--max-read-length 500` | Sets padding per reference end. Longer mapped reads generate a warning. Coordinates outside the padded reference are rejected. Changing padding can change the result. |
| `--ignore-unmated yes` | Bypasses new duplicate detection for incomplete groups missing required primary records. Existing marks still apply. Default is `no`. |
| `--accept-dup-marks yes` | Uses only existing 0x400 bits. No new duplicate groups are detected. An input dictionary is optional in this mode. Default is `no`. |

## Warnings and errors

- **SKIP3** means the input is missing or inaccessible. Restore the file and retry with a new directory. Do not run dependent steps without an output.
- **FAIL2** means validation, processing or publication failed. Correct the named problem and retry with a fresh directory. A failed input check publishes no alignment table.
- **NO_RESULT** means there are no output alignment records. Check for header-only input and pre-existing flags before interpreting the summary. A header alone does not establish any coverage.

## Independent comparison

The [comparison script](samblaster/verify.py) requires Python 3.10 or later and a local [SAMBLASTER 0.1.25 executable](https://github.com/GregoryFaust/samblaster/releases/tag/v.0.1.25). If installation is unavailable, skip this optional comparison. The native command has no dependency on the original executable.

```sh
python docs/literature/samblaster/verify.py --jar omicsmatic.jar \
  --reference /path/to/samblaster --out comparison.json
```

The script compares all alignment lines and original header lines. Each program appends its own provenance line. Seven synthetic panels run through both modes. The records contain only coordinates, flags and tags, with no sequence or quality strings. The mixed panel has 7,103 records in 3,200 groups. Both implementations identify 1,127 duplicate groups and retain 4,614 records in removal mode. The small dictionary gives ten duplicate groups in a case that gives nine on a larger dictionary. These are software checks. The studies’ original records were not rerun.
