# Count reads crossing an assembly boundary

Use `winnowmap support` to count HiFi and Oxford Nanopore (ONT) reads that span a proposed join. The command runs in Java on existing base-aligned PAF files. It needs no external mapper. To produce compatible alignments, see [Map reads with Winnowmap 2.03](ORIGINAL.md).

In the P164 mouse study, Francis et al. used both platforms to check assembly joins. The paper does not give a complete list of join coordinates or numerical support thresholds. Choose and report your own positions and filters. The example values below illustrate a check on one boundary.

## Prepare two tab-separated files

Save the following as `alignments.tsv`. Each path must be unique and may be absolute or relative to the manifest. Use either platform or both. Supply plain PAF or gzip with a `.gz` suffix.

```text
platform	paf
HiFi	mouse-hifi/alignments.paf
ONT	mouse-ont/alignments.paf
```

Save the next table as `boundaries.tsv`. Give each row a unique ID. Position 100 means the boundary immediately after the first 100 bases of the named target. With a 25-base flank, the test covers the zero-based half-open interval `[75,125)`.

```text
id	target	position
join1	chr19	100
```

Set `JAR` to your OmicsMatic JAR path and choose a new output directory.

```sh
java -jar "$JAR" winnowmap support \
  --alignments alignments.tsv --boundaries boundaries.tsv \
  --target-sizes C57.fa.fai --min-flank 25 --min-mapq 20 \
  --alignments-type primary --out mouse-support
```

All PAFs must use the same target assembly. The optional `--target-sizes` file is a FASTA index or headerless TSV beginning with target name and positive length. It verifies even targets without alignments. Mapped rows need the original `tp:A` and `cg:Z` tags. Preserve `nn:i` because Winnowmap excludes ambiguous columns from the reported PAF block length.

The default flank is 1 base per side. The default `primary` filter accepts types `P` and `I`. Choose `all` to include `S` and `i`. The minimum MAPQ ranges from 0 to 254 inclusive. Unknown MAPQ 255 passes only at the default minimum of 0.

## Interpret the counts

`support.tsv` reports alignment counts and distinct read counts per boundary and platform. One alignment must span the entire interval. Separate pieces of a split read cannot jointly satisfy the test.

| Criterion | What one alignment must show |
| --- | --- |
| `geometric` | The reference span covers both flanks, even across deletions or skips. |
| `aligned` | Each tested target base has an aligned query base. Insertions and substitutions are allowed. |
| `gap_free` | The aligned criterion holds and no insertion lies strictly inside the interval. Insertions exactly at either edge are allowed. |

Read names identify molecules across all files for one platform. A read can count in both strand columns but only once in `aligned_reads`. Inspect `platforms.tsv` for unmapped and filtered rows.

**Check zero counts before drawing conclusions.** `insufficient-reference-flank` means the target ends inside the requested window. `target-unseen-in-paf` means the platform has no mapping to that target. Even `observed-target` can yield zero qualifying reads after filtering. Check target names, reference lengths, coverage and filters.

**SKIP3** means a prerequisite is missing. Restore the named file. **FAIL2** means the check failed. Correct malformed tables, PAF tags, coordinates or options. Read the console and, when present, `analysis-status.json` and `WARNINGS.md`. Retry in a new directory. Neither skipped nor failed jobs supply usable counts.
