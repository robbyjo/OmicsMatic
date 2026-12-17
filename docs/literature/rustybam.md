# rustybam interval projection

[P235, Material and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/#p0035)
reports using rustybam 0.1.29 to identify locus coordinates in individual
human haplotype assemblies following alignment. The paper does not specify
the rustybam subcommand, flags or exact intervals. We chose the
[release's target-to-query liftover](https://github.com/vollgerlab/rustybam/blob/fed758f4832bcdf31ba1586088efc8ec904ce0bd/src/liftover.rs)
as a comparison for that operation. The checks use synthetic coordinates.
They do not reproduce the paper's biological results.

## Use existing coordinates

```text
java -jar omicsmatic-0.4.1.jar rustybam liftover --bed targets.bed --paf existing.paf --out fresh-directory
```

The computation is native Java. No external executable or network access
is required. Both input files can be gzip compressed. Coordinates in all
numeric fields are zero-based and end-exclusive.

* Supply tab-delimited BED3 or BED4 with nonempty target intervals. The
  optional name is a single token. The generated label uses the release's
  one-based display form `target:start-end`. Duplicate names are allowed.
* Supply an existing PAF with valid lengths, a `cg:Z:` CIGAR, and consistent
  target and query lengths for each identifier. Use positive runs up to
  2,147,483,647 with `=`, `X`, `M`, `I`, or `D`. The first and last runs must
  consume both coordinates. Block length must include every run. Spliced
  alignments and terminal gaps fall outside this profile.
* Empty lines and lines beginning with `#` are ignored. Both files need data.
  Match names exactly. Check the coordinate systems before combining files.

## Review the output

`requests.tsv` keeps every BED row. `overlaps` counts overlapping input spans
and `mappings` counts returned hits. `MAPPED` covers the requested endpoints.
`PARTIAL` indicates clipping. `MULTIPLE` retains all mappings, including
partial ones. `UNMAPPED` indicates no overlapping span. `GAP_ONLY` indicates
that only gap positions overlap. `BOUNDARY_SKIPPED` flags a lost mapping at
a repeated coordinate when no mapping survives.

`mappings.tsv` lists one row per hit in PAF then BED input order. The two
row numbers count data rows starting at one. Query coordinates always increase
on the forward query axis, including for minus-strand hits. CIGAR follows
increasing target coordinates. Internal gaps are retained and consecutive
identical runs are combined. `aligned_pairs` includes mismatches, as in the
release's trimmed output. Do not interpret it as identical positions.
`block_length` includes internal gaps. Input mapping quality is carried through.

**Review WARNINGS.md before using an interval.** The pinned Linux build
[searches repeated positions](https://github.com/vollgerlab/rustybam/blob/fed758f4832bcdf31ba1586088efc8ec904ce0bd/src/paf.rs#L534-L560)
at insertions using the [compiler's binary search](https://github.com/rust-lang/rust/blob/9d1b2106e23b1abd32fce1f17267604a5102f57a/library/core/src/slice/mod.rs).
A search can land inside an insertion and advance the left endpoint past
a paired position. This can shorten or remove a hit. Java reproduces that
choice using run offsets, without allocating one object per position.
Check the affected BED rows against the input spans. For strict containment
the release may emit an empty ID. Java always preserves the request name.

* **NO_RESULT (0)** means a valid run returned no hits. Review requests and target names.
* **SKIP3 (3)** means an input is unavailable. Restore readable files and retry.
* **FAIL2 (2)** means options or data need correction. Check the named line,
  lengths, tags and coordinates. Use a fresh output directory for each attempt.

The output includes `analysis-status.json` and `manifest.yaml`. Input failures
leave no partial results. This operation does not run alignments, extract
sequence, invert the inputs, select a largest hit or implement other rustybam commands.

## Check the comparison

Use [verify.py](rustybam/verify.py) with Python 3.9 or newer. Run the first
command using the [0.1.29 Linux x86-64 release](https://github.com/vollgerlab/rustybam/releases/tag/v0.1.29)
and pass its JSON to the second command. Use fresh output files.

```text
python3 verify.py --reference ./rustybam --out reference.json
python3 verify.py --java java --jar omicsmatic-0.4.1.jar --baseline reference.json --out comparison.json
```

The verified binary has SHA-256
`0bc41b8fa2e61f63dc53a9b3cd51229aecea5fdf20fe3bb124cdda6b18ac8fa9`.
The 18 cases exercise 812 requests and 1,393 mappings. The check compares
input hashes, multiplicity and sorted rows including strands, both sets of
endpoints, counts and CIGAR. For eight strict-containment cases it separately
requires the original blank ID and the preserved Java label. The tests also
cover compressed files, invalid records, long coordinates and missing inputs.
