# Historical leeHom adapter

The command runs the historical C++ program specified by the study and preserves its calls, FASTQ files, BAM tags, and summary. P025 names v.1.1.5. P071’s deposited BAM program headers identify revision fa36f20 and its multi driver. Both source revisions predate the repository’s top-level GPLv3 license addition. The private installer fetches the chosen upstream sources, verifies both submodule revisions and builds the two executables locally. The Java adapter verifies the executable against its installation receipt on every run. [P025 source](https://github.com/grenaud/leeHom/tree/v.1.1.5) · [P071 source](https://github.com/grenaud/leeHom/tree/fa36f20cd8720ebb596c155a8ea1bdd716a7e69e) · [Source, licenses and qualified builds](ORIGINAL-SOURCE.json)

## Build and run

Use Linux with Git, CMake, GNU make, G++, zlib development headers, and a writable private directory. The installer runs without root privileges. The P025 build uses GNU++11 and the P071 build uses GNU++98. Each destination must be new. [Installer](../../../tools/literature/leehom/install_runtime.sh)

~~~sh
sh tools/literature/leehom/install_runtime.sh p025 "$PWD/leehom-p025"
java -jar omicsmatic-0.4.1.jar leehom original \
    --revision p025 --runtime "$PWD/leehom-p025" \
    --r1 rawAncientDNA.f1.gz --r2 rawAncientDNA.f2.gz \
    --adapter-forward AGATCGGAAGAGCACACGTCTGAACTCCAG \
    --adapter-reverse GGAAGAGCGTCGTGTAGGGAAAGAGTGTAG \
    --ancient-dna true --out altai-result
~~~

Use the matching local install directory with `--runtime` or `OMICSMATIC_LEEHOM_RUNTIME`. You may also supply a separately verified executable with `--executable` and `--executable-sha256`. Use `--r1` alone for single-end FASTQ, or `--bam` for BAM with adjacent mates. The adapter supports historical adapters, chimeras, keys, quality offset, the fragment length prior, original-record retention, alignment input, and multi-threading. See `leehom original --help`.

For P071, select `--revision p071 --min-overlap 11 --min-length 30` and the adapters and chimera list recorded for that library. The optional selector counts positions spanned by both mates after successful key removal and writes a separate eligible FASTQ or BAM. It joins original consensus records to the raw mate lengths using a private temporary SQLite index. Selection works with both the serial driver’s normalized names and the multi driver’s raw first-mate headers. Conflicting lengths under one read name generate an explicit failure.

**Historical total warning.** The multi driver increments its paired FASTQ total in the worker and again during output. These increments are unsynchronized. Its displayed total can approach twice the physical cluster count, and percentages use this run-specific denominator. Treat the independently counted input and category counts as the physical counts when checking a report. The adapter retains each source summary verbatim. [Worker and writer](https://github.com/grenaud/leeHom/blob/fa36f20cd8720ebb596c155a8ea1bdd716a7e69e/src/leeHomMulti.cpp) · [Original counter implementation](https://github.com/grenaud/leeHom/blob/fa36f20cd8720ebb596c155a8ea1bdd716a7e69e/src/MergeTrimReads.cpp)

**SKIP3** reports a missing input, missing original runtime, or a binary that fails its version/checksum check. Restore the indicated file or run the installer for the exact revision. If installation is unavailable, record this analysis as skipped. **FAIL2** reports malformed inputs, incompatible settings or a caller/selection failure. Check `WARNINGS.md` and `caller.log`, correct the reported condition and rerun with a new output directory.

## Measured Altai benchmark

The authors deposited a paired BAM and two FASTQs with 50,000 Altai Neandertal clusters. All three reference objects have a recorded Git blob ID, byte size, a SHA-256, and a fully read-back GCS generation. Download each generation privately and verify its SHA-256 before analysis. [Authors’ benchmark](https://github.com/grenaud/leeHom/blob/v.1.1.5/README.md) · [Generation-pinned restoration data](ORIGINAL-REFERENCE.json)

The published paired settings produced 40,540 merges with trimming, 7,376 overlap merges, 1,955 retained pairs, and 129 failed chimeras. In single-end mode, 39,588 reads were trimmed. The lognormal-prior example produced 40,367 merges with trimming and 7,471 overlap merges. The independent comparison uses a private fixed-clock run to replay the original random choices. Ordinary runs remain clock-seeded. In a separate ordinary-clock control, 220 bases across 199 merged reads differed from the fixed-clock call. Every changed base was one of two conflicting observed bases with equal input quality. All quality strings matched. The release 1.3.1 sensitivity run preserved the historical category counts and added its zero-valued UMI category. [Historical replay](ORIGINAL-COMPARISON.json) · [Ordinary-clock and 1.3.1 sensitivity](ORIGINAL-SENSITIVITY.json)

In the P071-revision Altai control, both input formats yielded 47,916 merged clusters. The 11-base overlap and 30-base length criteria retained 46,493. There were 250 below the overlap threshold and 1,423 below the length threshold, including 250 below both. The verifier reconstructs the overlap from the original physical mate lengths and checks the sequence and qualities of every selected molecule. [Comparison code](../../../tools/literature/leehom/original_compare.py) · [Private output recovery](ORIGINAL-RETENTION.json)
