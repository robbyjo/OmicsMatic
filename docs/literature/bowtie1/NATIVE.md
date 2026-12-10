# Inspect a Bowtie 1 nucleotide reference index

`bowtie1 inspect` reads the indexed reference names, sequence lengths and nucleotides from a Bowtie 1 forward index. This lets a Ribo-seq analyst check the rRNA depletion and transcript alignment references separately, even if the original FASTA has moved. P001 deposited its worm transcript FASTA. The qualification uses that reference and the study’s reconstructed rRNA reference.

```console
java -jar omicsmatic-0.4.1.jar bowtie1 inspect --index refs/transcripts --format summary --out transcript-summary
java -jar omicsmatic-0.4.1.jar bowtie1 inspect --index refs/rrna --format names --out rrna-names
java -jar omicsmatic-0.4.1.jar bowtie1 inspect --index refs/transcripts --format fasta --across 80 --out transcript-sequences
```

Supply the prefix before `.1.ebwt` or `.1.ebwtl`, and a new output directory. Java chooses the small index when both are present. Add `--large-index` to select the large one. Small indexes use 32-bit offsets and large indexes use 64-bit offsets. No Bowtie installation is required for these three outputs.

| Format | File | Required forward members | Contents |
| --- | --- | --- | --- |
| `names` | `names.txt` | `.1` | One full indexed FASTA header per line, in reference order, including any description. |
| `summary` | `summary.tsv` | `.1` | Suffix-array sampling interval, prefix-table width and one numbered line per sequence with its full name and length in bases. |
| `fasta` (default) | `reference.fa` | `.1`, `.3`, `.4` | Uppercase indexed bases with ambiguous stretches expanded to N, wrapped at 60 bases by default. |

The original wrapping option accepts positive column counts. The 1.3.1 packed-reference path handles `--across 0` and `--across -1` by emitting up to 60,000 bases per line. The Java reader supports these choices. It reads the byte order of the primary index and the run table independently, including genuine `bowtie-build --big` output.

An index retains the reference that Bowtie built. Original line breaks, lower-case masking and IUPAC ambiguity identities cannot be recovered. A nucleotide run may span packed-byte boundaries between sequences. The reader uses the run table for leading and internal ambiguous positions and the primary reference lengths for trailing ones. Bowtie 1.3.1 omits entirely ambiguous and empty input sequences when building ordinary nucleotide indexes. Its assertion-enabled inspector can also abort on references consisting only of single-base unambiguous runs. Java recovers those retained bases and records the behavioral difference in `WARNINGS.md`. A summary uses only primary metadata, including for these references.

**If inspection cannot finish**, open `WARNINGS.md` in the requested output directory. Exit 3 identifies a missing required member. Restore the matching members from the same build or regenerate the index from the correct FASTA. Exit 2 identifies an invalid header, truncated file, inconsistent compressed lengths or unsupported colorspace input. A failed reconstruction publishes no partial FASTA. Successful manifests record SHA-256 hashes of the members used. Structural checks can detect mismatched sizes and record counts. A trusted source checksum can also detect a changed base packed into an otherwise valid index.

Native inspection covers the default packed-reference path. To build an index, align reads, or invoke the original inspection executable, use `build-original`, `align-original` and `inspect-original` with an installed Bowtie release. A historical study’s aligner version and its alignment parameters belong to that analysis. The file-format comparison here uses Bowtie 1.3.1.

The packaged Java reader matched original output byte-for-byte in all 26 comparisons. The full ordered reference names and bases matched the input FASTA for all 20,145 worm transcripts (25,698,117 bases) in both index widths and all 22 rRNA records (10,674 bases).

The normal-entry comparison checks exact names, summaries and FASTA bytes on original-built small, forced-large and mixed-endian run tables. The source-backed unit fixtures include gaps, empty and all-ambiguous records, header descriptions and damaged data. [Comparison record](NATIVE-COMPARISON.json) · [Reproducible comparator](../../../tools/literature/bowtie1/qualify_native.py) · [Bowtie inspector](https://github.com/BenLangmead/bowtie/blob/73821b466021616d0773539ec06867c968b677e9/bowtie_inspect.cpp) · [Index geometry](https://github.com/BenLangmead/bowtie/blob/73821b466021616d0773539ec06867c968b677e9/ebwt.h) · [Packed reference format](https://github.com/BenLangmead/bowtie/blob/73821b466021616d0773539ec06867c968b677e9/reference.h)
