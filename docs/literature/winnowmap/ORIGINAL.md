# Map reads with Winnowmap 2.03

OmicsMatic runs two external programs. Install Winnowmap 2.03 and the meryl bundled with that release. Check that `winnowmap --version` prints `2.03` and `meryl --version` prints `meryl snapshot (v1.0)`. Put both on `PATH`, or supply the path to the relevant binary with `--executable` for alignment or `--meryl` for repeat counting.

Francis et al. used Winnowmap in the P164 mouse study to compare chromosome assemblies, inspect reads crossing joins and map flanks of 87 GRCm39 autosomal gaps to the new C57BL/6J assembly. The commands below illustrate mapping HiFi and ONT reads to one reference. Exact study repeat lists and per-join commands were not reported.

## Generate a repeat list

Set `JAR` to your OmicsMatic JAR path. Use a new output directory for each command.

```sh
java -jar "$JAR" winnowmap repeats-original \
  --reference C57.fa --k 15 --distinct 0.9998 --threads 4 --out mouse-k15
```

The default `--distinct 0.9998` selects counts strictly above meryl's threshold for distinct k-mers. Choose a fraction strictly between 0 and 1. The output `repetitive-kmers.txt` is plain text with an uppercase A/C/G/T k-mer and positive integer count per row. Keep the list with the exact reference and record both checksums. The wrapper cannot detect a list from another reference with the same k-mer length.

## Align the queries

```sh
java -jar "$JAR" winnowmap align-original \
  --reference C57.fa --query hifi.fastq.gz --preset map-pb \
  --repeats mouse-k15/repetitive-kmers.txt --threads 4 --out mouse-hifi

java -jar "$JAR" winnowmap align-original \
  --reference C57.fa --query ont.fastq.gz --preset map-ont \
  --repeats mouse-k15/repetitive-kmers.txt --threads 4 --out mouse-ont
```

The reference must be FASTA. Queries may be FASTA or four-line FASTQ. For gzip-compressed sequences, use a `.gz` suffix. Each sequence must be nonempty and its first header token unique within the file.

| Required preset | Use | Repeat k |
| --- | --- | --- |
| `map-pb` | HiFi reads | 15 |
| `map-ont` | ONT reads | 15 |
| `default` | Omit the mapper's `-x` option | 15 |
| `asm20` | Assembly comparison | 19 |

The default output is `alignments.paf` with base-alignment CIGAR. Keep this default for [boundary support](NATIVE.md). Use `--cigar false` for approximate PAF. To produce `alignments.sam`, specify `--format sam` and omit `--cigar`. Both commands accept 1 to 256 threads (default 1) and a per-process timeout of 1 to 604800 seconds (default 86400). Version checks have a 60-second ceiling.

## Troubleshoot a run

Read the console and inspect `analysis-status.json`, `WARNINGS.md` and `upstream.log` when present. Retry in a new directory.

- **SKIP3** means a file or executable is unavailable or a version banner differs. Restore the input or select the matching release binary.
- **FAIL2** means validation or execution failed. Check sequence IDs, repeat k, preset, options, process log and timeout. If Cygwin meryl fails during thread initialization, run the bundled Linux counter on the same reference and verify the repeat-list checksum after transfer.
- **Completed with warnings** can mean an empty repeat list or zero mapped records. An empty list applies no repeat weighting. Check the reference, sequence files and preset before interpreting a run with no mappings.

Skipped and failed runs do not publish an alignment or repeat list.
