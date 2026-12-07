# Original MEGAHIT assembly

The command runs the original Linux x86-64 assembler for tag 1.1.4 or 1.2.9. Select the tag explicitly. The two releases have separate launcher and core executable hashes. The official **1.1.4** tag at `b70d24b8d719af9161e5329005bc41111110dc18` reports **v1.1.3**. Its tag, version diagnostic and executable hashes are recorded for every run. The development branch with the same name points to a different revision. [Original 1.1.4 tagged sources](https://github.com/voutcn/megahit/tree/b70d24b8d719af9161e5329005bc41111110dc18) · [Original 1.2.9 tagged sources](https://github.com/voutcn/megahit/tree/d729cca1e201ca16749b67f750b0bc5465c9a990)

## Run an assembly

```sh
java -jar omicsmatic.jar megahit assemble-original --release 1.2.9 \
  --reads1 freshwater_R1.fq.gz --reads2 freshwater_R2.fq.gz \
  --threads 10 --memory 0.7 --k-list 27,43,71,99,127 \
  --min-contig-len 1000 --out freshwater-assembly
```

P054 used these k values and minimum contig length. Its public workflow additionally specifies 10 threads and 70% memory. P037 reports 118 per-participant coassemblies with version 1.1.4, without the individual run settings. The software qualification uses freshwater or neutral inputs. [P054 author workflow](https://github.com/cmc-aau/mfd_sr_mags/blob/957591d4104462ec6e52ab58d85a69798057e582/scripts/mag_recovery.md)

Use `--single FILE` for unpaired reads or `--interleaved FILE` for interleaved mates. You can combine these with paired reads. For multiple libraries, use a tab-separated `--libraries FILE` with the three columns shown below. Paths in this file are relative to its parent. Single and interleaved rows require a trailing tab for the empty third field.

```text
type	read1	read2
paired	run1_R1.fastq.gz	run1_R2.fastq.gz
paired	run2_R1.fastq.gz	run2_R2.fastq.gz
```

The adapter reads each complete plain, gzip or bzip2 FASTA/FASTQ file, checks paired counts, interleaved parity and truncated FASTQ quality, and verifies input hashes again after assembly. Pairing follows the record order supplied by the caller. Each original file is exposed under a simple private filename while the historical processes run. The manifest maps the original library types and paths to file hashes. Original logs and settings can reference these temporary filenames.

| Setting | Upstream interpretation |
| --- | --- |
| `--threads` | Logical CPUs, default detected by the original release. |
| `--memory` | Positive fraction below 1 of detected host memory, or an absolute byte count starting at 1. Leave the option unset to use the original default of 0.9. |
| `--k-list` | Comma-separated odd integers 15–255 with adjacent sorted increments at most 28. The compiled cores report the maximum. The default schedule is 21,29,39,59,79,99,119,141. Read length and source decisions can affect the executed schedule. |
| `--min-count` | Minimum multiplicity for the initial graph, default 2. |
| `--min-contig-len` | Minimum length emitted into the final assembly, default 200 bases. |
| `--presets` | Optional original `meta-sensitive` or `meta-large` settings. The original preset can override explicit count and k settings. |
| `--keep-intermediates true` | Keep original per-k contig files under `intermediate_contigs/` for later inspection or the `megahit finalize` command. Original assembly arguments are unchanged. |
| `--timeout-seconds` | End this job and its owned processes after the given time. Default 0 allows the original to finish. |

## Results and recovery

The primary product is `final.contigs.fa`. The adapter reads the complete file and compares contig count, total bases, shortest and longest lengths to the original filter's final report. If the original completes successfully with zero contigs, the empty FASTA is preserved and a warning identifies the zero result. The `log` file contains the original assembler log. Settings are stored in `opts.txt` for the old release and `options.json` for 1.2.9. `runtime.log` captures the launcher console, including diagnostics on an unsuccessful run.

Install an authenticated upstream x86-64 Linux bundle under `~/.local/opt/omicsmatic/megahit/VERSION/bin`, or set `--runtime-dir PREFIX` or `MEGAHIT_RUNTIME` to the selected installation prefix. The original assembler requires Python 3 and system utilities for the compression formats used. The runtime can supply `bin/python`; otherwise `python3` must be available on PATH. Installation and generation-specific recovery are recorded with the original source benchmarks. [Original runtime and reference records](ORIGINAL.md)

Each invocation requires a new output directory. `analysis-status.json` gives the status and exit code. Missing input or runtime prerequisites return 3. Invalid options, malformed reads, timeouts and failed or incomplete upstream assemblies return 2. Failed transactions preserve diagnostics and remove partial scientific products. The manifest records all verified outputs, source inputs, executable identities and effective original arguments. [Packaged diagnostics](ADAPTER-DIAGNOSTICS.json)
