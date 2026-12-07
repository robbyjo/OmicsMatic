# Original MetaBAT2 2.12.1

`depth-original` runs the historical `jgi_summarize_bam_contig_depths` executable on coordinate-sorted BAMs. `bin-original` runs the original `metabat2` executable on assembled contigs, with optional multi-sample abundance. The original binning method combines tetranucleotide composition and abundance when a depth table is supplied. The environmental controls and source recovery are described in [ORIGINAL.md](ORIGINAL.md). [Berkeley Lab source, v2.12.1](https://bitbucket.org/berkeleylab/metabat/src/37db58fe3fda88f118dfdf18899d953eeac8e852/)

## Reproduce the command settings

Write one BAM path per line in `alignments.list`. Paths can be absolute or relative to that list. Give each BAM a distinct basename, which the original program uses for its sample columns. All BAMs must have the same ordered reference names and lengths. You can supply the assembly to check its dictionary and pass its original bases to the JGI summarizer. The reader scans the complete BAMs, validates block checksums and passes the original files to JGI. A BAM index is optional.

```sh
java -jar omicsmatic.jar metabat2 depth-original \
  --bams alignments.list --assembly contigs.fa --percent-identity 97 \
  --runtime-dir /opt/metabat2/2.12.1 --out contig-depth

java -jar omicsmatic.jar metabat2 bin-original \
  --assembly contigs.fa --depth contig-depth/depth.tsv \
  --min-contig 1500 --min-bin-size 100000 --threads 10 \
  --runtime-dir /opt/metabat2/2.12.1 --out bins-run
```

P054’s public workflow specifies 97% identity, a 1,500-base minimum contig, a 100,000-base minimum output bin, 10 threads and saved cluster memberships. The Java command always requests the original `--saveCls` output. Omitting `--depth` runs the source-supported composition-only workflow. P037 reports MetaBAT2 2.12.1 and use of multiple binners. Its tool-specific settings were unreported. [P054 workflow](https://github.com/cmc-aau/mfd_sr_mags/blob/957591d4104462ec6e52ab58d85a69798057e582/scripts/mag_recovery.md)

| Option | Original behavior |
| --- | --- |
| `--percent-identity`, `--min-mapq` | JGI integer end-to-end identity threshold (default 97) and minimum map quality (default 0) |
| `--include-edge-bases true`, `--max-edge-bases` | By default JGI excludes up to one average read length at each edge, capped at 75 bases. The original program handles short contigs and library-specific effective lengths. |
| `--min-contig-length` or `--min-contig` on depth | Emit depth rows for references meeting the minimum length (default 1 base). |
| `--no-variance true` | Output JGI per-sample means without variances. The resulting table can be used for mean-depth summaries. Original binning here accepts standard paired JGI mean/variance columns. |
| `--min-contig`, `--min-bin-size` on binning | Historical defaults are 2,500 bases and 200,000 bases. The binner accepts a minimum contig of at least 1,500 bases and can separately consider smaller contigs from 1,000 bases. |
| `--min-cv`, `--min-cv-sum` | Source thresholds for per-library mean coverage and total effective mean coverage, both defaulting to 1. |
| `--threads`, `--seed` | Upstream default 0 uses available cores and an automatically chosen seed, respectively. Supply a positive seed for a repeatable control. |
| `--unbinned true` | Requests the original unassigned FASTA. Source selection and graph structure determine which contigs have assignments. |

## Read the results

`depth.tsv` keeps original reference names, lengths, total depth, and each mean/variance column, with column order taken from the BAM list. A one-effective-base sample can legitimately produce an undefined sample variance. The adapter preserves the original NaN token and warns about the number of affected values. A zero-coverage table retains its true zeros.

Binning preserves the original numbered FASTAs under `bins/bin.N.fa`, the headerless original assignment table at `bins/bin`, and the requested `bins/bin.unbinned.fa` when the program emits it. The second column of `bins/bin` is an **internal cluster identifier**. Read `bin-contigs.tsv` to map each physically emitted contig to its sequential output bin and original internal label. `bin-summary.tsv` gives each emitted bin’s count and length in bases. The adapter verifies the case-normalized sequence content of every emitted contig against the original assembly, checks the assignments and reconciles the emitted base count with the original completion message.

A run can form **zero bins**. In the historical no-edge branch the binary prints its zero-bin total and returns before writing any requested memberships or unassigned FASTA. The adapter reports completion with a warning, writes header-only summaries and records whether the original produced an assignment table. Inputs excluded by abundance, length or the original internal criteria can be absent from the assignment table. The unassigned FASTA contains the source’s zero-labelled records.

## Install and diagnose

Point `--runtime-dir` or `METABAT2_RUNTIME` to a prefix with the original programs in `bin/`. The default location is `~/.local/opt/omicsmatic/metabat2/2.12.1`. Each command verifies its executable against the distributed 2.12.1 Linux binary. `metabat2` has SHA-256 `9aeda6ef0b57e97aaf61904a21d65a483c6b2629d0763dad27c6ec36e852c9d6`. The original JGI helper has no release number in its help and is identified by SHA-256 `0c801897c078eb782ab4b5ca66ba33e121627b81e156a38afe355a56cc882d3c`. The Berkeley Lab license includes source/binary notice requirements, a nonendorsement condition and a provision for voluntarily supplied enhancements. [Upstream license](https://bitbucket.org/berkeleylab/metabat/src/37db58fe3fda88f118dfdf18899d953eeac8e852/license.txt) · [Official notice](https://bitbucket.org/berkeleylab/metabat/src/37db58fe3fda88f118dfdf18899d953eeac8e852/Legal.txt)

Each run requires a new output directory. `manifest.yaml` contains original arguments, source file hashes, the executable identity and output hashes. `analysis-status.json` reports status and exit code. `runtime.log` preserves the original console. Exit 3 identifies a missing input or missing/mismatched executable and gives a restoration action. Exit 2 identifies invalid options, malformed/incompatible inputs, timeout, upstream error, or incomplete output. On failure the adapter retains the diagnostics and withholds partial scientific files. `--timeout-seconds N` bounds the original process. [Adapter checks](ADAPTER-DIAGNOSTICS.json)
