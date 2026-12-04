# Bowtie 2 read alignment across 33 studies

The 250-paper catalog contains 42 Bowtie 2 passages in 33 papers. Each entry identifies the assay, reference, reported edition, downstream methods and any missing information needed to reproduce the study. [Paper-by-paper roles](literature/bowtie2-studies/SOURCE-ROLES.json)

## Warnings and required actions

- **Unresolved versions.** P011 reports `2.2.5.1`. P110 reports `1.2` and describes a 2,000-bp maximum fragment while specifying the upstream minimum option `-I 2000`. Obtain the authors’ executable or workflow before running either as a historical reproduction. P032 separately reports the available edition `2.2.5`.
- **Unspecified settings or references.** P053 and P061 report only `2.3`. P081 names both an E. coli spike-in and a yeast assembly. Resolve the patch release or reference before comparing published results. Papers using Bismark or HiC-Pro also require those workflows’ reference preparation, filtering and downstream processing.
- **Unavailable installation.** A missing or mismatched executable skips the run with exit 3. Read `WARNINGS.md`, install or supply the named release where permitted, and rerun to a new output directory. An incompatible index or failed alignment returns 2. For an index mismatch, rebuild from the original FASTA with the requested edition.
- **Unmapped pairs.** `--unmapped-fastq true` exports each unmapped primary mate separately. Files can have different lengths. Use them as individual reads or explicitly reconcile mate IDs according to the downstream study. A study that specifies retention of both mates when a pair fails concordant alignment requires that separate pair-level rule.

## Install an exact edition

On Linux x86_64 with Python 3.11 or later, use the included installer. It checks the upstream release archive and the four extracted align/build binaries, then verifies each executable’s version. A verified installation can be reused offline. [Release URLs and SHA-256 values](literature/bowtie2-studies/RUNTIMES.json)

```sh
python3 tools/literature/bowtie2_studies/install_linux.py \
  --version 2.4.2 --environment "$HOME/.local/opt/omicsmatic/bowtie2-studies/2.4.2" --allow-download
```

Historical editions qualified on Linux are 2.2.3, 2.2.5, 2.2.6, 2.2.9, 2.3.4.1, 2.3.4.3, 2.3.5, 2.3.5.1, 2.4.1, 2.4.2, 2.4.4, 2.4.5 and 2.5.1. The default edition remains 2.5.5. On Windows its installer is `python tools/literature/install_aligner_dependencies.py --profile bowtie2 --allow-download`. Give `--bowtie-home` the directory containing the align and build binaries.

## Run on a selected reference and pair of FASTQs

This example demonstrates the two-placement setting used in P080. Supply the matching genome FASTA and layout for your assay. Set the random seed explicitly when it matters for comparison. The adapter defaults to 1. Bowtie 2's usual default is 0. [Upstream manual](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)

```sh
runtime="$HOME/.local/opt/omicsmatic/bowtie2-studies/2.4.2"
java -jar omicsmatic.jar read-align --no-config --method bowtie2-index \
  --bowtie-home "$runtime" --bowtie-version 2.4.2 --reference genome.fa --out genome-index
java -jar omicsmatic.jar read-align --no-config --method bowtie2 \
  --bowtie-home "$runtime" --bowtie-version 2.4.2 --index genome-index \
  --reads reads_1.fastq.gz --reads2 reads_2.fastq.gz --sample SAMPLE \
  --max-alignments 2 --threads 4 --seed 0 --out aligned
```

| Option | Effect |
| --- | --- |
| `--max-alignments N` | Requests up to N placements with upstream `-k`. The SAM retains secondary alignments. |
| `--seed-length 30 --score-min L,-0.6,-0.2` | Sets the multiseed length and linear minimum-score function reported in P228. Supply the caller’s other settings separately. |
| `--mode local --preset very-sensitive --preset-style literal` | Emits the two literal flags `--local --very-sensitive` in the reported order. The default mode-specific style uses `--very-sensitive-local` in local mode. |
| `--overlap false`, `--dovetail true`, `--min-insert`, `--max-insert` | Controls paired fragment geometry. P032 used different geometry for human and calibration references. |
| `--soft-clipped-unmapped-tlen true` | Uses the upstream TLEN rule for soft-clipped bases. The requested release must implement the option. |
| `--omit-unaligned true` | Omits SAM records with FLAG 4 after verifying the complete alignment. Summary counts refer to the complete stream. |
| `--unmapped-fastq true` | Writes `unmapped-1.fastq.gz` and, for paired input, `unmapped-2.fastq.gz` using the original headers, sequences, orientations and qualities. |

The aligner checks the read IDs, mate flags, bases, qualities, dictionary, input hashes and index hashes. For 2.2.x it decompresses gzipped input into temporary plain FASTQs in the run directory. Allow space for those FASTQs. A successful run removes them. Failed runs retain partials for diagnosis.

## Reproduce the public comparison

Use the pinned nf-core chromosome X reference and original ERR188383 FASTQs. The comparison uses the first 1,024 synchronized pairs. It builds an additional upstream index for each edition, compares SAM records in order, and checks exported FASTQs against the original reads selected by upstream flags. SAM program headers contain invocation-specific paths. [Public reference and restore command](literature/bowtie2-studies/REFERENCE-GCS.json) · [Comparison results](literature/bowtie2-studies/QUALIFICATION.json)

```sh
python3 tools/literature/bowtie2_studies/qualify.py \
  --jar /path/to/omicsmatic.jar --runtimes "$HOME/.local/opt/omicsmatic/bowtie2-studies" \
  --reference /path/to/extracted-reference --new /path/to/new-comparison
```

These tests cover alignment and read selection on a public human fixture. Study-level reproduction still requires the matching libraries, references, assay-specific filters and downstream analyses recorded in the catalog.
