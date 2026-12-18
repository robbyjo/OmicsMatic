# PacBio structural variant calling

`pbsv call` runs the original Linux pbsv discovery and calling programs for one sample. It requires an existing alignment and the corresponding reference. It produces an unfiltered VCF, the original signatures and an audited table. Research use only.

| Study | Version | Reported use |
| --- | --- | --- |
| [R029, rare disease follow-up](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179413/#p0055) | [2.8.0](https://github.com/PacificBiosciences/pbsv/releases/tag/v2.8.0) | Called structural variants after pbmm2 1.9.0 alignment of HiFi reads to GRCh38. This was a long-read follow-up to the broader inversion analysis. |
| [P248, cucumber pangenome](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447089/#Par52) | [2.9.0](https://github.com/PacificBiosciences/pbsv/releases/tag/v2.9.0) | Used pbmm2 1.13.1 alignments as pbsv input alongside three other callers. The study included HiFi and continuous long reads. The authors applied further filtering and combined results across accessions. |
| [P214, difficult-to-detect variants](https://pmc.ncbi.nlm.nih.gov/articles/PMC13277683/#p0050) | [2.11.0](https://github.com/PacificBiosciences/pbsv/releases/tag/v2.11.0) | Called structural variants from HiFi data alongside Sawfish. DeepVariant provided the small-variant calls. |

The papers establish the releases and the role of each caller. The settings below are implementation choices. Validation uses artificial samples. It does not reproduce participant results, alignment, additional callers or study-specific filtering. The DeepVariant adapter currently targets 1.4.0 and 1.5.0. Skip original DeepVariant 1.8.0 execution for P214 until supported.

## Requirements

Use Java 17 or newer and a Linux x86-64 filesystem that permits symbolic links. Download the standalone asset named `pbsv` from the matching release above where permitted. Verify the digest, give the file owner execute permission with `chmod u+x /path/to/pbsv` and supply its path. The executable must match the selected GitHub release. A different build bearing the same version may have different bytes.

| Version | SHA-256 |
| --- | --- |
| 2.8.0 | `d9f97b72c3d923fbcc4c882d79a998929ca70338955651ba6aed396ebb93b052` |
| 2.9.0 | `3daf41d28f5d0063f68c49ce790ab17b648f1d2459122f5c13704598342db97c` |
| 2.11.0 | `01d83ec77ce40a5416b2a591f98090c51870b25d66650eccc7d7c493e1da5ae6` |

Supply a coordinate-sorted BAM containing mapped reads and a single sample across the read groups. The BAM and uncompressed reference FASTA must use identical contig names, order and lengths. Use the actual reference used for mapping. Matching lengths cannot prove identical bases.

The command checks the full BAM and its index. The default index is `SAMPLE.bam.bai`, falling back to `SAMPLE.bam.csi`. Supply `--bam-index FILE` or `--fai FILE` for explicit index paths. If available, add `--tandem-repeats FILE.bed` for the same assembly. Use tab-separated contig, zero-based start and exclusive end. The command hashes inputs before and after the run. Plan for full file reads, index lookups and working space for signatures, VCF and tabular output.

## Run a single sample

```sh
java -jar "$JAR" pbsv call --expected-version 2.8.0 --executable /path/to/pbsv \
  --bam SAMPLE.bam --reference REF.fa --reads hifi --out new-directory
```

Choose `--reads hifi` for HiFi data or `--reads clr` for continuous long reads. HiFi selects the upstream `--hifi` preset for both steps. CLR uses the original defaults. The command runs `discover` followed by `call` with one calling thread. Optional `--timeout SECONDS` applies separately to each step, default 86400. The version check is limited to 30 seconds. The original commands use fixed filenames in a private work directory. Consult the options and argument lists in `manifest.yaml` for the mapping to real inputs.

## Check before using results

**Read WARNINGS.md, analysis-status.json and the program logs.** The terminal also reports warnings. Early argument or output-path errors may appear only on standard error.

| Result | Required action |
| --- | --- |
| completed, exit 0 | Review sample identity, call filters, read support and the reference before interpretation. Omitted repeat intervals generate a warning. |
| NO_RESULT, exit 0 | Review the header-only VCF, summary, coverage and logs. Absence of a reported variant does not establish absence of variation. |
| SKIP3, exit 3 | Restore the named files and matching executable where permitted. Skip the analysis if installation or access is unavailable. |
| FAIL2, exit 2 | Check the release digest, sample, sort order, reference, indexes and logs. Correct the cause and retry in a new directory. |

Failures and skips withhold analysis outputs. A completed run preserves `calls.vcf` and `reads.svsig.gz`. The first ten columns in `variants.tsv` preserve the original VCF records, including non-PASS records. The remaining columns expose SVTYPE, END, SVLEN, GT, DP and AD. `summary.tsv` counts signature data lines and VCF records. Signature rows include read and coverage metadata and are not a variant count. Protect signatures, sample identifiers and input paths.

## Reproduce the software checks

Use [verify.py](pbsv/verify.py) on Linux with Python 3, samtools, the three pinned executables and the packaged JAR. Choose a new JSON destination in a writable directory.

```sh
python3 -B verify.py --java "$(command -v java)" --jar "$JAR" \
  --v28 /path/v2.8.0/pbsv --v29 /path/v2.9.0/pbsv --v211 /path/v2.11.0/pbsv \
  --out comparison.json
```

The verifier generates synthetic alignments and runs each original binary separately. It compares signature data, VCF headers and records (excluding the generated date), and the derived fields. It includes no-event and failure controls. The test inputs have no study participants.
