# Original ataqv 1.0.0

P187 used ataqv 1.0.0 to summarize pseudobulk chromatin accessibility quality in a human liver single-nucleus multiome study. The original program reads alignments from a duplicate-marked BAM. Peaks and transcription start sites are assembly-matched BED inputs. Use a coordinate-sorted, indexed BAM when requesting TSS enrichment. The original report program, mkarv, builds a static viewer across libraries. [P187 study](https://doi.org/10.1016/j.ajhg.2025.11.009) · [Original release](https://github.com/ParkerLab/ataqv/releases/tag/1.0.0)

## Installation and data recovery

The original Linux x86-64 archive has a static ataqv binary, mkarv, and its web assets. The verified release points to Git commit `0c9571f6fd50cb31482c90e407e6f0b95843b028`. The installer verifies the downloaded archive and license checksums and runs both original version checks. In this release, ataqv prints its version and exits 1 while mkarv exits 0. Scientific runs must exit 0. Both online and offline installations passed on Ubuntu x86-64. [Installation receipt](ORIGINAL-INSTALLER.json) Python 3 runs the project bridge and the original report generator. [Upstream source and GPLv3 license](https://github.com/ParkerLab/ataqv/tree/0c9571f6fd50cb31482c90e407e6f0b95843b028) · [Installer](../../../tools/literature/ataqv/install_original.py)

```bash
prefix="$HOME/tools/ataqv-1.0.0"
python3 tools/literature/ataqv/install_original.py --prefix "$prefix"
```

For offline installation, restore the exact binary and source objects, extract `LICENSE` from the pinned source tarball, and add `--archive /path/to/ataqv-1.0.0.x86_64.Linux.tar.gz --license-file /path/to/LICENSE`. Existing installations can be selected with `--bin-dir DIR` or the `ATAQV_BIN_DIR` environment variable. The source archive includes the authors’ measured human BAM subsets, indices, peaks, TSS, exclusion regions and published viewer example. The reference manifest records each exact GCS generation, size, SHA-256 and restoration command. [Reference objects](ORIGINAL-REFERENCES.json)

## Quality control

```bash
java -jar omicsmatic.jar ataqv qc-original \
  --bam pseudobulk.bam --organism human --name liver --ignore-read-groups \
  --peaks peaks.bed.gz --tss tss.bed.gz --exclude blacklist.bed.gz \
  --threads 2 --bin-dir "$prefix/bin" --out qc-liver
```

`--ignore-read-groups` requests a single pooled library. Otherwise each original BAM read group gets a metrics record. Explicitly named peak files apply to the whole input. Supply multiple exclusion BED files by repeating `--exclude`. A custom reference can use `--autosomes FILE` and `--mitochondrion NAME`. The original default TSS window extends 1,000 bp on each side. An explicit extension must be at least 50 bp so the original 100-position normalization flanks are available. If no eligible TSS or no flanking signal remains, inspect the source metrics and warning before interpreting an enrichment value.

`metrics.json` preserves the complete original records, original version and timestamp. `summary.tsv` reports the original total alignment records, high-quality autosomal alignments (HQAA), HQAA overlapping peaks, original percentage and a derived fraction with denominator HQAA. A separate column contains original TSS enrichment. With an omitted peak or TSS input, the derived fraction or TSS summary is `NA`; the source JSON retains its original values. Library-level FRiP definitions using other denominators require their own counts. `source.json` lists runtime identity, input SHA-256 values, settings and sample count. `original.log` contains the release’s human-readable QC output.

**Original grouped TSS behavior matters.** Release 1.0.0 applies a pooled TSS score to each read group. In the authors’ mixed human BAM both groups and the pooled run received 4.11985018726592, whereas their peak-overlap percentages were 11.5%, 46% and 28.75%, respectively. To obtain separate TSS estimates, run the original program on separate indexed BAMs for each group. Later upstream release notes document the read-group TSS change. [Original release history](https://github.com/ParkerLab/ataqv/releases)

## Static viewer

```bash
java -jar omicsmatic.jar ataqv report-original \
  --metrics qc-liver/metrics.json --metrics qc-other/metrics.json \
  --description "Liver accessibility quality control" --bin-dir "$prefix/bin" --out qc-viewer
```

Open `qc-viewer/viewer/index.html` locally. mkarv transforms each raw metrics record, generates a compressed data file per named library, calculates viewer reference distributions and writes the original HTML/JavaScript assets. Use unique, filename-safe metric names across the submitted files. The upstream distribution’s 13 files under `docs/demo/data` are finished viewer records. To combine analyses, supply the original ataqv JSON or gzipped JSON from those runs.

## Measured controls and diagnostics

| Original human input | Alignment records | HQAA | HQAA in peaks | HQAA in peaks (%) | TSS enrichment |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pooled SRR891275 and SRR891278, two exclusions | 1,040 | 400 | 115 | 28.75 | 4.11985018726592 |
| SRR891275 in the combined BAM | 520 | 200 | 23 | 11.5 | 4.11985018726592 |
| SRR891278 in the combined BAM | 520 | 200 | 92 | 46 | 4.11985018726592 |
| SRR891275, own peaks, 200-bp TSS extension | 520 | 200 | 18 | 9 | 1.53452685421995 |

These inputs are the original authors’ selected human alignment subsets, assembled to cover different flag and mapping categories. The benchmarks establish executable behavior; P187 study evidence is documented separately. The replay command compares all nested metrics, the complete static viewer, missing inputs and malformed reports. [Original sample construction](https://github.com/ParkerLab/ataqv/blob/0c9571f6fd50cb31482c90e407e6f0b95843b028/testdata/mktd.sh) · [Replay driver](../../../tools/literature/ataqv/original_qualify.py) · [Numeric and viewer comparison](ORIGINAL-QUALIFICATION.json)

- **SKIP3** means an original application, required data file or coordinate index is unavailable. Install the release or point to the full distribution. For a missing index, coordinate-sort the BAM as needed and run `samtools index sample.bam`. For the Linux executable use an existing compatible Linux host.
- **FAIL2** means the original analysis could not produce valid output, or the inputs are scientifically or structurally incompatible. Read `WARNINGS.md` for the failed operation. Supply a valid BAM and matching references, raw 1.0.0 metrics JSON for reports, and unique names across report libraries. Retry in a fresh directory.
- A successful command can still warn about an unavailable metric, an empty subgroup, an undefined HQAA denominator, or the historical group-level TSS behavior. The original data remain available for inspection in `metrics.json`.
