# MAJIQ splicing and retained-intron quantification

The `majiq` command runs the original licensed MAJIQ v3 build, PSI coverage and PSI quantification stages on coordinate-sorted human RNA-seq BAMs and a matching GFF3 annotation. A native Java operation extracts a retained-intron matrix from the resulting tab-separated PSI file. The workflow follows the Geuvadis analysis in the LaDDR study. [Study methods](https://doi.org/10.1016/j.ajhg.2026.06.005) · [Authors’ workflow](https://github.com/daniel-munro/laddr-cluster/tree/262444ecbeeddef1cf4a43ebbfe9727e720a9be9/majiq)

## Install and verify

Use an authorized Linux host with Python 3.12, a C++17 compiler supporting OpenMP, HTSlib development headers and library, zlib and zstd. Obtain a license through the academic or commercial download appropriate to your use. Store the license in a private directory. The upstream academic revision is labeled 3.0.24, and its MAJIQ executable reports `3.0.25.dev1+g5dd09f4b`. The installer uses Git history to compute this version. [Registration](https://majiq.biociphers.org/app_download/) · [Upstream installation guide](https://biociphers.bitbucket.io/majiq-docs/getting-started-guide/installing.html)

```sh
python3.12 -m venv "$HOME/majiq-academic"
export HTSLIB_LIBRARY_DIR=/path/to/htslib/lib
export HTSLIB_INCLUDE_DIR=/path/to/htslib/include
export LDFLAGS="-Wl,-rpath,$HTSLIB_LIBRARY_DIR"
"$HOME/majiq-academic/bin/python" -m pip install --upgrade pip
"$HOME/majiq-academic/bin/python" -m pip install 'git+https://bitbucket.org/biociphers/majiq_academic.git@5dd09f4b6f22c6c1b1623abecc6feaa371d3cbec'
"$HOME/majiq-academic/bin/python" -m pip check
export MAJIQ_LICENSE_FILE=/private/path/majiq_license_academic_official.lic
"$HOME/majiq-academic/bin/majiq" --version
```

On the authorized project host the reusable prefix is `$HOME/.local/opt/omicsmatic/majiq/3.0.24`. The helper finds its sibling private `license` directory automatically. On another installation supply `--license FILE` or set `MAJIQ_LICENSE_FILE`. The academic runtime, original sources and license stay outside GitHub and the reference bucket.

## Run PSI from BAMs

Create a tab-separated sample sheet with the header `sample<TAB>group<TAB>bam`. Each row names a unique sample and BAM. Group labels go to the upstream builder. BAM paths may be absolute or relative to the sheet.

```sh
java -jar omicsmatic.jar majiq --method psi \
  --home "$HOME/.local/opt/omicsmatic/majiq/3.0.24" \
  --annotation genes.gff3.gz --samples samples.tsv --out new-psi
```

The workflow enables `--all-introns`. Its defaults are a minimum experiment fraction of 0.01, 25 samples per coverage batch and two build threads. The PSI output contains raw estimates, bootstrap statistics and the 0.025, 0.5 and 0.975 quantiles. The results directory contains `psi.tsv` and `retained-introns.tsv`. The manifest records input checksums, sample order and runtime settings. In the smaller public validation, the 19-sample run used ten samples per batch to exercise the batch boundary.

## Extract introns from an existing PSI table

```sh
java -jar omicsmatic.jar majiq --method introns --input new-psi/results/psi.tsv --out new-ir
```

This operation runs in Java on Windows or Linux. It accepts a plain or gzipped MAJIQ PSI TSV, expands semicolon-separated alternatives, selects intron rows, retains versioned gene IDs and adds a separate base gene ID. It prioritizes sample columns ending in ` raw_psi_mean`, followed by ` psi` and ` PSI`. Blank sample estimates remain missing. The public study’s Python extractor supplies the independent reference. [Original extraction script](https://github.com/daniel-munro/laddr-cluster/blob/262444ecbeeddef1cf4a43ebbfe9727e720a9be9/majiq/scripts/extract_ir_psi.py)

## Warnings and required actions

- **An upstream run can exit successfully with entire sample columns missing.** In the 19-sample test, two-thread PSI runs lost all raw PSI for one or two samples. OmicsMatic runs the PSI coverage and PSI stages with one thread and checks that every sample has reportable raw coverage and raw PSI. `--threads` controls the splice-graph build. If a sample has no reportable values, inspect its alignments, annotation and stage logs. The command withholds results on failure.
- **Keep the PSI coverage batch layout fixed when comparing uncertainty estimates.** On the same splice graph, changing from one batch of 19 samples to batches of 10 and 9 preserved all raw values and missingness but changed bootstrap standard deviations and quantiles. With matching batches, all 51,703 cells of the packaged and direct output tables agreed exactly. [Qualification record](literature/majiq/QUALIFICATION.json)
- **Exit 3** means the runtime, qualified revision or private license is unavailable. Read `WARNINGS.md`, select the registered installation and license or skip the external analysis. Native extraction from an existing PSI table remains available.
- **Exit 2** means an input, upstream execution or output check failed. Read stderr, `WARNINGS.md` and the named stage log. Correct the issue and retry in a new output directory.
- **Study coverage.** The public qualification exercises splicing and retained-intron quantification. The Geuvadis cohort-wide correlations and MAJIQTL sQTL discovery remain open. The native MAJIQ-CAT command compares human tissues using the original archived event tables. [Tissue comparison, validation and remaining discrepancies](majiq-cat.md) The catalog records their respective evidence. [Paper roles](literature/majiq/SOURCE-ROLES.json) · [Public reference restore commands](literature/majiq/REFERENCE-GCS.json)
