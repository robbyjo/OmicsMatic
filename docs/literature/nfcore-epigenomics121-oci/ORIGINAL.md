# Original nf-core epigenomics 1.2.1 execution controls

The userspace backend runs the unchanged nf-core/chipseq and nf-core/atacseq 1.2.1 scientific commands with Nextflow 21.04.1 on Linux x86_64. Each workflow uses its own original Docker Hub release image. Nextflow executes each process through the configured shell `bin/exec /bin/bash -euo pipefail`, preserving the upstream shell flags, workflow scripts and image software. The original releases declare the minimum Nextflow version as 19.10.0. The tested engine selection is a project pin. [ChIP-seq release](https://github.com/nf-core/chipseq/tree/0f487ed76dc947793ab48527d8d3025f5f3060a5) · [ATAC-seq release](https://github.com/nf-core/atacseq/tree/1b3a832db5a53c92c2c89a4d6d79455e860461ad)

| Release | Original Linux amd64 Docker manifest SHA-256 | Original root filesystem entries |
| --- | --- | ---: |
| nfcore/chipseq:1.2.1 | `9e5d02c59cc4318764d84d0d8494a2c98c17640e64841229e7c16d27dfcd6202` | 198,064 |
| nfcore/atacseq:1.2.1 | `cb843b04a06abd3538f0dfc0e0e4f08c691a79e895638811096c3a94d4767d5c` | 197,242 |

The installer verifies the remote registry manifest, config and all image layers by SHA-256, then uses unprivileged umoci to unpack the original software. PRoot 5.1.0 runs the original image binaries under the caller’s account. Original tool versions include SAMtools 1.10, BEDTools 2.29.2, MACS2 2.2.7.1 and DESeq2 1.26.0. Each installation records every regular file, file mode, directory and symlink target in the original image. Two independently unpacked prefixes produced identical inventory entries and compressed inventory digests for each pipeline. The packaged manifests record the complete pins. [ChIP runtime](../../../src/main/resources/org/jlinalg/omics/nfcore-epigenomics121-oci/chipseq-runtime.json) · [ATAC runtime](../../../src/main/resources/org/jlinalg/omics/nfcore-epigenomics121-oci/atacseq-runtime.json)

The separate, immutable resolver directory reproduces all original `/etc` entries and supplies a loopback-only hosts file for local R workers. Each invocation receives private copies of the installed font directory and font cache. The full verifier compares the resolver at the start and end of analysis and launches two real R workers. A separate concurrent control runs two original R plotting and worker processes under the production Java process monitor, checks both PNGs and checks that worker processes exited.

## Reproduce the original controls

Use the existing managed Nextflow setup for `linux-x86_64-nextflow-21.04.1` and the existing nf-core source setup for both tagged releases. Select the pipeline source directory containing `main.nf`. Export the OCI setup resources from the packaged command, or use `prepare_oci.py` and `oci_exec.py` together from the project resource directory. The host needs Linux x86_64 with glibc 2.38 or newer, `dpkg-deb`, and permission to run PRoot. Each original image needs about 1.2 GB of compressed downloads plus unpacking space. The two preparations can share their checksum-verified cache.

```sh
python3 prepare_oci.py --pipeline chipseq --prefix /private/oci/chipseq \
  --cache /private/oci-downloads --allow-install --allow-download
python3 prepare_oci.py --pipeline atacseq --prefix /private/oci/atacseq \
  --cache /private/oci-downloads --allow-install --allow-download
/private/oci/chipseq/bin/verify
/private/oci/atacseq/bin/verify
```

The deterministic control creates a 3.5-Mb artificial primary chromosome, a short artificial second contig and FASTQs for two groups with two replicates plus two matched ChIP inputs. Known fragment positions, strand orientations, copy numbers and replicate effects are generated locally. The single-end ChIP design selects the complete first mate of every synthetic template. The paired-end ATAC design selects both reads for every selected template. Both controls use the original broad-peak default. The reduced `fingerprint_bins=50` parameter suits the short artificial chromosome.

```sh
control=tools/literature/nfcore_epigenomics121/original_control.py
python3 "$control" fixture --modes study --duplicate-profile geometric \
  --peak-pattern overdispersed --out /private/control/input
python3 "$control" direct --pipeline chipseq \
  --source /private/source/chipseq --prefix /private/oci/chipseq \
  --engine /private/nextflow/21.04.1 --fixture /private/control/input \
  --out /private/control/chip-original
python3 "$control" direct --pipeline atacseq \
  --source /private/source/atacseq --prefix /private/oci/atacseq \
  --engine /private/nextflow/21.04.1 --fixture /private/control/input \
  --out /private/control/atac-original
```

Use the same FASTQs, FASTA, GTF and per-assay parameters when preparing the typed requests. Select `--oci-home`, `--macs-genome-size 3500000`, `--max-cpus 2`, `--executor-cpus 12`, `--executor-memory-bytes 34359738368`, `--max-memory 8.GB` and `--max-time 3.h` for the matched controls. Run the packaged workflow and its `--verify` command in new directories. Preserve the return codes of both calls. [ChIP-seq adapter](../NFCORE_CHIPSEQ121.md) · [ATAC-seq adapter](../NFCORE_ATACSEQ121.md)

The comparison reads the direct Nextflow execution trace, the packaged engine trace and the full published output trees. Save the packaged command’s exit code beside its output directory as `<run>.exit` and the portable verification exit code as `<run>.verify.exit`. Use the same JAR for both unless an explicitly identified earlier producer created an existing bundle. The comparator accepts a per-pipeline producer override through `--producer-jar PIPELINE JAR`.

```sh
python3 tools/literature/nfcore_epigenomics121/compare_outputs.py \
  --jar /private/omicsmatic.jar \
  --control chipseq /private/control/chip-original /private/control/chip-packaged \
  --control atacseq /private/control/atac-original /private/control/atac-packaged \
  --out /private/control/ORIGINAL-COMPARISON.json
```

A passing comparison requires exactly one run for each release. Every traced task must complete with exit code zero. The raw `CHECK_DESIGN` label includes its input filename. The direct inputs are `chipseq.csv` and `atacseq.csv`, and each packaged importer stages an input named `design.csv`. The comparator reads each task’s actual staged sheet, compares its complete ordered design and hashes every FASTQ before matching these two labels to the original process. All other task names are compared verbatim. The comparator checks every broadPeak, gappedPeak, consensus BED and featureCounts row, preserving duplicate rows. It compares each count table after matching sample columns by name and discarding the featureCounts command-path comment. A failed comparison writes the affected release, process or file to the new JSON report and returns exit code 2. When using the supported immutable resume, save each resume’s command and verification codes as `<run>.resume1.exit` and `<run>.resume1.verify.exit` and declare `--resume-count chipseq 1` to include both attempts. The procedure retains the original fully executed task set and checks every subsequently cached task against its earlier completed name and work hash. A later verifier JAR can also be identified with `--jar`, `--producer-jar` for the original producers and `--final-verification` after saving each new verification code as `<run>.final-verify.exit`.

## Verified outcomes

| Control | Completed original tasks per direct and packaged run | Broad and gapped peak files / rows | Consensus BED files / rows | FeatureCounts tables / rows |
| --- | ---: | ---: | ---: | ---: |
| Single-end ChIP | 91 | 8 / 3,928 | 3 / 675 | 1 / 554 |
| Paired-end ATAC | 88 | 12 / 6,274 | 6 / 1,352 | 2 / 1,108 |

Every compared row matched. The direct ChIP and ATAC runs took 335 and 308 seconds. The corresponding packaged durations were 1,144 and 705 seconds on the shared qualification host. ChIP’s elapsed time includes its initially refused component audit and the interval before the immutable resume. Its original run completed all 91 Nextflow tasks, then its post-fit monitor refused an incomplete memory observation for an exiting R process. The resume reused 89 proven task-cache entries and completed two tasks again. The resumed component and adapter completed successfully.

Both producer-side portable verifications returned zero. A second JAR with the revised process monitor independently verified both complete bundles. The comparison records the distinct producer and verifier hashes, each original and resumed task status, every tabular input/output identity, and all return codes. [Full comparison](ORIGINAL-COMPARISON.json)

The verifier JAR also reran the original ChIP DESeq2 post-fit audit on the same fitted RData and featureCounts table. All 30 original worker files, including the original R source checks, plus the two inputs and inspection script were byte-identical across the two runs. Both original R workers exited successfully and left no owned processes. [Post-fit comparison](POSTFIT-REPLAY.json)

## Warnings and required actions

**SKIP3** means the original scientific prerequisites could not run. Supply the pinned runtime on an authorized compatible host. The existing Apptainer profile requires an allowed user namespace. The user-space profile requires permitted PRoot tracing. The setup command supports an offline cached install when `--allow-download` is omitted.

**FAIL2** means the workflow, integrity check or scientific comparison failed. Read the run’s original task stderr, trace and failure record. Inspect any failed or ignored process even when Nextflow returns zero. The validation preserved Preseq and locfit failures, then used an explicitly defined synthetic library with more informative complexity and variance to exercise those original methods. For real data, retain the original failed outcome and review the actual input libraries and design. [Diagnostic controls](EARLY-ATTEMPTS.json)

Both original positive controls reported that Graphviz was unavailable for drawing Nextflow’s optional workflow DAG. Install Graphviz on the engine host if the diagram is needed. In both controls DESeq2’s parametric dispersion curve fit poorly and its original implementation automatically used local regression. Retain that fit choice in downstream statistical interpretation.

All validation data for these runs are artificial. The study’s EGA-controlled colorectal cell-line FASTQs have separate access and identity requirements.
