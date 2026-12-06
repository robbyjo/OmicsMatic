# Run nf-core/chipseq and nf-core/atacseq 1.2.1

Use `nfcore-tools CHIPSEQ-1.2.1` for antibody-targeted data with the original input-control design. Use `nfcore-tools ATACSEQ-1.2.1` for chromatin accessibility. OmicsMatic runs the pinned scientific workflow through Nextflow 21.04.1. It retains the captured inputs, task trace and published scientific results. Two execution backends are available for these releases. [ChIP design and parameters](../NFCORE_CHIPSEQ121.md) · [ATAC design and parameters](../NFCORE_ATACSEQ121.md)

| Available Linux environment | Preparation option |
| --- | --- |
| Permitted Apptainer 1.5.5-1 and original SIF | ChIP accepts `--container-home` and `--image`. ATAC accepts `--container-home` and `--images`. Existing version 1 requests use this backend. |
| Verified original OCI image and userspace runner | Both accept `--oci-home /absolute/verified-prefix`. The preparer writes a version 2 request. |

## Install and run on an authorized Linux host

Choose one pipeline. Set `OMICS_JAR` to the current executable JAR. Set `KIT` to a new setup directory, `OCI_HOME` to a new private runtime prefix, and `OCI_CACHE` to a download cache. The installation flags below authorize the setup tool to retrieve the pinned image and unpack it. Run setup only where the operating environment permits it.

```sh
pipeline=chipseq
profile=CHIPSEQ-1.2.1
# For ATAC, set pipeline=atacseq and profile=ATACSEQ-1.2.1.
java -jar "$OMICS_JAR" nfcore-tools "$profile" --export-oci-setup "$KIT"
python3 "$KIT/prepare_oci.py" --pipeline "$pipeline" --prefix "$OCI_HOME" --cache "$OCI_CACHE" --allow-download --allow-install
python3 "$KIT/prepare_oci.py" --verify "$OCI_HOME"
```

Prepare the original source, FASTQs, design, genome FASTA and GTF using the assay guide above. For the userspace backend select `--oci-home "$OCI_HOME"`. Set `--max-cpus` to the per-task CPU cap and `--executor-cpus` to total local capacity. Both guides identify the managed Nextflow setup command and the required current-host report. Supply a new output directory that matches the `--run-root` used for preparation.

```sh
java -jar "$OMICS_JAR" nfcore-tools "$profile" --request "$PREPARED/request.json" \
  --home "$NEXTFLOW_HOME" --setup-report "$NEXTFLOW_REPORT" --out "$RUN_ROOT"
java -jar "$OMICS_JAR" nfcore-tools "$profile" --verify "$RUN_ROOT"
```

## Results and warnings

- **SKIP3 (exit 3)** means a prerequisite is missing or the host forbids it. Check the reported runtime or source path and the current-host report. If setup is forbidden, record the dependent analysis as skipped.
- **FAIL2 (exit 2)** means the submitted analysis or its expected outputs failed verification. Inspect `WARNINGS.md`, the failed task’s logs and the trace. Use a fresh path for changed inputs or settings. For an eligible ChIP run with unchanged captured inputs, use the resume command below. An upstream workflow may return exit 0 even when its trace records an ignored QC failure.
- Preseq could not estimate library complexity for some low-duplication controls. The upstream program reported inadequate multiplicity or an unstable extrapolation. The original trace identifies the affected samples. The original scientific settings are retained. [Early execution results](EARLY-ATTEMPTS.json)
- The userspace runner gives each task writable font caches and supplies a loopback hosts entry for local R workers. The loader verifies the source image inventory and exercises the runtime before accepting an analysis. [Package checks](BUILD.json) · [ChIP runtime](../../../src/main/resources/org/jlinalg/omics/nfcore-epigenomics121-oci/chipseq-runtime.json) · [ATAC runtime](../../../src/main/resources/org/jlinalg/omics/nfcore-epigenomics121-oci/atacseq-runtime.json) · [Input preparation checks](../nfcore-p169/PREPARER-CONTROLS.json)

## Direct and packaged results

The original Nextflow releases and the packaged OmicsMatic commands ran on the same artificial genome and reads. Both packaged runs also passed the standalone `--verify` command. The controls exercised the deposited study layouts and the original broad-peak default. [Complete file comparisons and task traces](ORIGINAL-COMPARISON.json) · [Inputs and original commands](ORIGINAL.md)

| Assay and layout | Successful tasks per run | Peak files / rows | Consensus BEDs / rows | Count tables / feature rows |
| --- | ---: | ---: | ---: | ---: |
| ChIP-seq, single-end | 91 | 8 / 3,928 | 3 / 675 | 1 / 554 |
| ATAC-seq, paired-end | 88 | 12 / 6,274 | 6 / 1,352 | 2 / 1,108 |

In each workflow, the design-check task displays the basename of its input. The direct calls used `chipseq.csv` or `atacseq.csv`, and the importer staged that design as `design.csv`. The comparison retains the original labels. The remaining 90 ChIP and 87 ATAC task labels match verbatim. [Task-by-task comparison](ORIGINAL-COMPARISON.json)

All complete peak and consensus BED records matched, including duplicate multiplicity. All featureCounts annotations and sample counts matched after aligning columns by sample and omitting the invocation comment, which contains run-specific paths. The comparison lists the original file digests and byte identity separately. [Comparison procedure](../../../tools/literature/nfcore_epigenomics121/compare_outputs.py)

ATAC completed in one packaged attempt. ChIP completed all 91 workflow tasks on its first attempt. The follow-up DESeq2 audit then stopped while the Linux process monitor sampled an exiting worker. The supported resume reused 89 tasks, reran two, and completed the audit. All 89 cached tasks were traced to the earlier successful work. [Attempt history](ORIGINAL-COMPARISON.json) · [Earlier failures and actions](EARLY-ATTEMPTS.json)

For a ChIP run whose latest attempt has a recorded terminal state, use its original engine home and host setup report. Then verify the resulting bundle before using its outputs.

```sh
java -jar "$OMICS_JAR" nfcore-tools CHIPSEQ-1.2.1 --resume "$RUN_ROOT" \
  --home "$NEXTFLOW_HOME" --setup-report "$NEXTFLOW_REPORT"
java -jar "$OMICS_JAR" nfcore-tools CHIPSEQ-1.2.1 --verify "$RUN_ROOT"
```

The JAR that produced both datasets has SHA-256 `827030cdfffa4e3981ad416a4b66614d18b9af8ec732f2f3cf1d03a1bf3d95a3`. The final package, SHA-256 `b3c93c19f7fe6e9b3aa1666c7023d2d23cd7f11c534a69693ca13c580f330089`, passed standalone verification of both outputs. It also reran the original ChIP DESeq2 follow-up on the same fitted inputs. All 30 worker files matched byte for byte. [Package verification](BUILD.json) · [DESeq2 replay](POSTFIT-REPLAY.json)

After publication, removal of the superseded builds and temporary inputs recovered 23,389,286,400 bytes on Linux and 791,142,400 bytes on Windows. Both retained Linux workflow runtimes passed a full post-cleanup check. The receipts identify the removed paths, preserved files and recovery sources. [Linux cleanup](CLEANUP-LINUX.json) and [Windows cleanup](CLEANUP-WINDOWS.json).

## P169 colorectal cancer study

The ChIP deposit contains single-end reads and matched input DNA. The ATAC deposit contains paired-end reads. The article reports defaults, while both release configurations default to paired-end reads and broad peaks. Replaying the deposited ChIP read layout requires an explicit single-end setting. The authors’ historical peak-mode overrides, if any, are unknown. [EGA design and data access](../nfcore-p169/EGA-DATASETS.md)

**Historical genome-wide peak replay is skipped.** To run it, obtain controlled access to the original FASTQs and 44 original BEDs, and the reference assembly and file-to-design mapping. The two public annotation releases agree on all 256 ATAC and CTCF scores tested for Figure 3. These are variant-level annotations from the authors. [Public scores and reproduction command](../nfcore-p169/PUBLISHED-ANNOTATIONS.md)
