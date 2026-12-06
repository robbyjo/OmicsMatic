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
- **FAIL2 (exit 2)** means the submitted analysis or its expected outputs failed verification. Inspect `WARNINGS.md`, the failed task’s logs and the trace. Correct the cause and use a fresh run path. An upstream workflow may return exit 0 even when its trace records an ignored QC failure.
- Preseq could not estimate library complexity for some low-duplication controls. The upstream program reported inadequate multiplicity or an unstable extrapolation. The original trace identifies the affected samples. The original scientific settings are retained. [Early execution results](EARLY-ATTEMPTS.json)
- The userspace runner gives each task writable font caches and supplies a loopback hosts entry for local R workers. The loader verifies the source image inventory and exercises the runtime before accepting an analysis. [Package checks](BUILD.json) · [ChIP runtime](../../../src/main/resources/org/jlinalg/omics/nfcore-epigenomics121-oci/chipseq-runtime.json) · [ATAC runtime](../../../src/main/resources/org/jlinalg/omics/nfcore-epigenomics121-oci/atacseq-runtime.json) · [Input preparation checks](../nfcore-p169/PREPARER-CONTROLS.json)

The packaged setup and command checks passed. End-to-end original-versus-packaged comparisons for single-end ChIP and paired-end ATAC are in progress.

## P169 colorectal cancer study

The ChIP deposit contains single-end reads and matched input DNA. The ATAC deposit contains paired-end reads. The article reports defaults, while both release configurations default to paired-end reads and broad peaks. Replaying the deposited ChIP read layout requires an explicit single-end setting. The authors’ historical peak-mode overrides, if any, are unknown. [EGA design and data access](../nfcore-p169/EGA-DATASETS.md)

**Historical genome-wide peak replay is skipped.** To run it, obtain controlled access to the original FASTQs and 44 original BEDs, and the reference assembly and file-to-design mapping. The two public annotation releases agree on all 256 ATAC and CTCF scores tested for Figure 3. These are variant-level annotations from the authors. [Public scores and reproduction command](../nfcore-p169/PUBLISHED-ANNOTATIONS.md)
