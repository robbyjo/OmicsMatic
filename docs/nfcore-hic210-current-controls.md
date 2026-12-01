# Current-source original Hi-C controls

This development validation uses the existing typed nf-core/hic 2.1.0 adapter
on the allowed Ubuntu 22.04 runner profile, with reproducible exact prerequisites.
The complete upstream software-control snapshot is
`nf-core/test-datasets@bdf213098d5cef814c0eeb84d2b04f7aa90f3a9f`.
Its FASTA contains all 236 contigs and 11,375,394 bases; both full FASTQ mates
contain 500,000 reads. The paired libraries are deliberately reused across two
sample labels and three technical-library declarations. They supply 1,500,000
input pairs per control and do not represent independent biological replicates.

Two full graphs are planned in separate isolated Ubuntu 22.04 jobs. Each job
processes the complete 1,500,000-pair declared cohort:

- The previous HindIII control settings, both original TAD callers, MAPQ 10 and
  the original `hicpro_maps=false` branch selection.
- Arima digestion, HiCExplorer TAD calling and MAPQ 10, matching those reported
  options in P228. Every other declared science field and the complete input
  cohort remain the same.

**Validation is in development.** Neither a new complete execution nor added
nf-core family credit is claimed until the actual controls pass. The yeast
software-control data do not reproduce the paper's GRCh38 experiment. The
reported HiC-Pro attribution, unreported Nextflow edition and downstream
interaction/compartment analyses remain separate source questions. Compartment,
TAD, balancing and multiresolution outputs execute and are captured, while the
existing native numerical contract covers complete inputs, classification
counts, valid-pair projections and every selected raw Cooler map cell.

## Immutable references and restoration

All five original bundle files, including its license and dataset description,
are stored under the user-approved GCS prefix. Their exact generations, complete
SHA-256, MD5 and CRC32C checksums, and full generation-pinned readback results are
in [REFERENCE-GCS.json](../tools/literature/nfcore_hic210/REFERENCE-GCS.json).
The [input lock](../tools/literature/nfcore_hic210/CONTROL-INPUTS.json) pins every
immutable public origin and complete population. An authorized host can restore
an object with `gcloud storage cp 'gs://BUCKET/OBJECT#GENERATION' NEW_LOCAL_FILE`.
Check the complete restored SHA-256 against the receipt before use.
Verified local and SSH staging copies, and the unused local sign-in SDK, have
been removed; [cleanup and exact restoration commands](literature/nfcore-hic210-current-validation/REFERENCE-CLEANUP-20261201.json) are retained.

The isolated CI runner retrieves the exact public immutable origin bytes and
checks them against the canonical GCS-backed identity. No GCS credentials or
SSH/Pageant keys are exported to GitHub. Reference labels do not certify an
assembly or select an iGenomes preset.

## Prerequisites and required actions

The harness explicitly prepares the already qualified private Apptainer
1.5.5-1 provider, exact Nextflow 22.10.6, the complete unmodified 126-file original
source and all 14 exact source-declared images. Analysis then uses the existing
typed adapter. Setup requires explicit install/download flags; analysis itself
does neither. The source-default analysis branches stay enabled, with only the
predeclared TAD-caller choice changing between controls. Keep local WSL disabled
and preserve host security settings. The observed Ubuntu 24.04 namespace
restriction remains a SKIP3 prerequisite failure; this validation uses the
previously validated Ubuntu 22.04 profile.

**SKIP3 / exit 3:** a required permitted prerequisite or capability is unavailable.
Skip dependent analysis and supply the exact named prerequisite on an approved
host. **FAIL2 / exit 2:** invalid input, integrity, capacity, process or numerical
failure admits no complete result. Inspect the latest wrapper failure,
`failure.stacktrace`, command traces and original engine trace; correct the cause
and use new paths. Do not shrink inputs, replace a source edition, silently
disable a failing branch or restart a live/indeterminate attempt.

Require the latest whole-wrapper `COMPLETED.json` and successful typed `--verify`.
Original NaN weights and empty source TAD calls remain explicit and supply no
negative biological conclusion. Final native verification is planned with all
original engine, source, runtime and reference paths held elsewhere, using the
identical producing JAR and complete captured bytes. That does not rerun original
fits, authenticate execution history or establish whole-paper replication.
