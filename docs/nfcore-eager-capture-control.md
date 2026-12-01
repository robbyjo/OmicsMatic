# EAGER capture execution integration

The maintained Java controller connects the original eager 2.4.4 capture source
to the native complete-cohort output audit. It promotes the earlier private
execution driver into the project and adds guarded requests, explicit failures,
saved verification and completion only after semantic replay.

**Development status:** positive execution through this new controller still
requires qualification on an allowed Linux host. Native data checks and intended
refusals are tested separately. The earlier private driver completed 53 original
tasks; that result is evidence for that driver. It does not qualify this changed
controller. No additional catalog family or paper-completion credit is claimed.

**SKIP3 / exit 3:** skip dependent analysis when an exact permitted runtime,
image, input, capability or supported profile is unavailable. Supply the named
prerequisite through separate permitted setup, then use a new output directory.
Keep local WSL disabled. The controller performs no download or installation.

**FAIL2 / exit 2:** invalid data, changed integrity, process failure, exhausted
capacity or interruption admits no completed control. Read `FAILURE.json`,
`WARNINGS.md`, `engine-process/process.stderr` and the original engine trace.
Diagnose the cause before a new attempt. Existing directories are preserved.
No prefix, repaired identifier or substituted parameter is admitted.

## Exact original source and selected branch

The pipeline's [original genotyping process](https://github.com/nf-core/eager/blob/2.4.4/main.nf#L2158)
performs realignment followed by UnifiedGenotyper. This integration retains the
complete pinned source tree and its existing Nextflow 21.04.1/Apptainer admission.
It explicitly selects a private GATK `3.8-1-0-gf15c1c3ef` provider through an
argument-preserving Java 8 launcher. The original image's GATK 3.5 program cannot
stand in for it. The selected 3.8 program is 15,827,714 bytes, SHA256
`4c7c52b0344acbe87ee05d0ae2639d2d905e2f5b5414dc8ad2b97891b79d0bb1`.

The parameter family is the complete 24-field software-control selection saved
under `src/test/resources/org/jlinalg/workflow/eager-capture-control/`. It enables
post-AdapterRemoval trimming, quality filtering, BAM filtering, BAM trimming,
genotyping and every source-default QC branch. Selected values are front/tail
trimming 1/1, minimum read length 30, minimum base quality 30, BWA seed 32,
BWA `-n 0.1`, MAPQ 37, `ug`, `raw` and `EMIT_ALL_SITES`. Parameters beyond this
declared family require another qualification. Original source defaults retain
diploid SNP calling, downsampling 250 and zero BAM end-clipping lengths.

The paper's exact patch, Conda environment and adapter-list contents remain
unreported. These explicit software-control choices do not resolve those gaps.
The controller audits source output; it does not independently fit the UG
likelihood model or certify every INFO annotation or biological accuracy.

## Private input preparation

Use an allowed x86_64 Linux environment with the exact separately admitted
Nextflow 21.04.1 runtime, Apptainer runtime and eager source image. The existing
image profile is `src/main/resources/org/jlinalg/omics/nfcore-eager-runtime/images.json`.
Supply the exact pinned SIF and runtime; do not refresh old profile hashes to
make another image pass. A new provider requires separate qualification.

Prepare one material root containing the complete original workflow, reference,
adapter list, full unquoted eleven-column sample TSV, every FASTQ, external
configurations and the private GATK JAR plus singleton `gatk3` launcher directory.
All declared engine resources, including `workflow`, must lie within this root.
The exact engine recipe schema is the existing `NextflowRecipe` schema.

Resource aliases are `bundle`, `design`, `fasta`, `adapters`, `external_configs`,
`gatk3_jar` and `gatk3_bin`. Recipe parameters `input`, `fasta`,
`clip_adapters_list` and `custom_config_base` must use their corresponding
`{"$input":"alias"}` objects; `outdir` must be `{"$output":""}`.
Use `main.nf`, configurations `nextflow.config` and `runtime/host.config`, the
`singularity` profile, observed tasks and only the admitted singularity launcher.

Declare nonempty directory outputs for every selected family: `fastqc`,
`adapterremoval`, `mapping`, `samtools`, `deduplication`, `preseq`,
`damageprofiler`, `qualimap`, `multiqc`, `pipeline_info`, `documentation`,
`genotyping` and `bcftools`. Do not remove a failed QC branch.

The original TSV's FASTQ paths and private launcher must name the eventual
captured locations. Use `NfcoreInputBindings.plan(CONTROL_ROOT + "/engine",
MATERIAL_ROOT)` to calculate them. Original cells, row order and repeated
library/lane rows remain unchanged. Quoted TSV and BAM-input variants are
explicitly skipped by this selected controller rather than parsed differently.
The original `splitCsv` parser remains in the executed pipeline.

The host configuration must equal the existing original-image overlay plus
the explicit private-provider `PREPEND_PATH` binding. The maintained renderers
are `NfcoreEagerCaptureProfile.launcher` and `overlay`. The controller checks
their complete bytes before execution; additional launcher substitutions fail.

The private provider declaration must record `literal_version`,
`usage: "academic-noncommercial-research-only"`, `redistribution: false`,
`default_usage_reporting_disclosed_and_accepted: true` and the exact `jar_pin`.
Each request must explicitly accept the applicable terms. The user's accepted
GATK 3.8 terms remain the authorization for this project; no new licence is
inferred for other software or for commercial use.

## Run and verify

```json
{
  "schema_version": 1,
  "engine_recipe": "/private/prepared/engine-recipe.json",
  "image_set": "/private/prepared/image-set.json",
  "private_provider": "/private/prepared/PRIVATE_PROVIDER.json",
  "container_home": "/private/apptainer",
  "nextflow_home": "/private/nextflow21",
  "setup_report": "/private/nextflow21-setup-report",
  "executor_cpus": 4,
  "executor_memory_bytes": 17179869184,
  "accepted_academic_noncommercial_terms": true,
  "audit_limits": {
    "maximum_reference_bases": 1000000,
    "maximum_rows_per_sample": 1000000,
    "maximum_stats_lines": 1000000,
    "maximum_samples": 100,
    "maximum_line_characters": 1000000,
    "maximum_header_lines": 10000,
    "maximum_design_rows": 10000
  }
}
```

These are capacities, not permission to truncate inputs or OS resource quotas.
Provision every declared engine and native capacity for the complete cohort.

```text
java -cp omicsmatic.jar org.jlinalg.cli.NfcoreEagerCaptureControlCli --request capture-request.json --out /private/NEW_CONTROL
java -cp omicsmatic.jar org.jlinalg.cli.NfcoreEagerCaptureControlCli --verify /private/SAVED_CONTROL
```

Every distinct declared sample needs a complete original VCF and bcftools table.
Verification checks the complete original engine bundle, all pinned source
files, private program bytes, declared captured FASTQ identities, every reference
position and VCF row, all nine bcftools summary counts and the saved audit.
It preserves no-calls and AD=0 with positive DP. FASTQ identities are captured
file identities; they do not independently validate alignment or base calling.
Saved verification uses captured objects and does not require the original
producer paths or execute GATK/Nextflow. Hashes establish integrity, not authenticity.

**Keep the whole output private.** Captured engine objects include licensed
GATK code. Do not upload the complete engine tree, programs or images to GitHub.
`CONTROL_COMPLETED.json` is finalized atomically after verification; it never
stands for full EAGER/paper admission. For data-only audits without a pipeline
runtime, use the [native capture audit](eager-capture-audit-development.md).

## Remaining work

Qualify a successful new-controller original execution and its saved replay on
an allowed Linux host, then check complete FASTQ/BAM transformation contracts
and the other EAGER paper roles. Retain the historical provider discrepancies
and historical screening-database requirements. The complete nf-core family
and full 250-paper implementation goal remain open.
