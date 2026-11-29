# CADD1.6 complete prediction interface

**Development qualification is in progress.** Both public GRCh38 prediction modes and their Linux/Windows saved-bundle native checks passed for the complete original six-allele test input. Fresh replays finished source execution, full reference checks and native verification; their stricter intermediate-byte comparisons remain **FAILED** because annotation/feature/score rows changed order, although final prediction plaintext is identical. A separate complete-row diagnostic preserved annotation-to-feature/score associations and duplicate multiplicities. The exact upstream ordering cause remains unresolved. Complete GRCh37 reference identities are implemented and 105 CADD tests pass. **GRCh37 annotation mode has passed** actual original source execution, complete reference checks before and after, full model/output/allele audits and immutable Linux/Windows native verification. The same controller's score mode remains in progress. See the [current GRCh37 prediction status](literature/cadd-prediction-development/GRCH37-PREDICTION-STATUS-20261128.json), [GRCh38 replay status](literature/cadd-prediction-development/REPLAY-STATUS-20261128.json) and [handover](literature/starsolo-workflow-validation/HANDOVER.md). These changes provide no additional catalog family, paper review or biological-example credit.

`cadd-prediction-tools` adds full annotation and scoring to the separate existing `cadd-tools` lookup/calibration commands. It runs the unchanged original CADD source at commit `d0a49aeabba01b75d1f0d1061a2f20c1404d1337` (wrapper 1.6.1, scoring 1.6). It selects explicit `PREDICT_ALL`, the complete original model and the entire selected original reference. Source/default-cache failures, numerical discrepancies and unsupported inputs remain visible.

## Warnings, errors and required actions

- **SKIP3 / exit3:** an exact prerequisite is absent or forbidden. Skip the dependent prediction. Prepare that exact prerequisite separately where downloading, installation and execution are permitted, then use a new output directory. Native portable evidence verification remains available separately.
- **FAIL2 / exit2:** source, input, integrity, numerical, process or capacity failure. No complete result is admitted. Keep the original inputs, failed output, `FAILURE.json`, `WARNINGS.md` and process stdout/stderr. Resolve the named cause before a new attempt. Do not truncate inputs, rename identifiers, replace an assembly, reduce the reference/model, change expected results or disable guards.
- Every successful prediction reports **unassessable alleles**. Source preparation can omit non-ACGT or REF-equals-ALT alleles; source annotation can also omit preparation-eligible alleles. Missing output gives no zero, negative or other biological evidence. Read `result-links/allele-status.jsonl` for each original allele and `result-links/result-links.tsv` for every reported result link.
- Original input bytes, IDs, genotype columns, allele order, duplicate aliases and all unused fields remain in `captures/input.vcf` and `input-ledger/original-rows.jsonl`. Hex fields preserve literal bytes. Original source integer position serialization is explicit; no contig alias or biological identifier conversion is inferred.
- Original CADD prediction scores genomic alleles. It does not use the preserved genotype columns to select individuals or alternate alleles.
- Saved hashes establish integrity, not authentication. Trust the setup identities separately. Retain the original producing JAR for verification. Bundles contain original model parameters and research data; keep them private under the applicable original terms.

## Environment and commands

Source execution and existing-runtime/reference preparation require x86_64 Linux Java, including a permitted WSL environment, and permitted unprivileged Apptainer namespaces. Windows Java can verify a complete saved native evidence bundle. Missing/forbidden execution capability is SKIP3.

```text
java -Xmx3g -jar omicsmatic-0.4.1.jar cadd-prediction-tools --help
java -Xmx3g -jar omicsmatic-0.4.1.jar cadd-prediction-tools --prepare-runtime runtime-definition.json --out /new/runtime-setup
java -Xmx3g -jar omicsmatic-0.4.1.jar cadd-prediction-tools --prepare-reference reference-definition.json --out /new/reference-setup
java -Xmx3g -jar omicsmatic-0.4.1.jar cadd-prediction-tools --request prediction.json --out /new/prediction
java -Xmx3g -jar omicsmatic-0.4.1.jar cadd-prediction-tools --verify /saved/private-prediction --scratch /new/verification
java -Xmx3g -jar omicsmatic-0.4.1.jar cadd-prediction-tools --replay /saved/private-prediction --request replay.json --out /new/replay --scratch /new/replay-verification
```

Every output/scratch directory must be new, canonical and disjoint from inputs, saved evidence, source/runtime prefixes and references. Original source shell paths require plain ASCII prefixes. Original input filenames can contain Unicode or spaces; their bytes and metadata are retained and copied to a fixed owned execution filename. Analysis never installs or repairs software.

## Separate existing-runtime preparation

This command inventories **already installed** exact permitted prerequisites; it is not a general installer. Use official upstream distributions and the complete exact package identities in the packaged `org/jlinalg/omics/cadd-prediction/PROFILES.json`. Prepare the unmodified source and genuine original explicit-pin environment setup separately. Do not fabricate setup markers, alter source files, rename environments to simulate a genuine setup, repair original package aliases or copy a partial track/model set. Runtime prefixes and scripts can contain installation-specific absolute paths; declare the actual separately prepared prefixes.

The science, workflow engine and manager populations are exactly 316, 91 and 90 packages respectively. The managed Apptainer provider and exact OS-only carrier image are also required. Full installed payloads, source files, setup records, package identities and image health are checked. Initial setup identities must be trusted separately: recording hashes of installed files does not authenticate their provenance.

The closed runtime definition has these fields; replace every path with the actual existing installation:

```json
{
  "schema_version": 1,
  "source_root": "/actual/source",
  "science_prefix": "/actual/source/envs/conda/3b5c0bb1fe36e214fb7bf275e8734f87_",
  "engine_prefix": "/actual/engine",
  "manager_prefix": "/actual/manager",
  "container_home": "/actual/managed-apptainer",
  "image": "/actual/original-os-carrier.sif"
}
```

The command prints the full manifest path and its byte length/SHA256. The manifest is `OUT/runtime/manifest.json`. Preserve its sibling payload inventory and the whole setup output. Runtime preparation alone does not certify full prediction or reference admission.

## Separate complete-reference preparation

Obtain and extract the entire original reference archive under the original applicable terms. Official archive URL, length/checksum and every verified member identity are bound by the packaged source profile and assembly-specific reference identity resource. Exact supported assembly names are `GRCh37` and `GRCh38`; aliases such as `hg19` and `hg38` are rejected. Extracted data stays external to the owned execution workspace. The source's corresponding reference bind mountpoint must already exist and be empty on the host; create that empty mountpoint during separate permitted setup.

The GRCh38 reference contains 13610 files and 1331 directories including its root, with 231206587361 regular-file bytes. GRCh37 has its own complete archive identities: 11914 files, 743 directories including its root and 154439658036 regular-file bytes. Preparation checks every file's SHA256, every directory/file member, stable filesystem identities and before/after state. It does not select tracks, chromosomes or cache members. The full command can take substantial disk-read time; keep the existing job running while `reference/progress.json` advances. Do not launch a second copy because terminal output is quiet.

```json
{
  "schema_version": 1,
  "assembly": "GRCh38",
  "root": "/actual/data/annotations/GRCh38_v1.6",
  "maximum_reference_file_bytes": 231206587361,
  "maximum_reference_bytes": 231206587361,
  "maximum_members": 14941
}
```

The manifest is `OUT/reference/manifest.json`; retain its sibling complete snapshot. For GRCh37, use `"assembly": "GRCh37"`, the full `GRCh37_v1.6` root, capacities of at least 154439658036 bytes for the entire reference and 12657 members including its root, and enough per-file capacity for every original file. A successful setup certifies complete reference integrity only. Actual prediction and model/output admission remain separate; the [dated GRCh37 qualification record](literature/cadd-prediction-development/GRCH37-REFERENCE-SUPPORT-20261128.json) distinguishes these stages. An unavailable assembly profile returns SKIP3; another assembly is never substituted.

## Complete prediction request

All fields are required; unknown fields are rejected. Substitute the manifest byte lengths and trusted SHA256 values printed by setup. Input and setup paths are explicit canonical absolute Linux paths. No assembly inference, arbitrary source arguments or input/reference/model subsets are accepted.

```json
{
  "schema_version": 1,
  "version": "1.6",
  "mode": "PREDICT_ALL",
  "assembly": "GRCh38",
  "include_annotations": true,
  "input_vcf": "/actual/original input.vcf",
  "runtime_setup": {
    "file": "/actual/runtime-setup/runtime/manifest.json",
    "bytes": 1,
    "sha256": "REPLACE_WITH_EXPLICITLY_TRUSTED_MANIFEST_SHA256"
  },
  "reference_setup": {
    "file": "/actual/reference-setup/reference/manifest.json",
    "bytes": 1,
    "sha256": "REPLACE_WITH_EXPLICITLY_TRUSTED_MANIFEST_SHA256"
  },
  "maximum_file_bytes": 1000000000,
  "maximum_source_rows": 1000000,
  "maximum_feature_values": 2000000000,
  "maximum_decoded_characters": 2000000000,
  "maximum_output_bytes": 2000000000,
  "maximum_workspace_bytes": 21474836480,
  "maximum_input_lines": 1000000,
  "maximum_input_alleles": 1000000,
  "maximum_line_characters": 100000,
  "maximum_hierarchy_group_rows": 1000000,
  "maximum_hierarchy_group_characters": 2000000000,
  "sort_memory_bytes": 16777216,
  "sort_maximum_parts": 8192,
  "process_limits": {
    "wall_millis": 3600000,
    "address_space_bytes": 34359738368,
    "cpu_seconds": 3600,
    "file_bytes": 1073741824,
    "open_files": 4096,
    "workspace_bytes": 21474836480,
    "file_count": 100000,
    "processes": 256,
    "threads": 1024,
    "sampled_rss_bytes": 17179869184,
    "monitor_millis": 250
  }
}
```

These are explicit capacity examples, not a validated production-cohort sizing recommendation. Source annotation rows can greatly exceed original alleles. Account for every model feature, annotation row, duplicate alias/result combination, full evidence export and retained intermediate. Exceeding a limit fails the entire scoped analysis; it does not process a prefix. Per-process AS/CPU/file/open-file limits are hard limits; aggregate RSS/process/thread/workspace observation is sampled. Full reference verification reads all reference bytes before source execution and again after source execution/native auditing, separately from the source-process wall limit.

During prediction, `reference-before-started.json` and `reference-before-completed.json` identify the full pre-execution reference check; corresponding `reference-after-*` files identify the post-execution check. Quiet terminal output during those reads does not imply a failed job. Preserve the existing process and inspect its phase records rather than starting another copy.

`include_annotations=false` selects the original score-only configuration; it does not reduce source annotation, reference, matrix or model execution. The original supported absent-cache override explicitly requests prediction of every source-eligible allele. The default empty-cache source failure remains retained; it is not hidden by deleting original source/cache files.

## Private bundle verification and replay

The complete original input, source-prepared VCF, annotation, imputation matrix, novel/final/prescore outputs, calibration table and genuine full original model/matrix export are retained. Java independently checks all FP32 input/scaled values, FP64 decisions within their explicit numerical contracts, complete hierarchy/PHRED/serialization, every reported field/order byte, physical BGZF/CRCs/terminator and every allele/result link. Any reported numerical ambiguity refuses admission. Runtime and full reference checks bracket actual source execution; process-only success admits no analysis.

`--verify` requires the saved bundle and original producing executable JAR. It recomputes the complete native input/model/output/link contracts in new scratch, checks the saved source command, process limits/cleanup, setup/reference identities and full bundle seal, and leaves the saved bundle unchanged. It does **not** execute external source software or reread external reference/runtime files.

`--replay` first verifies that complete saved evidence, then executes a new full prediction. The new request must preserve every original scientific and capacity setting. Only the input location, runtime/reference manifest locations and their separately trusted setup identities may change. The complete new input bytes must match the entire saved original, including every ID, allele and genotype. No automatic assembly, model, identifier or reference conversion is performed.

The command does not certify byte-identical intermediate ordering between separate source executions. The two retained GRCh38 replay cases have failed that stronger comparison. Keep those failures visible even when each run passes its own native audit and final output bytes agree. Never sort or rewrite saved annotation/matrix/score rows or change a strict expected result to obtain a pass.

Keep `WARNINGS.md`, the integrity seal, original producer, complete private captures, all failed attempts and required runtimes/references. Successful component or setup checks do not establish whole-tool, whole-paper or 250-paper goal completion.
