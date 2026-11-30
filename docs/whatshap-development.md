# Original WhatsHap cohort workflows

The `whatshap-tools` command runs original WhatsHap 2.3 or 2.4 over complete
declared task cohorts. It supports trusted-genotype read-based `PHASE`,
`HAPLOTAG` and `PHASE_AND_HAPLOTAG`. The phaser is the original upstream
implementation; Java supplies typed requests, complete input/output checks,
process limits and failure handling. Native helpers earn no extra tool-family credit.

```text
java -jar omicsmatic-0.4.1.jar whatshap-tools --help
java -jar omicsmatic-0.4.1.jar whatshap-tools --export-setup NEW_SETUP
java -jar omicsmatic-0.4.1.jar whatshap-tools --request REQUEST.json --out NEW_RESULT
```

The standalone `org.jlinalg.cli.WhatsHapToolsCli` entry remains available with
`java -cp omicsmatic-0.4.1.jar`. Both entries use the same execution body.

## Warnings and required actions

**SKIP3 / exit 3 skips dependent analysis.** Exact prerequisites are missing,
forbidden or unqualified. Export setup from the selected JAR, read `SETUP.txt`,
and use a permitted Linux x86_64 host with CPython 3.11.11. Keep local WSL disabled.
Install/download is a separate explicit operation:

```text
python3 -B prepare_runtime.py --edition 2.4 --out /private/NEW_RUNTIME --allow-download
```

For offline setup, replace `--allow-download` with `--offline-archives DIRECTORY`
and supply every exact filename, byte length and SHA256 in `PROFILES.json`.
Choose edition 2.3 explicitly when required. Never infer an unreported author
version or refresh an old binding to accept changed software. Setup itself runs
no user analysis and installs no system package. Missing host load prerequisites
must be supplied by the administrator or the analysis stays skipped.

**FAIL2 / exit 2 admits no completed cohort or successful task prefix.** Read
`FAILURE.json`, its cause chain, `WARNINGS.md`, and each original process stdout,
stderr and ledger. Preserve original inputs and partial outputs, diagnose the
specific invalid data, integrity, process or capacity failure, then retry in a
NEW output path. Do not patch packages, drop inputs, rename biological IDs,
ignore CRC errors or silently change scientific settings. Root warnings list
all cohort-specific findings before the general instructions; successful CLI
output prominently reports when those findings need interpretation.

**Original 2.3 CRAM refusal is retained.** On the complete upstream PacBio CRAM
fixture, original 2.3 reports `Container header CRC32 failure` and an
`OSError: truncated file`. Original 2.4 processes the identical 38,094-byte file,
SHA256 `06abb4034e71e6a23c65b06c69eb23178c87a91e50d82530fe9060c210191aeb`.
The adapter preserves the original 2.3 failure and rejects its entire declared
cohort, including earlier successful tasks. It does not patch the source,
convert inputs or upgrade editions automatically. Choose another edition only
when the scientific protocol explicitly permits it. This observed context is
not a universal statement that all CRAM inputs fail in 2.3 or succeed in 2.4.

Zero phased calls, missing read-group matches and zero tagged reads remain
measured outcomes with warnings. They do not establish biological absence or
independent phase accuracy.

## Complete declared inputs and scientific choices

Edit every path, task/alignment list, scientific setting and capacity in the
exported `request-example.json`. Task labels remain literal labels; output paths
use generated ordinals. All declared tasks, VCF samples and alignment files are
captured and checked before the first external command. No sample/chromosome/
region selector, pedigree inference, genotype-changing mode or automatic
preprocessing is applied. `phase_options` must be null for HAPLOTAG-only work;
`haplotag_options` must be null for PHASE-only work.

References require a complete local FASTA and matching FAI. Explicit
`reference: null` selects original `--no-reference`, with its allele-detection
quality warning; CRAM requires its local reference. Literal contig identities,
lengths and declared M5 evidence are checked. Missing M5 remains unassessed.
Reference/donor provenance is not inferred.

`reference_allele_policy: REQUIRE_MATCH` rejects VCF REF/reference disagreements.
With explicit `REPORT_AND_PRESERVE`, every disagreement is reported in
`reference-mismatches.tsv` and original alleles are passed unchanged to WhatsHap.
The complete mismatch-report capacity is enforced without truncation.
Reference consistency and biological accuracy at those sites remain unassessed.
The whole upstream one-read and PacBio fixtures contain such disagreements;
strict rejection and explicit original pass-through are qualified separately.

Read-group matching is the original default. `ignore_read_groups` is an explicit
assumption that all reads belong to the single literal VCF sample; the adapter
requires exactly one sample and reports that assumption. It never invents IDs.
The original RG-less fixture retains the warning that sample `sample` is absent
and returns zero phased calls. A separate whole upstream indel fixture phases
four calls; the independent original haplotag fixture assigns all 20 reads.

Original htslib/WhatsHap copies unmapped records with their existing mapping
annotations. The upstream unmapped fixture has nonzero MAPQ/start/mate-start
annotations; these are retained and counted with a prominent warning. Only
those flag-specific SAM validation exceptions are allowed. Strict reader mode,
CRC/header checks, every other SAM validation error, mapped-record bounds and
whole ordered core/non-phasing fields remain checked. No records are repaired
or filtered. Original phase-read labels 0/1 and haplotag labels H1/H2 remain distinct.

Haplotag input transport decodes the entire VCF, uses original PySAM BGZF/tabix
creation, then checks exact decoded-byte preservation and complete ordered
per-contig index populations. Trusted-GT phase preserves sample/variant identity,
allele content, missingness and ploidy. Source serialization differences remain
counted explicitly. Every BAM and phase/tag table is read completely, including
unmapped records and physical EOF. Failed/partial outputs stay available for
diagnosis but receive no completed-cohort marker.

## Runtime verification and validation scope

All14 dependency wheels, the selected WhatsHap wheel, and complete release source
are independently pinned. Every installed original wheel payload and source
file is checked. Only pip-rewritten top-level distribution RECORD files are
excepted; all 16 vendored records remain independently checked. Both editions
verify 4,757 wheel payload files and 431/435 release source files. Unexpected code,
links, changed metadata/archive/host-executable identities or changed venv
configuration refuse admission. The venv interpreter alias is retained when
invoking Python with `-I -B`; resolving that alias to the host interpreter would
lose the selected environment. Standard library, loader and shared libraries
remain trusted host prerequisites rather than independently sealed components.
Hashes do not authenticate a producer or saved execution history.

The public entry and actual original source controls, including complete phased
VCF rows and tagged BAM SQ/RG/core/all-tag populations, are documented in the
[qualification](literature/whatshap-workflow-validation/QUALIFICATION.json).
The earlier [runtime-component qualification](literature/whatshap-runtime-validation/QUALIFICATION.json)
is retained as a historical, narrower checkpoint. The phasing algorithm,
biological accuracy and complete paper pipelines are not independently refitted.

The [primary-source audit](literature/whatshap-source-audit/SOURCE-REVIEW.json)
checks all 250 complete frozen XMLs, including remaining text/table/attribute
contexts. Three Methods uses are distinguished from one supporting table cell,
two bibliography text entries and one bibliography-link attribute. P214 reports
edition 2.4; P247's Methods report phase 2.3 although its raw near-name extraction
is null. P210's author edition remains unreported. Preserve both null raw fields
and P214's existing 2.4 field; semantic review never rewrites the extractor record.
P210 Supplementary Note S3, P214 Table S5/deposited HiFi code and full benchmark
composition remain open for exact author recipes. Individual role review and
scoped tool execution do not establish whole-paper or whole-goal completion.
