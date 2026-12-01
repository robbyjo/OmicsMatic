# GLIMPSE integration in progress

GLIMPSE remains pending in the tool catalog. The primary-source census and
original-runtime prerequisites are implemented and the runtime component has
[passed genuine Linux controls](literature/glimpse-runtime-validation/QUALIFICATION.json).
The complete imputation adapter
and its scientific output comparisons are still being developed. Setup or help
commands do not qualify imputation, an author recipe or a complete paper.

The runtime/chunk component's 22 focused native tests passed on Windows and
Linux. Fourteen original
diagnostic commands cover the 12 unmodified executables and two genuine
zero-exit argument errors. Fourteen negative cases refuse unavailable, corrupt,
forged, incomplete or subsequently changed runtimes. The native chunk parser
preserves the original six-column/ eight-column edition distinction and source
metrics. Whole original chr22 tutorial runs have now passed for both editions:
28 GLIMPSE1 chunks and 16 GLIMPSE2 chunks each report 929,834 reference markers.
The initial failed control attempt and its corrections remain recorded.

The new typed cohort request and native BCF/CSI association components bring
the focused Windows suite to 43 passing tests. The CSI auditor independently
checks complete raw record bytes, genomic spans, query bins, linear offsets,
metadata counts and EOF. It passed all records in the original GLIMPSE1 ligated
and sampled outputs (929,834 each) and GLIMPSE2 ligated output (928,514).
These request and CSI components also passed Linux validation in the subsequent
55-test suite. They are not yet wired into a public imputation command. Their
earlier [component status](literature/glimpse-runtime-validation/REQUEST-CSI-COMPONENT-STATUS.json)
records the preceding 43-test Windows snapshot without changing its identities.

Both [whole original baseline jobs](https://github.com/robbyjo/OmicsMatic/actions/runs/46496083105)
completed successfully. GLIMPSE2's logs explicitly report skipping monomorphic
reference sites with its default setting. GLIMPSE1's original `sample --solve`
output contains phased GT alone: it removes GP, DS and HS. The preceding
ligated output retains those fields but has unphased GT. An adapter must expose
these distinctions and establish the required phased-GT/posterior association
before claiming the P078 ancIBD input role. Neither run reproduces an author
recipe or establishes biological accuracy; GLIMPSE remains pending with zero
new catalog or paper-review credit.

A native paired GT/GP association component now preserves all 929,834 solved
genotypes and original probability payloads in the complete GLIMPSE1 baseline.
The focused Windows and Linux suites each pass 55 tests. This component copies the supplied
target GT; it does not phase or estimate probabilities. It preserves the
upstream legacy `GP Number=3` declaration, Float32 bits, missing values and
vector ends. It writes a complete CSI index from the finalized BCF bytes and
audits every original and output record. Mismatched sample order, alleles,
record populations, corrupted indexes or capacity failures admit no completed
prefix. Its [development status](literature/glimpse-runtime-validation/POSTERIOR-COMPONENT-DEVELOPMENT.json)
identifies the read-only author recipe and records the initial failures and
corrections. Independent Linux comparison with original `bcftools annotate`
passed for every record and every INFO/FORMAT payload bit. Original HTSlib
queries through the native index recovered all 929,834 SNPs in two disjoint
interval sets. Independent long-span interior queries and empty-contig queries
also passed. The [qualification](literature/glimpse-runtime-validation/POSTERIOR-COMPONENT-QUALIFICATION.json)
records the actual producing JAR and the exact source snapshot. The first
Linux controller assumed a contig length absent from the original header;
the correction preserves that header and tests the complete supported BCF
coordinate domain. Its failed attempt remains recorded separately.

The development workflow now captures and preflights the complete declared
reference and target cohorts, maps, alignments, FASTA and indexes. It builds
edition-specific original chunk/split/phase/ligate/solve commands and checks
complete output populations against an exact allele-occurrence ledger.
Completed task files remain bound to their original hashes throughout the
cohort. GLIMPSE2's public execution at source snapshot `9281a6de` matched all
928,514 original tutorial records, including every INFO/FORMAT payload bit.
GLIMPSE1 initially refused valid rows whose PL field was absent; that intake
check is now corrected without adding likelihood vectors or changing inputs.
The [versioned attempts](literature/glimpse-runtime-validation/WORKFLOW-ATTEMPTS-20261201.json)
retain the successes and failures separately. A common final-source whole
workflow and refusal qualification remains pending. GLIMPSE receives zero
family or paper-review credit from these development checkpoints.

The public development command is:

```text
java -jar omicsmatic-0.4.1.jar glimpse-tools --help
java -jar omicsmatic-0.4.1.jar glimpse-tools --export-setup NEW_DIRECTORY
```

The standalone `org.jlinalg.cli.GlimpseToolsCli` entry point remains available.
The [dispatch checkpoint](literature/glimpse-dispatch-validation/CHECKPOINT.json)
preserves the exact previous public interface and verifies the complete
201-family catalog through its existing source identities. Public dispatch
adds no scientific qualification or catalog credit.
Run `python tools/literature/glimpse_dispatch_checkpoint.py` from the source
checkout to verify this preservation boundary.

Export writes setup assets and editable example requests for both editions. It
installs nothing and performs no analysis. Analysis requires an explicitly
prepared, permitted Linux x86_64 AVX2 runtime and a complete request. Local WSL
must remain disabled. The executor is under development; use the previously
qualified components only within their recorded scope until the complete Linux
workflow comparison is finished.

Input checks cover original BGZF VCF with TBI/CSI, BCF with CSI, BAM/CRAM with
their declared indexes, local FASTA/FAI/GZI, exact cohort order and ploidy,
likelihood shapes, and source-directed reference exclusions. No input index is
regenerated. A separate native index may be generated for a newly produced
stage BCF. FASTA BGZF block offsets are checked directly against the original
GZI; the empty terminal-block entry is optional, while every data-block entry
is required. The original inputs remain unchanged.

GLIMPSE2 likelihood execution uses a direct reference when
`impute-reference-only-variants` is false. In upstream 2.0.1 this path reads
non-SNP likelihoods even when `use-gl-indels` is false; the executor preserves
that behavior and emits a warning. The binary-reference likelihood path honors
the indel switch and retains the binary reference's site population. These
source behaviors require review before interpreting a result. Neither
successful component tests nor an exit-zero upstream process establishes
whole-workflow qualification or biological accuracy.

The [complete workflow validation action](../.github/workflows/glimpse-workflow-validation.yml)
builds the actual executable JAR and tests both explicit editions on Linux.
Its `whole` mode uses the complete original chromosome 22 tutorial inputs,
including all 3,199 reference samples and 929,834 source-prepared variants,
without an additional genomic, read or sample subset. It runs the adapter and
fresh unchanged original stage commands on the same host, then compares every
ordered marker and every INFO/FORMAT payload bit. GLIMPSE1's solved GT plus
original GP association is also checked against original `bcftools annotate`.
This describes the controls; their complete results are required before
workflow qualification.

The action's separate `negative-only` mode uses the same complete prepared
inputs to test missing-runtime SKIP3, whole-record capacity failure, a corrupted
index in the second declared task, and owned-process wall expiry. It requires
no completed cohort prefix, no source analysis before complete cohort preflight,
and no surviving owned processes after the process-time failure. Unit fixtures
also check quantized probabilities without normalization, mixed ploidy, sample
order, missing/extra late output records, nonfinite values and full marker-ledger
suffixes. No test automatically grants family or paper-review credit.

The `qualify` mode runs the complete-input refusal checks and public JAR
execution against fresh original stages using the same prepared inputs. It
writes a completed control result only after both parts pass. An index already
written by an original tool is preserved and checked, rather than recreated.
Missing PL/GL fields remain absent; the original reader retains its initial
likelihoods at those cells, and the workflow reports them prominently.

The `public-native` mode executes `java -jar ... glimpse-tools` on the complete
tutorial inputs and compares its whole outputs against the separately pinned
original baseline run 46496083105. It requires identical original input bytes,
the complete ordered reference sample list, the same preprocessing version, and
all original BCF/CSI identities before execution. It does not replace a pending
fresh-original comparison or claim execution-history authentication. An earlier
original run can be reused without rerunning its HMM or taking a smaller dataset.

The [source audit](literature/glimpse-source-audit/SOURCE-REVIEW.json) replays all
250 frozen primary XMLs. Three paper-tool uses span nine named paragraphs and
two additional text contexts. P078's primary code-availability section names
GLIMPSE 1.1.1, while its original near-name extraction remains null. P071 and
P092 name the GLIMPSE2 generation without a patch release. The ordinary English
word in P094 is excluded. Separate GT/GP interpretation, ancIBD, Eagle and
scikit-allel stages do not become GLIMPSE implementation credit.

The explicit runtime profiles are original upstream releases 1.1.1 and 2.0.1.
Selecting 2.0.1 does not infer an author patch version for P071 or P092. Complete
Git blob identities for 520 and 680 source members and SHA256 identities for all
12 official static executables are retained in the packaged profile. Source
archives and release binaries are independently identified; a reproducible
source-to-binary build and execution-history authentication are not claimed.

On a permitted Linux x86_64 AVX2 host, use the source checkout for separate
prerequisite preparation:

```text
python3 -B src/main/resources/org/jlinalg/omics/glimpse/prepare_runtime.py \
  --edition 1.1.1 --out /private/NEW_GLIMPSE_RUNTIME --allow-download
```

For offline setup, replace `--allow-download` with
`--offline-files /exact/original/files`. Supply every selected original filename
and complete SHA256 from `PROFILES.json`. Setup creates a new private directory,
runs no executable and performs no analysis. Java independently verifies the
selected embedded profile, every binary's full bytes/static ELF structure,
metadata, permissions and complete runtime population. Refreshing a binding's
hashes cannot admit a different executable.

**Warnings and required actions:** keep local WSL disabled. SKIP3/exit 3 means a
prerequisite is missing, forbidden or unsupported: skip dependent analysis and
provide the exact permitted runtime or offline files. FAIL2/exit 2 means invalid
inputs, integrity or capacity failure: preserve the failed output, diagnose the
error and retry in a new path. Do not patch executables, refresh saved identities
or substitute editions. Reference panels, genetic maps, genome build, sample
membership, quality filters and model settings require explicit declarations.
No reference panel or user study input is bundled or downloaded by setup.

The original argument parser can exit zero after reporting an invalid option.
The developing workflow must validate whole declared inputs and complete output
populations before reporting a scientific result. Diagnostic probes and a green
process exit alone do not establish successful imputation or biological accuracy.
