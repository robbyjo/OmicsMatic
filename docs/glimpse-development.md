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
These new components have not yet been qualified on Linux or wired into a
public imputation command. Their [component status](literature/glimpse-runtime-validation/REQUEST-CSI-COMPONENT-STATUS.json)
records the source identities and the scope of validation.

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
The focused Windows suite passes 55 tests. This component copies the supplied
target GT; it does not phase or estimate probabilities. It preserves the
upstream legacy `GP Number=3` declaration, Float32 bits, missing values and
vector ends. It writes a complete CSI index from the finalized BCF bytes and
audits every original and output record. Mismatched sample order, alleles,
record populations, corrupted indexes or capacity failures admit no completed
prefix. Its [development status](literature/glimpse-runtime-validation/POSTERIOR-COMPONENT-DEVELOPMENT.json)
identifies the read-only author recipe and records the initial failures and
corrections. Independent Linux comparison with original `bcftools annotate`
and HTSlib overlap queries is pending. The whole imputation adapter remains
unfinished.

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
