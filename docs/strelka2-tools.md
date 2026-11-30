# Strelka2 somatic cohort workflows

`strelka2-tools` connects the original Strelka2.9.10 somatic caller and its
original scoring models to complete, explicitly declared tumor/control pairs.
Native Java checks all supplied BAM/CRAM records, the literal local reference,
declared reference checksums, complete per-contig index populations and every
original output record. Native supplied-evidence paper masks are separate from
the original caller and do not remove output rows or change original FILTERs.
Require a workflow `COMPLETED.json` and successful saved verification with its
identical actual producing JAR before using results. A load probe qualifies no fit.

The selected [official2.9.10 release](https://github.com/Illumina/strelka/releases/tag/v2.9.10)
and [tagged GPLv3 license](https://github.com/Illumina/strelka/blob/v2.9.10/LICENSE.txt)
identify this edition. The complete original binary/source archive identities,
source commit and every original binary-payload member are in `PROFILE.json`.
Later repository-branch terms or another edition are not substituted.

Execution requires Linux x86_64, including WSL. Saved native verification works
on Windows or Linux and runs no original fits. Preserve its actual producing JAR
at its original path along with the complete input/setup/capture evidence.

Export separate setup:

```sh
java -jar "$OMICS_JAR" strelka2-tools --export-setup /private/NEW_setup_assets
```

Read the exported `SETUP.txt`. Use Linux Python3.11+ for setup and an existing,
permitted complete Python2.7.15 source prefix. The helper copies that prefix in
full into new private files, initializes its standard-library cache there, checks
the original source prefix is unchanged, extracts the whole original Strelka
archive, then binds both complete payloads and selected executable/helper load
dependencies. The existing shared Python source prefix is never executed by
setup. This is a prerequisite step and performs no scientific analysis.

```sh
python3 -B prepare_runtime.py \
  --python-source-root /existing/complete/python2715 \
  --runtime-parent /private/NEW_strelka_runtime \
  --offline-archive /offline/strelka-2.9.10.centos6_x86_64.tar.bz2 \
  --out /private/NEW_runtime_setup
```

Where downloads/install are permitted, omit `--offline-archive` and explicitly
add `--allow-download`; both exact original binary/source archives are fetched.
If setup is forbidden or a prerequisite is unavailable, retain the skip and ask
the administrator to supply the exact permitted offline prerequisite. Analysis
never installs or downloads software. Keep every earlier successful or failed
setup report; do not refresh its expected identities.

Use the exported `request-example.json`. Declare the complete common FASTA/FAI,
every tumor/control pair and each original BAM/BAI or CRAM/CRAI file. Current
CRAM decoding supports2.1/3.0, using only the supplied literal local FASTA; SAM,
CRAM3.1, implicit format conversion and implicit library merges are unqualified.
Each original Strelka pair accepts one alignment file per role; multiple technical
libraries require a separately explicit, qualified whole-library preparation.
The common-reference batch retains all declared pairs. Heterogeneous references
require separate complete reference-explicit requests.

Declare `MATCHED_NORMAL` or `SHARED_CONTROL` per pair. The wrapper cannot establish
biological matching. Original output columns remain exactly `NORMAL,TUMOR`, as
Strelka emits them; supplied literal biological sample IDs and pair IDs remain
mapped separately. Ordinal output directories do not rename biological IDs.
Available original header/record SM labels must match the supplied label. Absent
RG/SM evidence remains explicitly unassessed; no tag is inserted or repaired.
Duplicate labels across distinct tumor/control files remain literal. The source
caller uses file roles; verify specimen/file provenance independently.
Shared controls count once for each declared pair when applying the complete
alignment-record capacity. Every pair/input is checked before any original fit.
A later failure admits no complete cohort; all earlier raw results remain retained.

`WHOLE_GENOME` retains the original whole-genome defaults. `TARGETED` explicitly
passes `--exome`, which disables original high-depth filters. Empirical scoring
can be explicitly disabled; no score is then inferred. Jobs, workflow memory,
per-call memory and all process/data capacities are explicit. No settings or
capacities change automatically.
The command always supplies original `--retainTempFiles` as an explicit evidence
retention option. Original intermediate files remain available along with final
outputs; provision disk/process capacities for the complete retained workflow.

A complete BGZF/Tabix BED can define calling regions. All original intervals,
including overlaps, remain unchanged; chromosome grouping/coordinate order,
reference bounds and complete per-contig indexed populations are checked. This
does not independently prove every subinterval or reinterpret original indel
boundary behavior. Optional complete BGZF/Tabix candidate and forced VCFs are
passed separately and checked against the full reference/index populations.
Strelka can ignore unnormalized candidate indels; forced unnormalized indels
can fail. The wrapper never normalizes or certifies left-normalization. Supply
properly prepared original resources and inspect the original diagnostics.

Forced SNV inputs request sites and do not force their supplied ALT. The source
can emit reference-only rows with `ALT=.`. These rows are retained, matched to
the complete declared forced-site inputs, and have unavailable allele-specific
fractions. No ALT or AF=0 is invented. Strelka does not directly report a fitted
somatic AF in these files. The labelled native tier1 fraction uses REF/ALT+'U'
counts for SNVs and TAR/TIR for indels, with denominator ref+alt. It does not use
DP, other reads or tier2 counts. A zero denominator also remains unavailable.

```sh
java -Xmx3g -jar "$OMICS_JAR" strelka2-tools \
  --request request.json --out /private/NEW_cohort
java -Xmx3g -jar "$OMICS_JAR" strelka2-tools \
  --verify /private/NEW_cohort/bundle --scratch /private/NEW_check
```

**SKIP3 / exit3:** missing, forbidden or unqualified exact prerequisites skip
dependent analysis. Read the named prerequisite and complete permitted setup
separately or retain the skip.

**FAIL2 / exit2:** invalid data, changed input/runtime, numerical/convergence,
nonfinite critical output, process or complete-capacity failures admit no complete
result. Inspect root/bundle `WARNINGS.md`, `FAILURE.json`, `failure.stacktrace`,
`source-findings.json` and every original process/pyflow log. Preserve whole
original inputs, raw/partial/failed outputs, actual JAR/driver classes and required
runtimes. Diagnose before new paths. Never patch upstream, truncate external
inputs, relabel IDs, repair nonfinite values, change science/capacity silently or
refresh old evidence identities.

**Unassessed reference identity:** every declared alignment M5 is checked against
the complete literal local reference. If M5 is absent, matching names/lengths and
local decoding do not certify that the supplied FASTA is the original alignment
build. Check authoritative reference/alignment provenance before interpretation;
the missing checksum remains prominently unassessed. No remote reference cache,
URI or contig alias is used by the native CRAM decoder.

**Zero calls, all filtered records and unavailable fractions:** inspect complete
read coverage, reference, targets, original scores/filters and declared settings.
These findings do not establish biological absence. Missing evidence stays
missing. Original model outputs, warnings and all metadata remain retained.

The source audit preserves three paper uses and four named contexts. P042's
reported tumor VAF<=5% bound is literal; its MQ/population-AF estimators and
CancerVision caller reconciliation remain unknown. The existing native
`SomaticPaperCriteria` mask accepts supplied evidence; no extra native-family
credit is assigned. P132 has distinct CPLD-CH and CHIP definitions. Native
`Strelka2PaperCriteria` preserves strict/inclusive boundaries, exact cohort
proportions and conditional tests. Binomial convention/counts, depth/VAF
estimators, candidate/list membership, jointly stated age/rs7705526 logic and
TET2 protein-to-genome exception mapping require separately supplied evidence.
P137 uses Strelka2 for HLA indels; MuTect1.16, Polysolver, alignment, consequence
annotation and cross-biopsy rescue remain separate. No original author input,
historical unknown setting, full clinical workflow, whole paper or biological
error rate is established by software controls.

Saved verification checks the complete captured inventory, producing JAR, setup
evidence, explicit input/role population and exact reconstructed source commands,
then recomputes selected complete native contracts. It reruns no original
caller/scoring model, readmits no host and does not authenticate execution history.
Retain raw original statistics and logs; native checks do not independently
reconstruct every adaptive model, random forest, filter or index algorithm.
