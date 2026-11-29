# Continuing the 250-paper toolbox goal

The full goal remains active. The frozen cohort is 2023-10-23 through
2026-10-23: 250 papers (71 Nature, 104 Nature Genetics, 75 AJHG). The catalog
contains 453 named labels, 492 providers and 2,744 observations. There are
2,063 individually reviewed uses, 681 pending uses, 196 scoped families
(37 native and 159 upstream), and 236 missing labels. Source-role review and
a scoped tool integration do not establish whole-paper reproduction.

This milestone adds unchanged scDblFinder 1.23.4 RNA doublet detection, native
Java numerical methods and three primary-use reviews: P046, P049 and P228.
All 2,060 preceding reviews remain unchanged. Native numerical components
receive no additional family credit. P046 reports version 1.23.4 and score < 0.3;
P049 reports cluster-based detection, 0.8% per 1,000 nuclei and score > 0.5
exclusion; P228 reports doublet removal before SCTransform/Harmony without a
version or cutoff. Complete author calls and sample assignments remain unreported.

Validation: 24 Java tests, five source-review tests and seven catalog tests;
the twelve source/catalog tests and complete 250-XML replay pass on Windows
and Linux. The numerical controls cover 1,183 complete authored populations,
10,758 finite original-R results, 13 expected undefined-result refusals, and
11,772 exact cluster-pair index checks. Ten supported workflow cases have
qualification evidence. All 18 saved successful captures, including earlier
valid builds, verify on both hosts with their actual producers. Tampered score,
missing raw-result and identity-only wrong-producer controls fail on both hosts.

The current build's whole integer-count and expected-count examples produce
raw original result RDS files byte-identical to separate direct upstream calls.
The qualified integer sample/cluster controls retain their actual earlier
producer. The current build differs from that integer build in exactly one
uncompressed JAR entry: the R wrapper removes its unnecessary integer-only
input precondition. Every Java class, original scientific call, argument,
seed and population remains identical. Expected counts are supported by the
original source and are never rounded. Read INPUT-CONTRACT-COMPATIBILITY.json.
No author dataset or whole paper was reproduced.

**Warnings and required action:** original-source execution requires the exact
permitted Linux x86_64 profile. Missing, forbidden or unqualified prerequisites
produce SKIP3/exit3 and skip dependent analysis. Windows source requests skip;
Windows saved native verification is supported. Install the complete profile
only where permitted; otherwise ask the administrator to supply it and skip
analysis meanwhile. Analysis never installs software.

Invalid data, numerical/convergence warnings, nonfinite critical output,
capacity or integrity failures produce FAIL2/exit2 and no complete result.
Read WARNINGS.md, FAILURE.json, bundle/SOURCE-FAILURE.json, source/diagnostics.json,
effective-arguments.json and process stderr. Preserve whole inputs, all original
raw/partial/failed outputs, actual producing JARs and required runtimes. Diagnose
before NEW output. No source patches, external input subsets, identifier or
nonfinite repairs, silent setting changes or saved-identity refreshes are allowed.

Native Java checks all exported scores, original strict score > threshold calls,
whole observed-cell coverage, observed/artificial diagnostics, sample-weighted
rate summaries and available pair expectations. The diagnostic boundary is
inclusive (score >= threshold). The FNR/FDR/FPR diagnostics compare observed
cells with artificial doublets and are not biological error rates. Optional
paper cutoffs produce separate keep flags without removing rows or replacing
original classes. Java does not independently reconstruct the threshold optimizer,
train XGBoost, reconstruct forests or decode raw RDS. The original table return
does not contain fitted forests. Capture hashes do not authenticate execution history.

Two retained adapter findings have exact original-model replay proofs:

- The original two-sample result has 3,502 rows, 520 observed cells and 1,490
  artificial names reused across libraries. The original observed IDs and each
  sample's row IDs are unique. The old global-uniqueness assumption refused that
  result. The corrected adapter keeps every name unchanged and identifies rows
  by source sample and model ordinal. Both raw original results are byte-identical.
  See ARTIFICIAL-ID-FINDING.json and private artificial-id-finding-1.
- In a 3,352-row sample/cluster result, the old diagnostic export partially
  matched the sole dbr.per1k option as dbr: 0.008 instead of the original helper's
  weighted 0.00208150769230769. Native checking refused it. Exact option-name
  lookup corrects the derivative; the upstream result and scientific request
  remain byte-identical. Both dbr.per1k and dbr.sd controls pass. See
  OPTION-NAME-FINDING.json and private argument-prefix-finding-1.

Earlier fractional-count refusals describe the retired wrapper precondition,
not an invalid upstream input. The current build accepts the complete authored
expected-count example without rounding and refuses actual negative counts.
Earlier source-step completion markers are intermediate history; an outer
analysis FAILURE.json with no COMPLETED.json is not an admitted analysis.
Keep every failed/refused attempt without resealing or relabelling it as success.

The authoritative checkout is D:/projects/JLinAlg/build/fu-1. Private evidence
is build/tool-audit-934. Keep these actual producing locations:

- Current build/tool-audit-934/project-build-Windows-5/project-build/cli/omicsmatic-0.4.1.jar,
  SHA256 27373373836f696a83d892517e6570a7c963eacd5ee68b1c8613f1b326f172e3.
- The integer workflow captures use project-build-Windows-4's actual JAR.
  Earlier builds 1/2 and the native numerical build retain their own evidence;
  build 3 and both identity-negative copies remain retained as well.
- All 122 actual project JARs and 80 external scientific driver classes listed
  in build/tool-audit-934/protected-producers-2/PROTECTED-PRODUCERS.json.
- All raw source results and full original controls under qualification queues
  1/2/4, packaged-qualification-5, expected-counts-qualification-1 and portable
  native checks. Queue failures and controller failures remain retained.

The unchanged private runtime is /opt/omicsmatic-scdblfinder1234-audit934-runtime-2
in WSL JLinAlg-Omics-SAIGE-20261026. Binding is
build/tool-audit-934/runtime-binding-1/runtime-binding.json, SHA256
f0dfc2b411d78f219cea3cb41a42fd2c306d63f98984891a8cf915bdb032f49f.
The profile has R 4.4.3, 131 R packages, 228 conda packages, 38,459 runtime entries
and 18 bound host files. All 81 original ordinary/S4 definitions match before
and after execution. The first setup's missing MASS dependency and all earlier
source-guard diagnostics remain retained. No existing bound prefix was modified.
Setup requires at least 30 GB free. The request example declares 8 GiB RSS and
16 GiB address space; do not raise capacities automatically after a refusal.

Continue prioritizing practical impact and verified source roles. Current missing
label memberships include GraphPad Prism (47 papers), FACSDiva (17), Space Ranger
and bcl2fastq (10 each), nf-core and MaxQuant (6 each), and Azimuth (3). These are
observed corpus memberships, not new individually reviewed uses or implementation
credits. Vendor acquisition software, registration requirements and proprietary
GUI behavior must be assessed separately; generic statistics do not qualify a
GraphPad replacement. MaxQuant remains explicitly pending. Feasibility matters
alongside paper count.

nf-core readiness is retained in tool-audit-933/next-nfcore-readiness-1. Six papers
name five distinct pipelines: eager (P002, screening 2.4.4 versus ancestry 2.3.4),
rnasplice (P027 1.0.4), chipseq (P032 2.0.0; P169 1.2.1), atacseq (P169 1.2.1),
and hic (P228 2.1.0). P050's chipseq and literal ATAQ-SEQ editions are unreported.
P228's Arima/HiCExplorer/MAPQ10/GRCh38 choices remain explicit. A generic Nextflow
or HiC-Pro adapter does not qualify all these original pipelines.

Azimuth readiness is retained in tool-audit-933/next-azimuth-readiness-1. Eight
name contexts were reconciled: six positive contexts across three already
reviewed papers, introductory P083 comparison and retired P018 angular language.
No new review credit or runtime execution was claimed. Official master 0.5.1
and stable 0.5.0 identities/source are saved. Qualify complete permitted PBMC/liver
references and whole original queries; do not infer Azimuth versions from Seurat
versions or substitute generic nearest-neighbor annotation.

Cell Ranger/ARC remain user-excluded. MaxQuant/Andromeda/MaxDIA remain skipped
and pending; FINEMAP's unanswered separate terms remain pending. Previously
accepted academic runtime terms persist; do not ask for the same permission again.

Publish only to non-force robbyjo/OmicsMatic main without a release or tag.
Development literature HTML stays excluded from Pages. Preserve the unrelated
outer checkout, all registered worktrees and the separately checked-out local
main ref. Push the current selected commit directly to remote main. The actual
producing paths in this authoritative checkout must remain in place.

Feature commit `f9628a3248eaa2e0f09d2d33f2e3f0db801f4f03` is on GitHub main; all 61 selected files were read back exactly. Pages succeeded and both development reports return HTTP 404. Cleanup removed 79508 verified temporary files (2784422647 logical bytes); observed D: free-space change was 2951217152 bytes. All 202 actual producers were rehashed unchanged and saved native verification passed after cleanup. See CLEANUP.json and PUBLICATION.json. The full 250-paper goal remains active. The separately checked-out local main worktree and all unrelated checkouts remain untouched.
