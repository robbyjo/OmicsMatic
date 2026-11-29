# Continuing the 250-paper toolbox goal

The full goal remains active. The frozen cohort is 2023-10-23 through
2026-10-23: 250 papers (Nature 71, Nature Genetics 104, AJHG 75).
Current catalog: 453 named labels, 492 provider definitions, 2,744 observations,
2,060 individually reviewed uses and 684 pending uses. There are 195 scoped
families: 37 native and 158 upstream; 237 labels remain missing. Source-use
review and a bounded integration do not establish whole-paper reproduction.

This milestone adds unchanged MungeSumstats 1.10.1 formatting/QC and conversion
between explicit GRCh37/GRCh38 references, plus native Java sample-size,
signed-Z and allele-swap numerical methods. It adds one P189 primary review,
expands P019 with its formatting/identifier context and preserves P120 exactly.
The numerical components receive no separate family credit. Paper package
editions, exact reference releases and full commands remain unreported.

Validation: 18 Java tests, 19,635 original-R numerical comparisons, and 12
source/catalog tests (the latter replayed on Windows and Linux). Nine complete
valid original-input workflows and ten expected refusals are retained. All nine
captures pass saved native verification on both platforms, with tamper and
wrong-producer refusal on each. The controls cover both builds, dbSNP144/155,
both complete original bundled Ensembl conversion chains, source-ID inference,
original educational/VCF files and explicitly authored whole-row variants.
The unchanged malformed original IEU file is an expected FAIL2, with its raw
224-row returned model retained.
No author study dataset or whole paper was reproduced.

**Warnings and required action:** missing/forbidden/unqualified prerequisites
produce SKIP3/exit3 and skip dependent analysis. Install the exact complete
profile only where permitted; otherwise ask the administrator to supply it.
Invalid data, capacity, nonfinite critical output or numerical/integrity failure
produces FAIL2/exit2 and no complete result. Read WARNINGS.md, FAILURE.json,
bundle/SOURCE-FAILURE.json, diagnostics and the original QC/exclusion logs.
Preserve every whole input and raw/partial/failed result. Diagnose before a NEW
output; do not patch upstream, take external input subsets, repair IDs/nonfinite
values, silently change parameters or refresh an old saved identity to pass.

The original package treats A1 as reference/non-effect and A2 as alternative/effect,
can infer effect direction from ambiguous column names, and applies requested
QC/imputation/filtering. Inspect these operations against the original study.
The default example keeps all 93 input rows before original QC returns 45 after
excluding 48 non-biallelic variants. Native checks do not independently establish
allele meaning, full reference QC or raw-RDS correctness. Original QC precedes
lift-over; no automatic target-reference QC rerun is inferred.

Original P-derived Z can be Inf or NaN at P=0; such results remain retained and
are refused rather than capped. Read the [guide](../../mungesumstats-tools.md)
and [qualification](QUALIFICATION.json) for the exact scope and remedies.

**Retained parser finding:** the unchanged bundled IEU file has 418 physical
lines including its header. Original fread stops at line 408 after 406 parsed
data rows, then source QC returns 224 finite rows. Inconsistent physical lines 408
and 409 and the unread remainder remain unchanged. The earlier complete marker
is historical: that capture is explicitly invalidated and unreportable.
Current R execution and Java result admission refuse the premature-parser
warning as FAIL2. Read source/PARSER-FAILURE.json and
[the finding](PARSER-FAILURE-FINDING.json). Obtain the complete valid original
summary file; do not fill fields, discard the remainder, patch fread or accept
a parsed prefix. All valid earlier controls retain their own actual producer
without resealing.

**Retained numerical finding:** the first native binary64 mean disagreed with
80 of 3,159 additional tied-maximum integer sample sizes. The corrected method
emulates the qualified R4.3.3 x86_64 two-pass 64-significand-bit mean; all 3,159
regressions and 16,476 earlier comparisons pass. The old JAR, actual scientific
driver class, whole original groups and every difference remain at original
paths. Original upstream R workflows never call that standalone Java sample-size
API, so their completed models remain valid source results. The current JAR
passed a complete valid default workflow and rejects the unchanged malformed
IEU example. Unchanged earlier controls, including the P-derived-Z controls,
retain their actual original producers without resealing or identity refresh.
Read [the finding](R-MEAN-FINDING.json) and
[the byte-comparison reuse proof](WORKFLOW-REUSE-PROOF.json).

The authoritative checkout is `D:/projects/JLinAlg/build/fu-1`.
Private evidence is `build/tool-audit-933`. Preserve these producing paths:

- Current `build/tool-audit-933/project-build-Windows-3/project-build/cli/omicsmatic-0.4.1.jar`,
  SHA256 `587eaee0a96a4618acb5e1e6e9a7dbe47f41eb4c9ad72d902ce31dea0aafee1c`.
- Earlier `project-build-Windows-1/project-build/cli/omicsmatic-0.4.1.jar` and
  `integer-tie-qualification-1/classes/IntegerTieProbe.class` under the same audit.
  The earlier JAR's standalone sample-size API has the documented discrepancy;
  use the corrected artifact for new sample-size calculations.
- All 114 actual project JARs and 80 external scientific driver classes listed
  in `build/tool-audit-933/protected-producers-3/PROTECTED-PRODUCERS.json`.
- Final controller evidence `packaged-qualification-5`, earlier queues 1/2/4,
  the failed bookkeeping-only aggregator 3, and all native/capacity failures.

The unchanged private runtime is
`/opt/omicsmatic-mungesumstats110-audit933-runtime-1` in WSL
`JLinAlg-Omics-SAIGE-20261026`, bound by
`build/tool-audit-933/runtime-binding-1/runtime-binding.json`.
It contains R4.3.3, 123 packages, 57,786 runtime members and 18 host files;
all 129 original MungeSumstats functions are checked. Six complete original
reference archives (15,559,392,486 download bytes) remain under
`/opt/omicsmatic-mungesumstats110-audit933-references-1/archives`.
Do not modify the bound prefix or discard these required archives. Setup needs
at least 80 GB free; health queries used about 15 GB RAM. The declared example
limits are 24 GiB sampled RSS and 32 GiB address space, without automatic increases.
An initial primary annotation-index HTTP 403 and the verified original-mirror
recovery are both retained. No upstream namespace or downloader was patched.

Continue high-impact feasible gaps and the remaining primary-use review.
Azimuth readiness is saved privately in `next-azimuth-readiness-1`: all 250 XMLs
were checked, eight name contexts reconciled (six positive contexts across
three existing reviewed papers, introductory P083 discussion and retired P018
angular language). No new credit, runtime installation, reference download or
scientific execution was claimed. Official master and stable-tag identities,
original source and GPL3 license were saved for later edition/dependency review.
Qualify complete permitted PBMC/liver references and whole original query
examples before admitting a mapper. Do not infer an Azimuth edition from the
separately reported Seurat version or replace original mapping with generic
nearest-neighbor annotation.

scDblFinder readiness is saved privately in `next-scdblfinder-readiness-1`.
The complete 250-XML census found three positive primary contexts with no
existing reviews; three review drafts are ready but receive no credit until a
later explicit admission. P046 reports 1.23.4; P049/P228 editions are unreported.
The complete unmodified original 1.23.4 source archive and GPL3 license were
retrieved from upstream commit `4088b789d305eb2fd43b6f64e6d4b573834a95ea`;
matching the version does not establish the author's exact commit. No runtime
was installed or scientific model run. Audit the original classifier/dependency
profile and sample/cluster assignments before implementation. Keep P046's
score < 0.3 criterion, P049's score > 0.5 exclusion and 0.8% per 1,000-nucleus expected
rate, and P228's unspecified doublet criterion distinct. Do not apply a pooled
rate automatically to P049's entire initial 351,737-nucleus dataset. This and
Azimuth are practical next candidates; Bismark and GLIMPSE are other feasible
gaps. Prioritize measured paper coverage and practical impact.

Cell Ranger remains user-excluded; MaxQuant/Andromeda/MaxDIA remain skipped/pending.
FINEMAP's separate unanswered terms remain pending. Existing academic runtime
permissions persist. Do not ask again for already accepted terms.

Publication targets non-force GitHub `robbyjo/OmicsMatic` main without a release
or tag. Development literature HTML stays excluded from Pages. Keep the unrelated
outer checkout, every registered worktree and the separately checked-out local
main worktree intact. Push the selected current commit directly to remote main;
do not reset another worktree's main ref. The authoritative checkout contains
actual producing paths and must remain in place. Cleanup removes only verified
stale task compiler outputs and exact unsealed source duplicates, retaining
scientific evidence, archives, runtimes, reports, original source snapshots,
all failed attempts and every actual producer at its producing path.

Feature commit `3b2892c1ab4a0926b10b0f81147d75cbb2eb1c28` is on GitHub main; all 84 selected files were read back exactly. Pages succeeded and both development reports return HTTP 404. Cleanup removed 53577 verified temporary files (1857756059 logical bytes); observed D: free-space change was 1969618944 bytes. All 194 actual producers were rehashed unchanged and saved native verification passed after cleanup. See CLEANUP.json and PUBLICATION.json. The full 250-paper goal remains active. The separately checked-out local main worktree and all unrelated checkouts remain untouched.
