# Paused Bismark checkpoint

The research goal is paused. This commit preserves an unfinished component;
it does not admit a Bismark runtime adapter or any new catalog/review credit.
The catalog remains 250 papers, 198 scoped families (37 native, 161 upstream),
2067 reviewed uses, 677 pending uses and 234 missing labels.

The added native Java BismarkPaperCriteria API implements separately supplied
P046 coverage/conversion and P061 primary methylome/contact criteria. Missing
evidence stays unassessable; nonfinite/invalid values are errors. Exact lambda
count comparisons avoid large-integer rounding. The observed P061 lambda
non-conversion bound is separate from cell selection. No methylation estimator,
mapping denominator, contact caller or downstream clustering is inferred.
Eight targeted component tests passed offline. See STATUS.json for the precise
compilation and test scope; a complete caller/workflow has not been tested.

**Warnings and required actions:** do not treat this checkpoint as a Bismark
analysis command or whole-paper reproduction. No Bismark runtime was installed
or executed. Before source analysis, explicitly resolve historical patch and
aligner-engine choices, prepare complete permitted runtime/reference inputs,
and implement/test the adapter. Missing or forbidden prerequisites must skip
dependent analysis with clear setup instructions. Invalid/nonfinite/integrity
or complete-capacity failures must admit no result. Preserve all original
inputs, failures, runtimes and actual producing artifacts; never patch upstream,
silently repair metadata, subset external inputs to pass or refresh old hashes.

When the user resumes the goal, continue here:

1. Read SOURCE-INTAKE.json and private build/tool-audit-937/source-intake-1.
   All 250 primary XML hashes/DOIs were checked; four contexts cover three papers.
   Keep the existing P061 review and entire observation unchanged. Two new
   paper-use reviews are pending, with no ledger mutation at this checkpoint.
2. Inspect the original pinned Bismark 0.16.2,0.20.0,0.20.1 sources, complete
   Bowtie2 2.4.1 source/binary and cemba_data 1.6.8 source archives retained in
   build/tool-audit-937. Exact archive identities are in SOURCE-INTAKE.json.
   The papers' bare0.20/2.3 labels do not establish exact patches. The deposited
   YAP two-pass template uses --bowtie1 while the Methods name Bowtie2; record
   that discrepancy and never silently switch engines. Bowtie2 2.3.0 official
   release metadata were inspected, but its binaries were not downloaded.
3. Implement and qualify full explicitly declared input cohorts: reference
   preparation, appropriate mapping layouts/strands, original deduplication,
   declared replicate processing and methylation extraction. Ordinary paired
   WGBS and YAP's separate-read one/two-pass modes must remain distinct.
   Match complete original output against direct upstream controls and verify
   saved captures with actual producers. Retain reference-only/missing/zero
   findings and source defaults without inventing scientific semantics.
4. Only after that qualification, append the two pending source reviews and
   admit scoped family coverage using a preserved full 198-family predecessor.
   Continue other high-impact feasible gaps without redefining the full goal.

The authoritative checkout is D:/projects/JLinAlg/build/fu-1. Preserve the
seven registered worktrees, separate local main checkout and dirty outer
checkout. Cell Ranger/ARC remain excluded; MaxQuant/Andromeda/MaxDIA remain
skipped/pending; FINEMAP terms are unresolved. Existing private academic
SCENIC+/IMPUTE2 permissions persist. No release/tag or website change is needed.

Checkpoint publication and scoped cleanup closure are pending.
