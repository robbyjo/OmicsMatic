# Continuing the 250-paper toolbox goal

The full goal remains active. The frozen cohort is 2023-10-23 through
2026-10-23: 250 papers (Nature 71, Nature Genetics 104, AJHG 75).
Current catalog: 453 named labels, 492 provider definitions, 2,744 observations,
2,059 individually reviewed uses and 685 pending uses. There are 194 scoped
families: 37 native and 157 upstream; 238 labels remain missing. Individual
source-use review does not establish whole-paper reproduction or completeness.

This milestone adds Slingshot, native Java geometry/assignment/rank/convergence
checks, and unchanged upstream curve fitting. It adds seven source reviews,
recovers P165's Results use and explicitly archives/retires P018's angular
“azimuth” false hit. Azimuth has three reviewed positive uses and remains missing.
Only P073 reports Slingshot 2.10.0; other author editions/commands are unreported.

Validation: 18 Java tests and 14 source/catalog tests; nine complete packaged
workflows and ten refusals; all nine captures verified natively on Windows and
Linux, with tamper and wrong-producer refusal on both. The complete original
140-row example and original tutorial blocks 0–12 are retained. The latter keeps
all 750×300 raw counts and all 300 cells; the original gene filter retains 724
genes before original normalization/PCA/UMAP/clustering. Java does not independently
refit the graph, curves, splines or preprocessing, decode raw RDS or compare plots.

**Scientific warning:** an original control with three explicitly unclustered
rows returned finite pseudotimes although its global normalizer and all 280 ranks
were NaN. Its original capture remains immutable and is marked unreportable.
Current code retains the full population and returns FAIL2 for a nonfinite global
rank normalizer. Per-lineage structural pseudotime NA remains valid with positive
total row weight. Read [the finding](GLOBAL-RANK-FINDING.json),
[qualification](QUALIFICATION.json) and [guide](../../slingshot-tools.md).

The authoritative development checkout is `D:/projects/JLinAlg/build/fu-1`.
Private evidence is `build/tool-audit-932`. Preserve these actual producing paths:

- `build/tool-audit-932/project-build-Windows-4/project-build/cli/omicsmatic-0.4.1.jar`
  (current), SHA256 `c70e3c716383f4a4156f0be6929f1ad696d87d3ed9a1c43cb7df3a490936c4f6`.
- Earlier producing JARs in `project-build-Windows-2` and `-3`, including the
  original unreportable unassigned-cell result in `packaged-unassigned140-1`.
- All 108 actual project JARs and 79 external scientific driver classes listed in
  `build/tool-audit-932/protected-producers-1/PROTECTED-PRODUCERS.json`.
- Current private runtime `/opt/omicsmatic-slingshot210-audit932-runtime-3` and
  binding `build/tool-audit-932/runtime-binding-4`. Earlier runtimes/bindings,
  full original archives, every failed/partial model and raw inputs remain retained.

Runtime 1 lacked DelayedMatrixStats. A cold graphics probe added only font-cache
members to runtime 2; they were archived and runtime 2 restored exactly to its
unchanged binding. Runtime 3 was warmed before binding. Never install or warm
graphics into a bound scientific runtime or refresh saved identities to pass.
Use fresh outputs and the exported explicit setup where installation is permitted.
Missing/forbidden/unqualified prerequisites: SKIP3/exit3 and skip dependent analysis.
Invalid/numerical/capacity/integrity failures: FAIL2/exit2, no complete result.

Continue with high-impact feasible gaps and remaining primary-use review. Audit
frequent instrument/GUI labels for their actual analysis role; do not equate a
name match with a runnable workflow. MungeSumstats and Azimuth are useful next
candidates, subject to exact source/reference readiness. Use native Java for
practical methods and tested original adapters for substantial upstream software.
Cell Ranger remains user-excluded; MaxQuant/Andromeda/MaxDIA remain skipped/pending.
FINEMAP's separate unanswered terms remain pending. Existing academic runtime
permissions persist; do not ask again for already accepted terms.

Publication targets non-force GitHub `robbyjo/OmicsMatic` main, without a release
or tag. Development literature HTML stays excluded from Pages. Preserve the
unrelated outer checkout. This active checkout contains actual producing paths
and must not be retired. Mandatory cleanup follows validated publication; remove
only verified compiler/source duplicates and keep original scientific evidence,
runtimes, inputs, reports, source snapshots, failures and actual producers.

Feature commit `8571b617ce9d86489e5cb3f7c702f43c4431c85e` is on GitHub main; all66 selected files were read back exactly. Pages succeeded and both development reports remain404. Cleanup removed 48901 verified temporary files (1617485043 logical bytes); observed D: free-space change was 1721204736 bytes. All187 actual producers were rehashed unchanged and saved native verification passed after cleanup. See CLEANUP.json and PUBLICATION.json. The full250-paper goal remains active. The separately checked-out local main worktree and all unrelated checkouts remain untouched.
