# Bismark continuation checkpoint

Current status, 2026-11-30: the research goal is active. All current toolbox changes are ready for a checkpoint push; the Bismark upstream adapter and catalog admission remain pending. See [CURRENT-STATUS.json](CURRENT-STATUS.json) for exact scope, source identities and limitations.

The native Java component inspects whole six-column coverage and complete seven-column genome-wide cytosine reports against an indexed reference. It validates coordinates, strand, original context rules, counts, percentages, complete eligible reference populations, zero-coverage rows and parser capacities. Twenty-four targeted tests passed (16 cytosine-report tests and eight paper-criteria tests). Three related production classes were compiled with Java release 17 and warnings as errors under Java 21. The full project suite, packaged CLI and original upstream runtime were not qualified by this checkpoint. Coverage/genome-wide per-site reconciliation is implemented and tested against count redistributions with identical totals; original-source output comparison remains pending.

Complete archive and payload identities match for Bismark 0.16.2, 0.20.0 and 0.20.1, Bowtie2 2.4.1 and 2.3.0, and Bowtie 1.3.1. No runtime was installed or executed at the preceding checkpoint. A manual hosted Linux workflow is now prepared for five original version/engine combinations; no current source-control success is claimed until it completes. The SAMtools 1.9 package profile matches the complete committed Strelka2 package metadata; its original archive was not downloaded again. The resource profiles explicitly remain qualification-pending.

The catalog remains at 250 papers and 198 scoped families (37 native, 161 upstream), with 2,067 reviewed uses and 677 pending uses. This checkpoint adds no tool-family or review credit.

Continue with these tasks:

1. Use SOURCE-INTAKE.json and the original pinned archives retained for the active feature. All 250 primary XML hashes and DOIs were checked during the source intake; four contexts cover three papers. Preserve the existing P061 review and entire observation. The two new P046/P053 use reviews remain pending.
2. Require explicit exact patch profiles. Paper labels Bismark 0.20 and Bowtie2 2.3 are not exact patches. The deposited YAP two-pass template uses Bowtie1 while the Methods name Bowtie2; preserve this discrepancy and require an explicit engine.
3. Implement reference preparation, mapping layouts and strands, original deduplication, declared replicate processing and extraction, then qualify the native cross-report reconciliation against original output. Keep ordinary paired WGBS distinct from YAP separate-read one/two-pass modes. Validate complete original outputs against direct upstream controls before catalog admission. Use authorized Linux execution and keep local WSL disabled.
4. Only after qualification, append the two pending reviews and admit scoped family coverage against the full 198-family predecessor. Continue the high-impact gaps without redefining the full goal.

The authoritative checkout is D:/projects/JLinAlg/build/fu-1. Preserve all seven registered worktrees, the separate local main checkout and unrelated dirty outer checkout. Cell Ranger/ARC remain excluded; MaxQuant/Andromeda/MaxDIA remain skipped/pending; FINEMAP terms remain unresolved. Existing private academic SCENIC+/IMPUTE2 permissions persist. No release or tag is requested.

The separate cleanup receipt confirms intentional retirement of old development builds and generated validation runs. Under the updated user policy, restoring those outputs is not a prerequisite for new implementation. Preserve source, committed fixtures and version pins for fresh validation. Keep actual user study data protected and store reusable large references in verified GCS objects; see ENVIRONMENT-UPDATE.json and AGENTS.md.

STATUS.json, CLEANUP.json, FINAL-READBACK-STATUS.json and earlier warning documents describe the historical paused checkpoint. Their missing-output observations do not establish a current unexplained loss of user study data. They are superseded for current status by CURRENT-STATUS.json and ENVIRONMENT-UPDATE.json. Original historical expected identities were not refreshed, and deleted old captures are not claimed to have been replayed.
