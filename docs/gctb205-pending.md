# GCTB: source audit and provider preparation

**The native sparse-sample component is implemented; complete original model workflows remain pending.** This checkpoint adds no family, source-review or observation credit. The authoritative catalog remains209 scoped families (38native,171upstream),2100 reviewed uses/651 pending,228 missing labels. The full250-paper implementation goal remains active.

The [full frozen-source census](literature/gctb205-source-audit/SOURCE-REVIEW.json) checks every saved XML hash and DOI, including text outside the selected methods paragraphs and URL attributes. It distinguishes:

| Paper | Reported operation | Version and remaining scope |
|---|---|---|
| P140 | SBayesR estimates educational-field SNP effects for Lifelines PGIs. | GCTB v2.05beta_Linux is explicitly reported; the extractor's original near-name version remains null. Exact UKB LD release, command and MCMC options remain unreported. Parental PGI/snipar adjustment is separate. |
| P141 | SBayesRC supplies common-variant weights, alongside PRS-CS, for combination with rare-variant scores. | Code availability links GCTB without an edition. Exact annotations, LD, command and release remain unreported. RareEffect/SAIGE-GENE+ gene selection, rare-variant estimation, burden comparisons and prediction modeling remain separate. |
| P240 | SBayesR generates an MDD score from meta-analysis statistics. | Provider edition, LD release and command are unreported. Four other scores use PGS Catalog weights; PC residualization, Z scoring and phenome scans are separate. |
| P105 | SBayesS estimates heritability, polygenicity and the MAF–effect-size relationship for PUD. | GCTB v2.0 is reported. This is a separate missed named model/use, retained as an unadmitted recovery candidate. It is not an existing SBayesR scoring membership. |

No raw paper text or new primary reviews are published by this census. Three existing membership review candidates and the separate SBayesS recovery remain unadmitted. Do not collapse R, RC and S into interchangeable operations or infer author versions from a new provider choice.

The original [GCTB download page](https://gctbhub.cloud.edu.au/software/gctb/) supplies both the2.05beta source and Linux binary. The selected source archive has an MIT license; its complete archive and33 selected source-member identities are in [SOURCE-LOCK.json](../tools/literature/gctb205/SOURCE-LOCK.json). A separately prepared unmodified private provider is available at `/home/joehanesr/.cache/omicsmatic/gctb205-20261202` on the authorized Pageant SSH host. It needs no container or WSL. Shared libraries and system settings were not modified; no omics reference or scientific model analysis was run. See [actual provider probe and setup-cache cleanup](literature/gctb205-source-audit/PROVIDER-PREPARATION.json). Source and binary release names/hashes do not independently establish source-to-binary equivalence or execution authenticity.

**Observed error requiring an adapter gate:** the original binary rejects `--help`, writes `Error: invalid option`, and nevertheless returns exit0 with its normal `Analysis finished` footer. Neither exit0 nor that footer admits success. Preserve the original diagnostics and require complete scientifically valid outputs. A future adapter must map invalid/source/process/numerical/capacity failures to **FAIL2/exit2**, with no admitted prefix. Missing or forbidden exact prerequisites require **SKIP3/exit3**: skip the dependent analysis and complete separate permitted setup. Preserve original filtering, allele decisions, warnings and nonfinite values; never repair identifiers, substitute methods or truncate cohorts to pass.

The [native sparse MCMC reader](gctb205-native-samples.md) is implemented and
[qualified as a component](literature/gctb205-source-audit/NATIVE-SAMPLES-QUALIFICATION.json):
170 unchanged-source C++ cases,57570 sample cells,22138 sparse records and11925
statistics; all three selected JUnit tests pass. The documented example runs
against the actual packaged JAR. Three dense negative-zero signs cannot be
recovered from sparse omission, and NaN payload bits are outside the contract.
The format cannot prove chain completion or detect deletion of whole zero-like
record tails; complete parameter traces/external captured integrity remain
necessary. RC can use a separate original PIP parameter rather than empirical
nonzero frequency. This helper adds no native/upstream family credit.

All eight complete immutable tutorial inputs are now create-only mirrored in GCS,
with exact generations and full SHA256/MD5/CRC32C readback:
[lock](literature/gctb205-source-audit/TUTORIAL-REFERENCE-LOCK.json) and
[receipt](literature/gctb205-source-audit/TUTORIAL-REFERENCE-GCS.json).
The original dataset has378 individuals and15938 SNPs; every original file/row
is retained. No MAF filtering, simulation, LD calculation or model fitting has
run. Local active references are in the provider's `tutorial-reference-v1/files`.
Original tutorial preparation later applies its explicit MAF>=0.01 step; do not
silently downsample or alter it. BEDMatrix is absent on this host; any required
control-only R setup must use a new private library and preserve all shared/bound
providers. It is not a GCTB analysis runtime requirement.

Next: implement the standalone Java workflow and complete model-specific output
audits. The2.05beta source defines five mixture components; do not substitute
current website-example defaults. Its original internal robust-model restart
and eigen-threshold tuning must remain explicit source behavior if executed,
with complete errors/warnings and source changes preserved. Qualify complete
original R and RC controls, source filtering/population closure, separate PIP
semantics, refusal contracts, producing-JAR portable verification and fresh
original replay. SBayesS recovery/reported2.0 needs its own explicit compatibility
scope. Original raw near-name versions remain unchanged.

Current private development workspace: `D:/projects/JLinAlg/build/fu-1/build/tool-audit-974`. Its small source archive and one current compiler/JAR workspace are needed for the active full-workflow implementation. Native component cleanup is complete: two Linux C++ work directories and eight Windows diagnostic/probe/report targets were removed after publication,1463552 logical bytes with2715648 measured free-space gain. No process was stopped. One current compiler/JAR workspace, exact committed fixtures, active references, required providers and small unique helpers remain for the ongoing full workflow. No original Bayesian model analysis has run. Verified remote ZIP download caches were removed after checking the installed executable; their source/binary identities and original MIT notice remain. Preserve unrelated worktrees,45 outer tracked edits, four older protected files, required runtimes and original study inputs. Finish per-feature cleanup after validation and publication. Do not re-enable local WSL. The nf-core container runtime is separately skipped on the current host because user-namespace mapping is forbidden; use an allowed environment for those analyses.

[Linux native-component cleanup](literature/gctb205-source-audit/NATIVE-LINUX-CLEANUP.json) and [Windows native-component cleanup](literature/gctb205-source-audit/NATIVE-WINDOWS-CLEANUP.json) record exact targets, preservation and recovery. These receipts do not mark the entire GCTB feature or goal complete.
