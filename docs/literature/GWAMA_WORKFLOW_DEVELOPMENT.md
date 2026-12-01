# GWAMA cohort workflow: work in progress

The native GWAMA mathematical component is qualified separately in
[the mathematics guide](../gwama-native-math.md) and
[its qualification record](gwama-math-validation/QUALIFICATION.json).

The `GwamaWorkflowData`, `GwamaWorkflowInputs`, and `GwamaWorkflowRuntime`
classes and the `org/jlinalg/omics/gwama-workflow` resources are an unfinished
implementation checkpoint. They are package-private support code and have no
public command-line entry point. Do not use this checkpoint for analysis or
count it as a completed cohort workflow or an additional catalog integration.

Still required before workflow qualification:

- Complete result auditing, whole-cohort contribution checks, and orchestration.
- Add failure reporting, saved-result verification, and fresh original replay.
- Compare complete original-program controls and failure cases on Windows and
  Linux, including allele orientation, filters, genomic control, sex strata,
  and literal plain/gzip reader behavior.
- Validate the packaged workflow and record its qualification before admitting
  paper-use reviews to the catalog.

The intended runtime profile is the unmodified original GWAMA 2.2.2 program.
Its stale `2.1` analysis-log label does not establish availability of historical
GWAMA 2.1. No upstream executable or source archive is included in this commit.

Publication checkpoint validation (2026-12-01): the complete main and test Java
source trees compiled with the project's warning-as-error settings, and all 12
existing `GwamaMathTest` regressions passed without skips. The copied preparation
helper is byte-identical to its qualified mathematics counterpart and parses as
Python; the existing mathematics qualification is unchanged. These checks do
not qualify the new cohort support classes or an end-to-end workflow.
