# GWAMA cohort workflow: work in progress

The native GWAMA mathematical component is qualified separately in
[the mathematics guide](../gwama-native-math.md) and
[its qualification record](gwama-math-validation/QUALIFICATION.json).

The original support-code checkpoint has been extended with `GwamaToolsCli`,
complete input/contribution and numeric auditing, managed original execution,
saved-result verification and fresh original replay. See the
[workflow guide](../gwama-workflows.md). Qualification remains pending; do not
count it as a completed cohort workflow or an additional catalog integration.

Still required before workflow qualification:

- Finish and retain validation of the complete original-program controls and
  failure cases on both Windows and Linux, including allele orientation,
  filters, genomic control, sex strata, and literal plain/gzip reader behavior.
- Verify a Windows saved capsule on Linux with its identical producing JAR.
- Record the complete workflow qualification before admitting paper-use reviews
  to the catalog. P128's historical version 2.1 remains unresolved.

The intended runtime profile is the unmodified original GWAMA 2.2.2 program.
Its stale `2.1` analysis-log label does not establish availability of historical
GWAMA 2.1. No upstream executable or source archive is included in this commit.

Initial publication checkpoint validation (2026-12-01): the complete main and test Java
source trees compiled with the project's warning-as-error settings, and all 12
existing `GwamaMathTest` regressions passed without skips. The copied preparation
helper is byte-identical to its qualified mathematics counterpart and parses as
Python; the existing mathematics qualification is unchanged. These checks do
not qualify an end-to-end workflow. Subsequent validation is in progress using
22 complete original-program controls and explicit failure-admission checks;
the native mathematical qualification is unchanged.
