# GWAMA cohort workflow: qualification and remaining paper scope

The native GWAMA mathematical component is qualified separately in
[the mathematics guide](../gwama-native-math.md) and
[its qualification record](gwama-math-validation/QUALIFICATION.json).

The original support-code checkpoint has been extended with `GwamaToolsCli`,
complete input/contribution and numeric auditing, managed original execution,
saved-result verification and fresh original replay. The supported unmodified
2.2.2 cohort profile is now
[qualified](gwama-workflow-validation/QUALIFICATION.json) on Windows and Linux;
all 22 Windows control bundles also passed verification on Linux. See the
[workflow guide](../gwama-workflows.md). The separately validated
[catalog admission](../gwama-catalog.md) adds one upstream family and three
source-reviewed uses; the native helpers earn no additional family credit.

Still required before broader paper-reproduction claims:

- Resolve an authentic historical 2.1 runtime for P128; the stale 2.1 log label
  in 2.2.2 is insufficient. Requests for historical 2.1 remain SKIP3.
- Declare the actual author cohort, commands and external preparation or
  postprocessing steps. P074's LDSC/MAF/sensitivity rules and P105's separate
  METAL and replication steps are not inferred by the GWAMA cohort interface.

Catalog review preserves all three reported editions, including P128's unresolved
2.1 requirement, and every preceding review and unrelated provider/use. The
workflow qualification record itself retains zero catalog credit for that
earlier qualification phase; credit is assigned by the separate catalog proof.

The intended runtime profile is the unmodified original GWAMA 2.2.2 program.
Its stale `2.1` analysis-log label does not establish availability of historical
GWAMA 2.1. No upstream executable or source archive is included in this commit.

Initial publication checkpoint validation (2026-12-01): the complete main and test Java
source trees compiled with the project's warning-as-error settings, and all 12
existing `GwamaMathTest` regressions passed without skips. The copied preparation
helper is byte-identical to its qualified mathematics counterpart and parses as
Python; the existing mathematics qualification is unchanged. These checks do
not qualify an end-to-end workflow. Subsequent workflow qualification covers
22 original-program controls (8,836 input rows), 12,685 numeric comparisons and
28 failure/skip checks through the packaged JAR on each native platform, plus
all 22 Windows bundles verified on Linux. All 19 frozen mathematical/shared
source identities and the prior native mathematical qualification are unchanged.
