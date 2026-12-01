# Native GWAMA compatibility calculations

`org.jlinalg.meta.GwamaMath` supplies native Java fixed-effect and
DerSimonian–Laird calculations for a complete set of **already aligned** study
effects. It also supplies the explicitly reported P074 LDSC-intercept SE
inflation, MAF-by-study-count filter and heterogeneity-sensitivity boundary.
This mathematical component is separate from the pending complete GWAMA
file/allele/cohort workflow. The catalog remains at 205 scoped families, with
GWAMA still listed as method-overlap and no extra family/review credit.

The [Windows/Linux qualification](literature/gwama-math-validation/QUALIFICATION.json)
records all 12 tests and 31,830 packaged-API value comparisons on each platform,
using freshly compiled original source. See the
[remaining workflow work](literature/gwama-math-validation/NEXT-STEPS.md) and
[required private runtime](literature/gwama-math-validation/LOCAL-RUNTIME.json).

```java
import org.jlinalg.meta.GwamaMath;

double[] beta = {0.2, -0.1, 0.7};
double[] se = {0.1, 0.2, 0.3};
var fit = GwamaMath.fit(beta, se, GwamaMath.Model.DERSIMONIAN_LAIRD);
double corrected = GwamaMath.inflateStandardError(0.1, 1.21);
boolean retain = GwamaMath.retainP074(0.001, 2);
```

Build the current project with `executableJar`, then put that JAR on the Java
classpath. The native API requires Java17+ and the packaged numerical dependency;
it performs no download, installation or external process execution. The
optional fourth `fit` argument is an explicitly supplied **output** lambda:
values above1 change the association p value only, preserving beta, SE, z and
intervals. This is separate from study-level SE inflation, and does not estimate
genomic-control lambdas.

The source-qualified target is the original GWAMA2.2.2 archive distributed by
the [University of Tartu](https://genomics.ut.ee/en/tools), SHA256
`f0e1f9d4bb739aa344ee7215c76d79ea22302bc18f7f318598ca95486f89ae8a`.
All33 root source files are retained unchanged for original validation. The
original version command reports2.2.2; its analysis log contains a stale2.1
label, and its unused Makefile VERSION value is2.7. These labels are preserved
separately. None establishes an authentic historical2.1 release.

The compatibility API intentionally preserves the original association-p
polynomial approximation and its fixed1.96 intervals. It does not replace the
project's general meta-analysis/normal-tail routines. For binary input,
`logOddsStandardError` uses only OR and the lower95% limit, as the original
does; it does not average lower/upper limits. Heterogeneity is calculated from
the fixed fit even when pooled estimates use random effects. Finite negative
roundoff Q is retained.

**Warnings and required actions:** Supply every intended contributing study,
with effect alleles already aligned and the model chosen explicitly. The API
does not infer study membership, repair alleles, remove missing/nonfinite
studies, detect sample overlap or supply whole-batch admission. Invalid values
raise `IllegalArgumentException`; arithmetic overflow/underflow raises
`ArithmeticException` without returning that fit. Diagnose the named cause;
do not retain an earlier study prefix or quietly substitute the general model.
When integrating a batch, finish validation before publishing its results.

Original single-study I2 can be NaN. Approximate association-p underflow is
reported as zero with an infinite negative logarithm and `pValueUnderflow=true`.
OR-display transforms can overflow for otherwise valid quantitative effects;
check `oddsRatioOverflow`. Keep these states explicit. Do not replace them with
zero heterogeneity, repaired probabilities or an invented finite score.

The complete GWAMA execution adapter remains pending: source-compatible
file parsing, allele/strand/indel harmonization, original cohort-error ledgers,
input/output genomic-control estimation, sex models, capacity/process guards,
saved verification and fresh original replay need their own contracts. Skip
dependent tool-level assessments until their exact supported prerequisites and
workflow are available. Missing/forbidden prerequisites should yield SKIP3;
data/integrity/capacity/process/numerical failures should yield FAIL2 with no
completed batch. No complete author recipe or biological result is claimed.

| Paper | Source role and remaining requirements |
| --- | --- |
| P074, [Nature Genetics](https://doi.org/10.1038/s41588-025-02417-6) | GWAMA2.2.2 fixed-effect inverse-variance meta-analysis after study-specific LDSC SE inflation, with random-effect sensitivity for heterogeneous leads. The API preserves the MAF0.001 boundary, distinct study-count filters and strict0.05/261 sensitivity boundary. Input QC, strata, aggregate MAF construction and lead selection remain caller-defined. |
| P105, [Nature Genetics](https://doi.org/10.1038/s41588-023-01569-7) | GWAMA random effects evaluate heterogeneity; METAL supplies separately described fixed-effect combination. Edition, exact estimator and commands are unreported. The current selected DL operation does not establish those historical choices or the directional replication procedure. |
| P128, [Nature Genetics](https://doi.org/10.1038/s41588-026-02722-8) | GWAMA2.1 combines Japanese/Korean summaries, EADB/FinnGen European summaries for PRS-CSx, and summaries for a meta-analysis PRS strategy. Its exact historical runtime, models, commands and allele policies remain unresolved. Do not substitute the stale2.1 log label from current source. PRS construction, scaling, APOE exclusion and score summation remain separate. |

The [complete source census](literature/gwama-source-audit/SOURCE-REVIEW.json)
replays all250 frozen XMLs, accounting for three papers, seven paragraphs,
three other text contexts and three attributes. Its three review candidates
have not yet been appended to the catalog ledger.

Validation uses ten complete synthetic cases, including both fixed/random
1025-variant cohorts, binary conversion, single-study states and explicit
output-lambda controls. The original CLI tables and unmodified public marker
functions are captured separately. Every one of the2122 variant analyses and
16028 contributing study rows is retained;31830 native values are compared,
including exact nonfinite classifications and zero-p states. The compiled
classes are checked against the packaged JAR, and a separate consumer loads
that actual JAR. These are software controls, not biological replication.

Recreate references with `tools/literature/gwama/prepare_reference_runtime.py`
and `generate_reference.py` in new private prefixes. Preparation is explicit:
Windows can opt into the pinned private w64devkit2.11.0 compiler; Linux uses
permitted GNU compilers. The zlib1.3.1 archive is pinned separately. No local
WSL is created or enabled. Preparation errors prominently distinguish missing
or forbidden prerequisites (SKIP3) from integrity/build failures (FAIL2), name
the required remedy and leave dependent analysis unstarted.

The original command help identifies GWAMA as BSD3-Clause and credits Reedik
Magi and Andrew P Morris. Original mathematical helper files retain their
own contributor notices. No upstream C++ source, executable or private runtime
is distributed in this integration's CI artifacts. All original source files
remain unchanged; the small C++ validation consumer links their public API.
The new Java code follows the project GPL-3.0-or-later license.
