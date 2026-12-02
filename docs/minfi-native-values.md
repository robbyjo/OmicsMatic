# Native minfi value calculations

`org.jlinalg.omics.methylation.MinfiValues` supplies native Java arithmetic for
already prepared methylated/unmethylated intensities, stored beta/M assays and
detection probabilities from prepared negative-control summaries. It needs no R
runtime at execution time. This is a component of the continuing minfi work;
IDAT reading, Noob, Illumina control normalization, quantile normalization and
functional normalization remain separate required work. The minfi catalog family
remains missing for implementation accounting.

Use the project JAR to run the [Java example](../examples/minfi-values/MinfiValuesExample.java):

```text
java -cp build/cli/omicsmatic-0.4.1.jar examples/minfi-values/MinfiValuesExample.java
```

The example reports beta `0.2`, raw intensity M approximately `-1.5849625`,
beta-derived M approximately `-2`, and the original inverse-logit overflow as
`NaN`. A Java caller can use the library directly:

```java
Value m = Value.of(100), u = Value.of(300);
Value beta = MinfiValues.beta(m, u, BetaOptions.illumina(0));
Value rawM = MinfiValues.methylM(m, u);
```

The default beta helper uses offset zero and clips negative intensities to zero;
the Illumina accessor selects offset 100. The explicit beta threshold lies in
`[0,0.5]`. Raw M uses the unmodified intensity ratio, so beta offsets and clipping
do not change raw M. `copyNumber` supplies the accessor's `log2(Meth+Unmeth)`
quantity; it does not fit a copy-number model. RatioSet accessors preserve the
source's stored-assay precedence, including a present NA assay. `Optional.empty()`
means an absent assay, which is distinct from `Value.missing()`.

`Value` distinguishes literal `NA` and `NaN`, signed zero and both infinities.
Source arithmetic can retain the first missing operand; R's distribution wrapper
instead gives NA precedence over NaN. The inverse logit deliberately preserves
the source's overflowing `2^M/(1+2^M)` calculation. Detection probabilities use
the original upper Normal tail, twice the channel MAD for type I probes and the
sum of channel MADs for type II. Control medians/MADs and the correct probe
addresses/type must already be supplied; Java does not calculate those summaries
or authenticate an array manifest here.

## Evidence and unfinished work

Four complete frozen reference tables contain 3,747 original minfi 1.58.0 cases:
3,456 intensity cases, 15 ratio transforms, 168 stored-assay cases and 108
detection cases. Tests compare 14,298 numeric/marker outputs, including all
negative, zero, nonfinite, missing and overflow cases. Original NaN warnings
remain recorded. The reference generator calls the unchanged original namespace.
Nine selected accessor/helper and detection-method bodies and their formals match the
archived minfi 1.40.0 source exactly. That comparison establishes no whole-package
or normalization compatibility. See the [reference provenance](../src/test/resources/org/jlinalg/omics/minfi-values/SOURCE.json)
and [scoped qualification](literature/minfi-values-validation/QUALIFICATION.json).

**Runtime warning:** minfi 1.40.0 failed to load with both tested modern
GenomeInfoDb installations because they no longer export the required `Seqinfo`
class. No normalization analysis was attempted or admitted. Its dependent
analysis remains skipped until a compatible, separately prepared legacy runtime
is qualified. Do not patch its namespace, replace the reported edition silently
or update shared R libraries. The installed 1.58.0 namespace was explicitly
selected only for these prepared-value reference calculations.

The paper roles remain open: P086 reports minfi 1.40.0 and Noob; P173 describes
distinct 450K control/background and EPIC quantile processing; P185 compares
quantile with functional normalization and selects functional normalization.
P185 literally describes removing probes with detection P below 0.001; retain
that wording and resolve the author recipe before implementing its QC direction.
Do not silently reverse it or substitute an FDR rule. None of these biological
cohorts, normalization fits, author recipes or complete paper uses is reproduced
by this component. Missing prerequisites skip dependent analysis; invalid data,
integrity, capacity or numerical failures admit no complete result.

Mandatory cleanup removed the development JAR, compiler/test outputs, failed
private Windows R installation, download cache and duplicate reference-run
files after qualification publication. The owned SSH stage is also removed.
See [local cleanup/recovery](literature/minfi-values-validation/CLEANUP-20261201.json)
and [remote cleanup](literature/minfi-values-validation/REMOTE-CLEANUP-20261201.json).
Committed source/fixtures, shared R libraries and required existing runtimes remain.
