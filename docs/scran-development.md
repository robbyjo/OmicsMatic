# scran integration

The original scran1.34.0 adapter has passed
[scoped complete workflow qualification](literature/scran-workflow-validation/README.md).
It exposes complete `modelGeneVar`/HVG, named-reduction `buildSNNGraph` and
`findMarkers` operations through `org.jlinalg.cli.ScranToolsCli`. Use the
exported [setup instructions](../src/main/resources/org/jlinalg/omics/scran/SETUP.md)
and `request-example.json`. The standalone class entry is available; catalog
dispatch admission and the new three-edition execution qualification remain pending:

```text
java -cp omicsmatic.jar org.jlinalg.cli.ScranToolsCli --export-setup NEW_DIRECTORY
java -cp omicsmatic.jar org.jlinalg.cli.ScranToolsCli --request REQUEST.json --out NEW_DIRECTORY
java -cp omicsmatic.jar org.jlinalg.cli.ScranToolsCli --verify SAVED_BUNDLE --scratch NEW_DIRECTORY
```

The adapter retains the full trusted SCE, raw original results, scientific
arguments and warnings; it never installs during analysis. **SKIP3/exit3** means
a missing, forbidden or unqualified prerequisite: skip dependent analysis and
supply the exact permitted runtime. **FAIL2/exit2** means invalid data, integrity,
capacity, process or numerical failure: inspect the saved diagnostics and
diagnose before a new output. No completed result prefix is admitted. Keep
local WSL disabled. Separate1.28.2,1.30.2 and1.34.0 source profiles are now
supplied on the explicit R4.4.3 dependency environment; the new
[three-edition execution qualification](literature/scran-editions-validation/README.md)
and P082's exact historical design remain pending. No whole-tool or
paper-role credit has yet been added for this adapter. The supplied1.34.0
profile passed14 complete original comparisons, including a100000-cell sparse
assay,11 intended-cause refusals,28 Windows/Linux tests and three Windows saved
verifications. Capacity checks use the stored sparse numeric payload without
discarding implicit-zero rows, cells or features. Wider integration remains
under qualification as indicated by the packaged help.

`org.jlinalg.singlecell.ScranHvgSelection` provides native Java selection of
highly variable genes from a complete, already computed variance table. It
implements the table-selection path of `getTopHVGs` in scran 1.28.2, 1.30.2
and 1.34.0. These releases contain the identical original source member.

```java
import org.jlinalg.singlecell.ScranHvgSelection;
import org.jlinalg.singlecell.ScranHvgSelection.Options;

// Arrays must cover the same complete original table in the same row order.
int[] selected = ScranHvgSelection.indices(biologicalVariance, fdr,
    new Options(null, null, 0.0, 0.05));
String[] genes = ScranHvgSelection.names(originalGeneNames, biologicalVariance,
    fdr, new Options(null, null, 0.0, 0.05));
```

The indices are zero-based Java indices. The default options select strictly
positive variance, without FDR or count filtering. FDR filtering is inclusive.
If `n` or `proportion` is specified, selection uses the larger of `n` and the
proportion times the number of rows **remaining after filtering**, rounded to
the nearest even integer at half-way values. Equal variances retain input
order. A negative requested count retains the original R `head` behavior of
omitting that many entries from the sorted tail.

**Warnings and required actions:** This operation requires variance statistics;
it does not normalize counts, fit `modelGeneVar`, build a neighbour graph or
perform marker testing. In P051, patient-blocked variance modelling must precede
HVG selection. Passing expression values or fitting an unblocked model does not
reproduce that step. The supplied1.34.0 runtime workflows are qualified as
described above; three-edition qualification and paper-role admission remain pending.
No new whole-tool family is credited for this native selection component.

Use `Double.NaN` for R missing numeric entries. The original filters exclude
missing entries when enabled; disabling the variance filter retains missing
variance at the end. Infinities and signed zeros follow the source comparisons.
Names are returned unchanged, including duplicates, empty strings and nulls.
No missing value, probability or identifier is repaired. An aligned-column
length mismatch, unavailable required FDR column, NaN threshold, nonfinite
proportion or nonfinite derived count raises `IllegalArgumentException`;
correct the supplied table or options before using the selection downstream.
Do not interpret a failed computation as a successful empty selection.

The reproducible fixture executes the entire unchanged original function from
each official archive using installed R, with both index and name returns. Its
2,112 complete tables cover 155,520 rows and 26,209 selected rows per release.
It exercises ordinary base `data.frame` operations. This does not establish
installed scran package execution, S4 `DataFrame` methods, the
`SummarizedExperiment` dispatch to `modelGeneVar`, historical author environments,
author inputs or biological validity. See
[the original reference record](literature/scran-hvg-validation/ORIGINAL-REFERENCE.json)
and [the paper-source review](literature/scran-source-audit/README.md).

All eight native tests passed on Windows and Linux. The
[qualification record](literature/scran-hvg-validation/QUALIFICATION.json)
binds the actual original reference and both test receipts to the implemented
source. [Linux run 46567996681](https://github.com/robbyjo/OmicsMatic/actions/runs/46567996681)
completed successfully. An earlier run passed the same Java tests but failed
while recording an omitted workflow file; its separate failed-run record is
retained. The fix changes only which files the workflow checks out.

Run the Java regression suites:

```text
gradlew test --tests org.jlinalg.singlecell.ScranHvgSelectionTest --tests org.jlinalg.singlecell.ScranHvgOriginalTest
```

To regenerate the original reference, provide an existing permitted `Rscript`
and a new absolute output directory:

```text
python -B tools/literature/scran/hvg_reference.py --rscript /absolute/path/to/Rscript --out /absolute/new/reference --allow-download
```

The utility checks complete official source archives before sourcing the
original member. It never installs a package or changes an R namespace. An
unavailable or forbidden prerequisite prints **SKIP3**: skip this reference
analysis and provide the permitted prerequisite. An original execution or
identity failure prints **FAIL2**: inspect the saved failure and raw diagnostics,
then diagnose before a new output. Existing evidence is never overwritten.

Original source: Aaron Lun's GPL-3 scran
[1.28.2](https://bioconductor.org/packages/3.17/bioc/src/contrib/scran_1.28.2.tar.gz),
[1.30.2](https://bioconductor.org/packages/3.18/bioc/src/contrib/scran_1.30.2.tar.gz)
and [1.34.0](https://bioconductor.org/packages/3.20/bioc/src/contrib/scran_1.34.0.tar.gz),
`R/getTopHVGs.R`.
