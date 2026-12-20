# Recheck Seurat marker probabilities in Java

**Check the number of rows tested.** The `markers` workflow now recalculates marker probabilities during analysis and verification. It checks every raw row from a successful Wilcoxon comparison that used all cells in both groups. The summary printed by VERIFY includes `native_wilcoxon_rows=N`. A zero means no rows received this numerical check.

## Verify a saved analysis

Use a trusted capture directory containing the input matrices, request, original worker output and checksums. Run the following command from outside that directory. It needs Java and the OmicsMatic JAR. It never invokes R.

```sh
java -jar omicsmatic-0.4.1.jar signac-tools --workflow markers --request analysis/verify-request.json
```

**FAIL2** means the result could not be verified. Preserve the capture. Check the named contrast, feature, test layer, group assignments and R profile before repeating a fit in a new directory. In a message such as `pair f19`, `f19` is the nineteenth feature in the original input order. Capture checksums establish internal consistency only.

**SKIP3** applies to a new fit if required software is missing. Install the exact permitted R environment privately or skip the fit. See [typed requests and examples](../../examples/seurat-differential/README.md) and the [original runtime profile](SEURAT_DIFFERENTIAL_DEVELOPMENT.md). Keep Presto and limma absent for this profile. A different backend can give different probabilities.

### What the count means

* Both PAIR and ALL compare independent groups of cells. PAIR designates a contrast. It does not denote matched observations.
* The calculation uses `test_slot`, which may differ from the layer for fold changes. Implicit sparse entries are zeros. Java checks raw probabilities before the ALL return threshold and checks Bonferroni adjustments against the full assay size.
* Inspect `diagnostics.json` for `native_wilcoxon_rows`, `raw_group_rows_checked` and failed groups in new captures. A complete numerical replay requires at least one checked row and coverage of all raw rows. Check `complete_comparison_set` separately. A failed group has no admitted marker rows.
* Logistic regression and groups actually subsampled receive structural checks only. A cap equal to or above both group sizes leaves the full comparison eligible. Earlier sealed captures keep their historical warnings and flags. Use the current command's printed count when rechecking them.
* Matching probabilities cannot authenticate software execution, recover missing comparisons or establish donor-level replication. Preserve source warnings. Cell-level tests alone do not establish independent biological replication.

## Statistical profile

[Seurat 5.6.0](../../src/main/resources/org/jlinalg/omics/seurat-differential-reference/differential_expression.R) uses the base R test in this configuration. [Java implementation](../../src/main/java/org/jlinalg/sequence/SeuratWilcoxon.java) exposes `SeuratWilcoxon.test(x, y)` for two nonempty finite arrays. The result provides first-group U, the two-sided probability and indicators for exact testing and ties. No reordering of the input arrays or rounding of measurements occurs.

The target is [R 4.6.1's rank-sum test](https://github.com/wch/r-source/blob/R-4-6-branch/src/library/stats/R/wilcox.test.R). When both groups have fewer than 50 observations, Java counts allocations of the first group across doubled midranks, including ties. It takes twice the smaller inclusive tail, capped at one. The tied distribution follows the sequential weight normalization in [R's permutation routine](https://github.com/wch/r-source/blob/R-4-6-branch/src/library/stats/src/permdist.c). Larger comparisons use the tie-adjusted normal variance and a half-unit continuity correction toward the mean.

**Small tails need care.** The tied exact and normal paths retain this R profile's upper-tail subtraction. Reversing the groups can change the last digits or produce a rounded zero. All-equal groups give an exact value of one or an undefined normal test. Invalid probabilities fail verification. The comparison requires the same zero and undefined kinds and allows relative error up to `1e-9` on nonzero probabilities. Do not replace an undefined result with a zero.

## Evidence and reproducibility

The current catalog mentions Seurat in 46 papers. Eight Seurat use summaries explicitly mention Wilcoxon tests. They include [P018](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823447/), [P087](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649586/), [P094](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649600/), [P160](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597827/), [P167](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597830/), [P192](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568758/), [R021](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) and [R045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/). See [the catalog](catalog-20261220/tool-uses.tsv) for each operation and reported version. These articles motivate the check. The controls test a specific current statistical profile with synthetic observations. They do not reproduce historical study fits.

The [regression runner](seurat-wilcoxon/verify.py) uses the original [archive](seurat-differential-development/controls.zip), Python's standard library and the packaged command. From the repository root, choose a new JSON output file.

```sh
python docs/literature/seurat-wilcoxon/verify.py --java java --jar build/cli/omicsmatic-0.4.1.jar --out marker-checks.json
```

The runner independently checks 840 raw probabilities and their adjustments across eight original synthetic captures. These include TF-IDF, supplied data, counts, scale-based summaries, selected features and one-versus-rest contrasts. Two more captures check the structural-only scope. A deliberately altered control halves the probability for feature 19 and updates the associated output files and checksums. The current command must refuse it even though the historical verifier accepted it. The runner checks the archived files byte for byte after each command.
