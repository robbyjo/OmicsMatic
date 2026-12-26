# Perseus statistics on measured protein groups

For ranked enrichment, [test a local GMT collection in Java or WebGestaltR](perseus/webgestalt.md). Resolve the protein-to-gene mapping first.

For small designs, [compare all balanced permutations with seeded shuffles](perseus/balanced.md) using `--permutations all`. Review the seed rules before running.

The native Java command compares numerical tables. It requires no Perseus or MaxQuant installation. The input should already contain measured values for the selected groups. Spectrum searches, protein identification and the original vendor programs are outside this command.

**Check the scale and the comparison before running.** A missing file produces **SKIP3**. Restore it or leave that analysis skipped. For **FAIL2**, correct the named measurement, column, group or option. Check `analysis-status.json` and `WARNINGS.md` and use a fresh output directory on retry. Review warnings on success, including the number of missing or excluded observations.

## Inputs and commands

Use UTF-8 tab-separated files, optionally gzipped. A matrix has a unique `protein_id` per row and one column per sample. A design has headers `sample` and `group`. Each design sample must occur once and match a matrix column exactly. Only listed columns participate. Each group needs at least two samples. Use blank or `NA` for missing data. A numerical zero on a supplied log scale is observed.

For a small example save this design as `design.tsv` and the following matrix as `matrix.tsv`.

```tsv
sample	group
A1	A
A2	A
A3	A
B1	B
B2	B
B3	B
```

```tsv
protein_id	A1	A2	A3	B1	B2	B3
row1	1	2	3	4	5	6
row2	5	7	4	6	5	4
row3	8	9	6	8	7	3
```

```sh
java -jar omicsmatic.jar perseus ttest --input matrix.tsv --design design.tsv --seed 7 --s0 0.1 --out comparison
java -jar omicsmatic.jar perseus anova --input matrix.tsv --design design.tsv --seed 0 --out omnibus
```

The first t test has difference −3, ordinary t = −3.674235, two-sided P = 0.021312 and modified t = −3.273335. The two-group direction follows first appearance in the design. Supply `--first A --second B` to choose a contrast after preprocessing a larger design. ANOVA uses every design group. The tests use the supplied scale by default. For positive intensities, `--transform log2-median` takes log2 and subtracts each column median after complete-row filtering. Inspect `medians.tsv`.

Every mode writes `results.tsv`, `excluded.tsv`, input digests and settings in `manifest.yaml`, and a status file. Outside `dia`, a missing design value excludes that row across the entire panel. No testable rows produce an explicit warning and a header-only results table. Zero within-group variance gives statistic zero and P = 1. No biological or clinical interpretation is inferred.

## Four reported uses

### P230 · Two-sample comparisons

[Read P230 directly from mmc2.xlsx](ibaq-sensitivity.md) using `protein-groups p230`. For independent tables use `protein-groups ibaq --reference GROUP` to compare pooled and Welch tests before and after MinDet.

[The AJHG study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/#sec2.13) reports Perseus 2.0.11. Use [protein-groups ibaq](protein-groups.md) to log2 transform, filter for at least two-thirds observed in each condition and apply MinDet first. Its output starts with `protein_id`. Use the same design again.

```sh
java -jar omicsmatic.jar protein-groups ibaq --input ibaq.tsv --design samples.tsv --out prepared
java -jar omicsmatic.jar perseus ibaq --input prepared/matrix.tsv --design samples.tsv --reference WT --variance pooled --out pooled
java -jar omicsmatic.jar perseus ibaq --input prepared/matrix.tsv --design samples.tsv --reference WT --variance welch --out sensitivity
```

Each non-reference group is compared with WT. The difference is the group mean minus the reference mean on the log2 scale. A row passes when the absolute difference is at least log2(1.5) and the unadjusted two-sided P is strictly below 0.05. The paper specifies the two cutoffs and leaves variance, sidedness and direction unspecified. The default uses pooled variance. Welch is a sensitivity check. Review multiple testing before interpreting these results.

[Published Table S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339613.1/mmc2.xlsx) is on the sheet named Table S3. The reconstruction retained 168 of 472 groups, filled 95 cells, and evaluated 672 contrasts. Pooled and Welch tests passed 136 and 106 contrasts respectively, differing on 30. Both sets of statistics and decisions agreed with SciPy. This comparison checks the stated numerical choices.

### P020 · Shifted normal imputation

[The Nature study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/#Sec17) reports Perseus 1.6.15.0. Use a nonnegative, unlogged intensity matrix. Blank, `NA` and zero are missing. A row must be complete in at least one design group. For each retained sample column the observed log2 values give a mean and sample SD. Missing values receive normal draws with center mean − 2.4 SD and scale 0.3 SD, in column order. A column needing replacement with fewer than two observations or zero variance stops the analysis. Review `matrix.tsv`, `imputed.tsv` and `parameters.tsv`.

```sh
java -jar omicsmatic.jar perseus dia --input intensities.tsv --design groups.tsv --first TMX --second CTR --seed 7 --permutations 250 --out dia-test
```

The [PRIDE table](https://ftp.ebi.ac.uk/pride/data/archive/2025/10/PXD049477/540_proteome_report_pg_matrix.tsv) has 11 of the 12 samples in the [sample key](https://ftp.ebi.ac.uk/pride/data/archive/2025/10/PXD049477/sample_info.gif). **Run 33 is absent.** The comparison used only listed runs 19–21, 22–24, 25–27 and 30–31, with 3, 3, 3 and 2 columns. The full design retained 7,025 of 7,118 rows with 978 replacements. The selected TMX minus CTR comparison with S0 = 0.1 had zero passing rows. This is a reproducible numerical check with a specified seed and comparison. The historical random stream and complete analysis settings are unknown.

Use [DIA ranking and repeated imputation](perseus/dia-ranks.md) to rank all retained groups by the signed log2 difference times P and check sensitivity across seeds. Run 33 in the phosphoproteomics file list cannot fill the proteome gap.

### P144 · Permutation t tests and one-way ANOVA

The [P144 profile comparison](tmt-effects.md) repeats these tests on four reconstructed exports, measures changes on a fixed set of protein groups and investigates the BCAT2 discrepancy in Figure 3r.

[The Nature Genetics study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/#Sec30) reports Perseus 1.6.15.0 and a 5% FDR. [protein-groups tmt](protein-groups.md) implements its flag, peptide-count and within-group completeness rules. The figure check additionally requires complete data across ten channels before centering. This stricter check and the centering convention are reconstruction choices.

The [published archive](https://ftp.ebi.ac.uk/pride/data/archive/2025/09/PXD057390/MQ_txt.zip) contains 9,280 groups. Flag and unique-peptide filters leave 8,815. A complete ten-channel panel leaves 8,558. The [TMT key](https://ftp.ebi.ac.uk/pride/data/archive/2025/09/PXD057390/TMT-composition.rtf) identifies the pool as channel 1. The analysis design uses channels 3/5/7, 2/4/6 and 8/9/10 in that order. Use those nine column names with groups `group33`, `control` and `group10`.

```sh
java -jar omicsmatic.jar perseus ttest --input prepared/matrix.tsv --design comparison.tsv --transform log2-median --first group33 --second control --seed 7 --out two
java -jar omicsmatic.jar perseus anova --input prepared/matrix.tsv --design comparison.tsv --transform log2-median --seed 0 --out three
```

The checks selected 55 and 120 rows respectively. Among 8,558 [Figure 3r](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/41588_2025_2374_MOESM4_ESM.xlsx) data rows, 8,223 names matched uniquely in both tables. We omitted 335 unmatched or ambiguous rows from the figure comparison. Without centering, the median published minus calculated difference was 0.04376134. With column median centering, the largest absolute log2 difference error was 0.00000236. **One plotted −log10(P) value exceeded the half-unit rounding tolerance** of 0.005. The largest discrepancy was 0.00501742. These data do not establish the authors’ exact normalization or permutation settings.

### P155 · Unspecified statistical analysis

[The article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695649/#Sec18) explicitly names Perseus after Proteome Discoverer. It leaves the Perseus version and test unspecified. The catalog retains the use with a blank version. No P155 test is inferred.

## Statistical conventions

The implementation follows the published numerical behavior of the [two-sample test](https://github.com/JurgenCox/mqtools7/blob/3c6b850180b71611bc3bde818e4f287080fe640a/MqUtil/Num/Test/Univariate/TwoSample/TwoSampleTTest.cs), [ANOVA](https://github.com/JurgenCox/mqtools7/blob/3c6b850180b71611bc3bde818e4f287080fe640a/MqUtil/Num/Test/Univariate/NSample/OneWayAnovaTest.cs) and [column imputation](https://github.com/JurgenCox/mqtools7/blob/3c6b850180b71611bc3bde818e4f287080fe640a/PerseusPluginLib/Impute/ReplaceMissingFromGaussian.cs). This is an independent Java implementation. Exact historical software equivalence is unverified.

- Ordinary statistics and P values are separate from those with S0. Two-sample tests add S0 to the pooled standard error for the modified statistic. ANOVA uses the group-size adjustment from the cited formula. S0 defaults to zero for `ttest` and `anova` and is fixed at 0.1 for `dia`.
- Use a signed 32-bit seed. The Java subtractive generator matches the tested seeded .NET draws. Gaussian draws and two-group shuffles start separate streams. Each ANOVA permutation uses seed plus its zero-based index. As in [balanced shuffling](https://github.com/JurgenCox/mqtools7/blob/3c6b850180b71611bc3bde818e4f287080fe640a/MqUtil/Num/Test/PermBasedFdrUtil.cs), shuffle within groups and shuffle group order before round-robin allocation to the original sizes.
- The default is 250 permutations. Choose 1–100,000, with at most 100 million permuted rows. Each shuffle is shared across rows. At each observed modified P threshold, divide the count of permuted tails at or below it by the number of permutations times the observed count at or below it. Cap the estimate at 1. `q` gives this unsmoothed estimate. `pass` follows the largest threshold with estimate ≤ 0.05, so some passing rows may have estimates above 0.05. Equal tails enter together. Ties, numerical precision and incomplete groups can differ from [the reference implementation](https://github.com/JurgenCox/mqtools7/blob/3c6b850180b71611bc3bde818e4f287080fe640a/PerseusPluginLib/Utils/TwoSampleTestUtil.cs).

## Independent verification

[verify.py](perseus/verify.py) uses [PowerShell](perseus/draws.ps1) for independent .NET draws, SciPy for test statistics and R for the existing MinDet check. Run it with Python 3.14, NumPy 2.5.5, SciPy 1.18.1, openpyxl 3.1.5, PowerShell 7 and R 4.6.1. Prepare `p230.xlsx` and `impMinDet.R` as described in the [matrix verifier](protein-groups.md). The other sources are retrieved from the public links above or read from the same source directory as `p020.tsv`, `key.gif`, `p144.tsv` (extracted proteinGroups.txt), `TMT.rtf` and `p144.xlsx`. All input hashes are checked. If downloads are unavailable, supply the named files or skip verification.

```sh
python docs/literature/perseus/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --source /path/to/sources --out verification.json
```

Across the three permutation comparisons, all 24,141 decisions matched independent calculations. The comparison also checks both P230 variance models. No raw data or vendor runtime is required.
