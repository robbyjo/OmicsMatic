# Mean-rank gene-set tests with limma

Use `limma-tools gene-set` to test whether a predefined set of genes has unusually high or low scores relative to the remaining genes in a declared universe. The native Java implementation reads prepared statistics. It needs no local R installation. See [other limma workflows](LIMMA_WORKFLOWS.md) for original model fitting and CAMERA.

## Inputs and commands

Prepare two UTF-8 tab-separated tables. The first starts with `feature_id`, followed by one or more uniquely named columns of finite statistics. The second has exactly `set_id` and `feature_id`. The single-column headers from the existing CAMERA workflow also work. Features are matched literally. The name `NA` is an identifier. A missing numeric score is an error.

Keep the **entire comparison universe** in the statistics table. Provide at least two distinct features. Use one row per member per set, with no duplicate pairs. Overlap between sets is allowed. Resolve unmatched identifiers explicitly and record exclusions. The command performs no synonym replacement, imputation or implicit removal of nonmembers.

The following examples use the same signed input tables. Replace paths and choose a fresh destination each time.

```sh
java -jar omicsmatic.jar limma-tools gene-set --statistics statistics.tsv --gene-sets gene-sets.tsv --family set --out rank
java -jar omicsmatic.jar limma-tools gene-set --statistics statistics.tsv --gene-sets gene-sets.tsv --type t --alternative down --method simulation --nsim 149 --seed 73 --family all --out draws
java -jar omicsmatic.jar limma-tools gene-set --statistics statistics.tsv --gene-sets gene-sets.tsv --type t --alternative up --method correlated --correlation 0.2 --df 7 --family set --out corr
```

The low draw count in this example makes a quick verification run. Increase it for inference.

## Test choices

* **rank** is the default. It implements [geneSetTest and wilcoxGST](https://github.com/bioc/limma/blob/ff03542231827f39ebde6464cdbba0110e24364e/R/geneset-wilcox.R) with ascending midranks, tie-adjusted variance and continuity-corrected normal tails. The same approximation applies to small sets. Assess the independence assumption before using this test.
* **simulation** implements `geneSetTest(ranks.only=FALSE)`. Specify an R-compatible integer `--seed`. The default is 9,999 sampled sets of the same size drawn without replacement within each replicate. The P value adds one to both the tail count and the draw count. Each command seeds the Mersenne Twister once and uses R's rejection sampler. Reordering columns or sets changes the random stream. Near-equal means may compare differently across platforms with extended precision.
* **correlated** uses the separate [rankSumTestWithCorrelation helper](https://github.com/bioc/limma/blob/ff03542231827f39ebde6464cdbba0110e24364e/R/rankSumTestWithCorrelation.R) after the chosen transformation. Supply an assumed common within-set correlation in [−1, 1] and positive degrees of freedom or `Inf`. Check compatibility with each set and the design. This option does not estimate correlations or fit a linear model.

The default `--type auto` classifies same-sign columns, including zeros, as F-like. These require `--alternative mixed`. Choose `--type t` explicitly for directional testing of signed statistics even when all observed signs agree.

| Alternative | Rank branch | Simulation branch |
| --- | --- | --- |
| mixed (default) | Higher absolute scores | Larger mean of absolute scores |
| up or greater | Higher scores | Larger mean |
| down or less | Higher ranks after negation | Larger mean after negation |
| either or two.sided | Twice the smaller directional tail | Larger absolute mean |

Use `--family set` for Benjamini–Hochberg adjustment across columns within each set. Choose `column` to adjust across sets for each score, or `all` for one family. The default `none` leaves BH unavailable. Decide which hypotheses form a family before analysis.

## Reading results

`results.tsv` follows input column order, then the first appearance of each set. It records the effective type and alternative, selected and remaining gene counts, mean rank, U, variance, both tails, raw P, natural log P, BH and status. U and the tails use transformed scores, so the greater tail after negation serves the down test. Simulation leaves rank diagnostics unavailable. Review the input hashes and settings in the session manifest.

**Inspect WARNINGS.md before interpreting results.** The source can return a doubled tail above 1 for centered ranks. `P_ABOVE_ONE` preserves that value. The separate BH column follows R's p.adjust on the submitted finite values. A constant statistic, empty complement or nonpositive variance produces a flagged result. Check the universe and assumptions. Exclude unreportable results from scientific conclusions. For `UNDERFLOW` inspect `log_p` instead of treating a rounded zero as evidence of an exact zero probability.

**SKIP3** indicates unavailable input. Restore the file or skip the operation. **FAIL2** requires correcting the named input, identifiers or options. Retry in a fresh folder. Neither exit publishes a partial result.

## R015 study check

The [Nature Genetics article](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364706/) reports limma 3.46 and ten cell types. [Supplementary Figure 22 on PDF page 35](https://pmc-oa-opendata.s3.amazonaws.com/PMC13364706.1/41588_2026_2646_MOESM1_ESM.pdf#page=35) plots 15 subtypes in five panels and cites 3.63.13. The [authors' workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13364706.1/41588_2026_2646_MOESM4_ESM.xlsx) also lists 3.63.13 in Table 9. Both versions are searchable. The two test source files were identical in 3.46.0 and 3.63.13.

**Independent reanalysis.** We used the adjusted beta sign to split the 1,162 published gene–region rows in Table 7 into 12 sets. The sign determines membership. The gene statistic is the nonnegative cell-specificity index from the [public DroNc human atlas distribution](https://github.com/NathanSkene/MAGMA_Celltyping/blob/ddc3c685cffdef9377660389bf87573cefd404dd/data/ctd_DRONC_human.rda) based on [Habib et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5623139/). Exact matching retained 672 rows representing 512 distinct symbols. The other 490 rows are listed in each `unmatched.tsv`. No identifiers were repaired. The atlas contains 15,410 genes at each resolution.

For this comparison we used the full atlas as background, default mixed ranks and BH within each region and sign. The figure caption specifies the correction families. It leaves the precise test call, matching rules, background and correction algorithm open. Both the 120 broad-type and 180 subtype tests agreed with the original limma code. Seven broad-type tests and six subtype tests passed adjusted P < 0.05. All six significant subtype labels agree with the five displayed panels.

| Published panel | Atlas matches / listed | Recalculated subtype BH |
| --- | ---: | --- |
| Amygdala, positive | 44 / 78 | exDG 0.026385 |
| dACC, positive | 65 / 98 | NSC 0.018158 |
| dACC, negative | 45 / 84 | exDG 0.000443 |
| DLPFC, positive | 76 / 130 | exCA3 and exDG 0.012324 each |
| DLPFC, negative | 54 / 102 | GABA2 0.021745 |

**The plotted magnitudes differ.** The two positive DLPFC bars have different heights in the paper. This calculation ties them at about 1.91 on the negative log10 scale. The published figure omits seven of the twelve region-by-sign groups, including negative amygdala. The public analysis cannot establish the authors' exact numerical results. Obtain their original membership lists, atlas build, feature universe, test arguments and full adjusted table for reconciliation.

## Rerun the comparison

Use Python 3.11 or newer, Java 17 or newer and R with its standard packages. Restore the six named files from [the pinned sources](../../tools/literature/limma_gst/references.json). If dependencies or downloads are unavailable, skip the comparison. The verifier checks file hashes before it reads the workbook, loads the atlas or sources the original R routines. It runs both releases separately. No installation of limma is required.

```sh
python -B tools/literature/limma_gst/verify.py --jar omicsmatic.jar --refs INPUTS --work NEW_PRIVATE_DIR
```

Use `--java` and `--rscript` to select executables. The [verifier](../../tools/literature/limma_gst/verify.py) writes the comparison summary, exact matches, excluded rows and results for both resolutions. Synthetic panels exercise all alternatives, ties, extreme tails, Monte Carlo sampling and the correlated rank helper. Data and reports remain local.
