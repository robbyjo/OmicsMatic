# Exhaustive balanced permutations for small proteomics designs

With `--permutations all`, OmicsMatic evaluates every ordered shuffle in its balanced permutation model. This removes Monte Carlo variation from the permutation step. It leaves preprocessing choices, missing measurements and rounding uncertainty in place.

**Check the group design before interpreting a result.** These are model-specific estimates of the false discovery rate (FDR). The balanced reference distribution can differ substantially from a test that allows every reassignment of sample labels. This option reproduces the distribution of the [balanced allocation rule](https://github.com/JurgenCox/mqtools7/blob/3c6b850180b71611bc3bde818e4f287080fe640a/MqUtil/Num/Test/PermBasedFdrUtil.cs) under uniform shuffles. Neither paper establishes the exact historical stream of permutations. This is an independent Java sensitivity analysis.

## Run on existing measurements

Use the [matrix and design formats](../perseus.md#inputs-and-commands). Each run needs its own new output directory. No Perseus or MaxQuant runtime is needed to analyze these exported measurements.

```sh
java -jar omicsmatic.jar perseus ttest --input matrix.tsv --design samples.tsv --permutations all --out two
java -jar omicsmatic.jar perseus anova --input matrix.tsv --design samples.tsv --permutations all --out omnibus
java -jar omicsmatic.jar perseus dia --input intensities.tsv --design groups.tsv --first TMX --second CTR --seed 7 --permutations all --out imputed
```

Omit the seed for exhaustive `ttest` and `anova`. In `dia`, provide it for the single shifted-normal imputation before enumeration. Test only the chosen pair after preprocessing the full design. The default remains 250 seeded shuffles. A numeric count still uses the original seeded behavior.

For exported TMT10 measurements, the [precision](../tmt-precision.md) and [effects](../tmt-effects.md) commands accept the same option. Omit both seed flags in this mode. The precision calculation uses all 72 ordered paths for the nominal tests, four alternative arithmetic profiles and the bounds on the nominal calculation. The effects calculation uses separate denominators of 72 and 1,296 for every fitted panel.

```sh
java -jar omicsmatic.jar maxquant-tmt precision --groups proteinGroups.txt --permutations all --out precision
java -jar omicsmatic.jar maxquant-tmt effects --groups proteinGroups.txt --design channels.tsv --profiles profiles.tsv --permutations all --out effects
```

**SKIP3** means a required input is unavailable. Restore the named file before retrying. **FAIL2** means check the group labels, column names, options and size limits in `WARNINGS.md`. For designs with more than 100,000 ordered shuffles or 100 million permuted rows per fit, use a numeric count that fits the limits and specify the applicable seeds. The command never silently switches to sampling. Inspect `analysis-status.json` and the number of retained rows. A run with no testable rows cannot support a conclusion.

## How counts and thresholds work

For **k** groups of sizes **n₁, …, nₖ**, the path count is **k! × n₁! × … × nₖ!**. The algorithm orders the groups and the samples within each group, then deals the samples across their destination groups in turn, skipping filled groups. Each path applies to every protein. Different paths that yield identical memberships still contribute their full weight. For example, the 72 paths for two triplicates give 18 labeled allocations, or nine unordered splits for a two-sided test. For groups of sizes two and three, the allocations have unequal weights.

The exhaustive Perseus commands add `thresholds.tsv` with one row per distinct observed modified P value, sorted in ascending order.

| Field | Interpretation |
| --- | --- |
| `p_s0` | Observed threshold after the S0 adjustment |
| `observed_at_or_below` | Observed rows at or below the threshold, including all ties |
| `null_at_or_below` | Permuted rows at or below it across all paths |
| `permutations` | Ordered paths in the denominator |
| `q` | Null count divided by the product of the observed count and the path count, capped at one |
| `pass` | True through the last threshold with q ≤ 0.05 |

**Use the pass column for the reconstructed selection rule.** The raw per-threshold q estimates need not increase with P. Two rows of the exhaustive P144 two-group test pass even though their own q estimates exceed 0.05. Refiltering q would drop them. See the [statistical conventions](../perseus.md#statistical-conventions) for zero variance and ties.

## What changed in the two public studies

Both packages gave the following counts on [P144](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/) and [P020](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823405/). Column labels refer to selected protein groups at the 5% FDR cutoff.

| Reconstruction | Tested | Seed for 250 | 250 draws | All paths | Selected with all paths | Changed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| P144 two-group t test | 8,558 | 7 | 55 | 72 | 55 | 0 |
| P144 three-group ANOVA | 8,558 | 0 | 120 | 1,296 | 114 | 6 |
| P020 TMX minus CTR | 7,025 | 7 | 0 | 72 | 0 | 0 |

For P144 the ANOVA cutoff changed from 0.0007988624 to 0.0006699954. Six rows fell outside the exhaustive cutoff and none entered. The numbers below identify zero-based data rows in the original `proteinGroups.txt`, excluding the header.

| Row | P | q with 250 | q with all |
| ---: | ---: | ---: | ---: |
| 1067 | 0.00073450 | 0.045153 | 0.052731 |
| 1273 | 0.00079886 | 0.049267 | 0.057870 |
| 1977 | 0.00072457 | 0.045357 | 0.053140 |
| 4055 | 0.00073198 | 0.045060 | 0.052707 |
| 6137 | 0.00072727 | 0.044966 | 0.052682 |
| 6489 | 0.00075416 | 0.045714 | 0.053455 |

The [P144 reconstruction](../perseus.md#p144--permutation-t-tests-and-one-way-anova) requires positive measurements in all ten channels, applies log2 column median centering and uses S0 of zero. The article allows complete measurements in at least one condition. The two triplicates and the three-group analysis use the deposited channel key. The five-significant-digit rounding check changed 14 two-group labels from unresolved to stable failure. Three remained unresolved, including selected group IDs 714 and 7687. These labels describe a rounding model. They give no certainty about the pre-export measurements.

For [P020](../perseus.md#p020--shifted-normal-imputation), the comparison holds all 978 imputations fixed with seed 7 and uses S0 of 0.1. The available matrix lacks planned run 33. No missing sample was created. A different imputation or design could change the outcome. The published comparisons above do not establish that either paper made erroneous selections. The upstream licensed search remains skipped.

The [P020 imputation comparison](dia-ranks.md) holds these balanced paths fixed while varying the replacement draws and comparing signed protein rankings.

## Reproduce the checks

Use Python 3.14 with NumPy 2.5.5, SciPy 1.18.1 and openpyxl 3.1.5, plus PowerShell 7 and Java 17 or later. Place these four original public files under `refs` and use a new output path for each step. Both verifiers run offline.

| Local name | Source |
| --- | --- |
| `p144.tsv` | Unmodified proteinGroups.txt from [PXD057390](https://ftp.ebi.ac.uk/pride/data/archive/2025/09/PXD057390/MQ_txt.zip) |
| `TMT.rtf` | [P144 channel key](https://ftp.ebi.ac.uk/pride/data/archive/2025/09/PXD057390/TMT-composition.rtf) |
| `p020.tsv` | [PXD049477 group matrix](https://ftp.ebi.ac.uk/pride/data/archive/2025/10/PXD049477/540_proteome_report_pg_matrix.tsv) |
| `key.gif` | [P020 sample key](https://ftp.ebi.ac.uk/pride/data/archive/2025/10/PXD049477/sample_info.gif) |

```sh
python -B docs/literature/perseus/verify_exhaustive.py --jar omicsmatic.jar --source refs --out comparison
python -B docs/literature/perseus/verify_precision.py --jar omicsmatic.jar --source refs --comparison comparison --out bounds
```

The [first verifier](verify_exhaustive.py) enumerates each ordering with Python iterators, forms a sorted distribution of SciPy null P values and checks all decision rows and threshold counts. The [second verifier](verify_precision.py) checks the interval estimates against independent decimal endpoints and repeats the effects calculation with an identical control profile. Both nominal and common-panel fits must match the direct tests. The identity control checks the interface and does not infer an alternative peptide assignment. [Results and checksums](balanced.json) include the seeds, denominators, errors and changes.
