# Original SciPy statistical group comparisons

`scipy-stats test` runs a named `scipy.stats` function in a version-checked Python environment. Results retain the original statistic, p-value, warning and exception behavior. The adapter supports SciPy 1.8.0, 1.10.0, 1.10.1 and 1.11.4. P009 reports 1.8.0, P079 reports 1.11.4, and P234 reports the minor series 1.10 for its separate correlation analysis. P014 reports Python 3.10.12 and attributes ANOVA and Kruskal–Wallis to SciPy. Its SciPy patch version is unspecified. [P009](https://doi.org/10.1038/s41586-024-08334-8) · [P014](https://doi.org/10.1038/s41586-025-09843-w) · [P079](https://doi.org/10.1038/s41588-024-01989-z) · [P234](https://doi.org/10.1016/j.ajhg.2026.02.022)

## Input and options

Supply a tab-separated file with the first row `feature`, `group`, `sample`, `value`, one measurement per feature/group/sample combination. Plain and gzip inputs are supported. Names are case-sensitive. The order in `--groups` defines the direction of the comparison. The command ignores rows from unselected groups and records how many it ignored. Paired tests match sample IDs one to one and restore the first group’s subject order. Each feature must contain every requested group. A missing measurement can be represented by an empty field, `NA` or `NaN`.

| Method | Original callable | Options affecting the statistic |
|---|---|---|
| `mannwhitneyu` | `scipy.stats.mannwhitneyu` | Two groups; alternative, exact/asymptotic/automatic calculation and continuity correction |
| `levene` | `scipy.stats.levene` | Two or more groups; median (default), mean or trimmed center, and optional trimmed fraction |
| `ttest-ind` | `scipy.stats.ttest_ind` | Two independent groups; equal variances (default) or Welch with `--equal-variance false`; alternative |
| `ttest-rel` | `scipy.stats.ttest_rel` | Two paired groups, directional alternative |
| `f-oneway` | `scipy.stats.f_oneway` | Classical one-way ANOVA for two or more groups |
| `kruskal` | `scipy.stats.kruskal` | Independent groups, source tie correction |
| `wilcoxon` | `scipy.stats.wilcoxon` | Two paired groups; alternative, calculation, continuity and zero-difference policy |

The default reference is SciPy 1.11.4. Use `--reference-version` to select another supported release. With no method options, the command uses the selected release's actual defaults. Numeric group labels can be passed as strings. For rank tests use `--calculation auto|exact|asymptotic`. For Wilcoxon, `asymptotic` passes the source setting `approx`; SciPy 1.8.0 names the parameter `mode` and later pinned releases name it `method`. The original release decides how to treat tied ranks, exact tests with zeros and small-sample approximations. For Levene with a trimmed center, `--proportion-to-cut` is the proportion cut from each end. [SciPy 1.8 statistics](https://docs.scipy.org/doc/scipy-1.8.0/reference/stats.html) · [SciPy 1.11.4 statistics](https://docs.scipy.org/doc/scipy-1.11.4/reference/stats.html)

```bash
java -jar omicsmatic.jar scipy-stats test --method ttest-rel --input paired.tsv.gz \
  --groups baseline,followup --missing omit --alternative two-sided \
  --reference-version 1.11.4 --python /path/to/env/bin/python --out paired-result
```

## Results and warnings

- **Tests and denominators.** `tests.tsv` reports a status, statistic and p-value per feature. `group-counts.tsv` gives each group's original row count, missing count and number used. The default `--missing error` flags features containing missing measurements. With `--missing omit`, unpaired tests drop individual missing values, and paired tests omit the whole affected pair. Explicitly include the missing partner row with `NA` to preserve the intended pairing.
- **Source warnings.** `diagnostics.tsv` identifies the feature, warning or exception class and original message. `runtime.json` records package versions, callable, passed keywords, source signature and source-file hash. A valid original call with an undefined p-value has status `undefined`. Check group sizes, variance, ties and paired differences before interpreting such a feature.
- **SKIP3.** Supply a readable input and a Python environment containing the selected SciPy release. If local installation is permitted, for example, create a Python 3.10 environment and run `python -m pip install scipy==1.11.4` in it. Pass that environment’s interpreter through `--python`. A missing or mismatched runtime is skipped. Inspect `WARNINGS.md` and retry using a new output directory.
- **FAIL2.** Check `WARNINGS.md`, `diagnostics.tsv` and `original.log`. Duplicate IDs, unmatched pairs, unsupported options or genuine source exceptions require correction. When a batch includes a failed test, the command returns 2 and preserves completed feature rows alongside the explicit failures. Outputs from a structural input failure have their status and diagnostic.

## Paper comparisons

P009 reports a two-sided Mann–Whitney U test and a median-centered Levene test. P024 names `scipy.stats.wilcoxon` for a paired comparison of subtype densities, and P161 reports a two-sided independent-samples t-test. P075 attributes its statistical analyses jointly to SciPy and GraphPad Prism without assigning each test to a particular program. The command exposes these calculations. The paper-level numerical comparison below uses P014's published ANOVA and Kruskal–Wallis results. [P009](https://doi.org/10.1038/s41586-024-08334-8) · [P024](https://doi.org/10.1038/s41586-025-09573-z) · [P161](https://doi.org/10.1038/s41588-026-02665-0) · [P075](https://doi.org/10.1038/s41588-026-02776-8)

### P014 metabolite peak areas

Supplementary Table 14a contains 13,495 peak records. Tables 14b and 14c report the test statistic and p-value for each of 100 features. The reconstruction used the 24 named sample profiles in Table 14a, grouped as one Diet, eight Fossil, seven Modern, two Soil and six Soil Carbonate profiles. Among these features, 355 feature/profile combinations have an observed peak. Assigning zero to the other 2,045 combinations reconstructs the published group comparisons. This zero assignment is specific to the study reconstruction. The general command takes missing-value handling from `--missing`. [Published article](https://doi.org/10.1038/s41586-025-09843-w) · [Original supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851940.1/41586_2025_9843_MOESM16_ESM.xlsx)

The direct SciPy comparison reproduced all 100 ANOVA F statistics and p-values and all 100 Kruskal–Wallis H statistics and p-values within a relative tolerance of `1e-8`. Eight ANOVA features and three Kruskal–Wallis features passed the paper’s `p < 0.01` threshold. The study reports Python 3.10.12 and leaves the SciPy release unspecified. The workbook preparation script checks the original workbook SHA-256 before deriving the profile and group rosters. [Study reconstruction and numerical check](../../../tools/literature/scipy/p014_group_tests.py) · [Source-version and parameter controls](../../../tools/literature/scipy/check_group_tests.py)

The workbook is recoverable from its verified GCS generation. The scientific archive contains one shared measurement table and one table pairing the direct results with the published values. All four release runs produced byte-identical measurements and direct results. [Workbook reference verification](P014-REFERENCE.json) · [Scientific archive readback](P014-ARCHIVE.json)

The qualified JAR completed 56 test-and-parameter combinations across the four releases, covering 112 ordinary control results and the separate omission, exception, undefined-result and runtime-mismatch cases. All eight P014 batch runs had zero absolute error against independent direct SciPy for both the statistic and p-value. The largest relative discrepancy with the published values was 6.41 × 10⁻⁹. Every batch preserved the expected group sizes for all 100 features. [Packaged and direct numerical results](GROUP-VALIDATION.json) · [Original software checksums](ORIGINAL-SOURCES.json)
