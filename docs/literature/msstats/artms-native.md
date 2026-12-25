# From label-free evidence to protein comparisons in Java

Use `artms quantify-native` when you already have a MaxQuant evidence table and want protein comparisons. For [paired subjects and multiple contrasts](artms-design.md), specify the design explicitly. The command runs in Java without R or MaxQuant. It reads the evidence, builds the feature-by-run table, normalizes log₂ intensities, summarizes proteins and fits the requested difference. For the original R workflow and configurations see [artMS](../../artms.md).

**Start with `WARNINGS.md` and `results/finite-tests.tsv`.** Review missing values and imputation before drawing conclusions. A signed infinite change with adjusted P equal to zero means one side was missing. Exclude that row. An `AFT_ITERATION_LIMIT` row retains an unconverged estimate for comparison with the original software. Exclude it too. Both are absent from the finite table. It keeps the original adjusted P values and testing family, including any influence of unconverged estimates.

## Run one contrast

```sh
java -Xmx2g -jar omicsmatic-0.4.1.jar artms quantify-native --evidence evidence.tsv --keys keys.tsv --contrasts contrast.tsv --modification PH --out ph-test --no-config --no-log
java -Xmx2g -jar omicsmatic-0.4.1.jar artms quantify-native --evidence evidence.tsv --keys keys.tsv --contrasts contrast.tsv --modification AB --out ab-test --no-config --no-log
```

Use a fresh output path. Supply a tab-delimited [evidence file and keys](../../artms.md) with one light label, one fraction, one run per independent subject and unique run and subject identifiers. The keys columns are `RawFile`, `IsotopeLabelType` (L), `Condition`, `BioReplicate` and `Run`. The contrast file contains one line such as `Cal33-HSC6`, without a header. The first group has weight +1 and the second −1. Group names allow letters, digits and underscores. Use [explicit subject keys and contrast weights](artms-design.md) for paired subjects or multiple contrasts. For repeated technical runs or multiple fractions use the original workflow.

The default AB profile estimates protein abundance. PH selects phosphopeptides. Both apply the preparation filters, remove protein groups using the leading razor protein and equalize run medians. The command writes `msstats-input.tsv` and `contrast-weights.tsv` alongside its manifest. For the censoring cutoff, Gaussian regression and median polish see [native MSstats summaries](native-summary.md).

| File under `results/` | What to check |
| --- | --- |
| `processed-features.tsv` | Observed, censored, predicted and final feature intensities, with subject and run IDs |
| `summaries.tsv` | Feature eligibility, imputed cell counts and fit status. A protein with no usable abundance has no comparison |
| `protein-runs.tsv` | Normalized log₂ protein summaries and measured feature counts |
| `sample-quantification.tsv`, `group-quantification.tsv` | Subject values and group medians. Missing entries stay NA |
| `model-qc.tsv` | Fitted group means and residuals for the fixed-effects model. The fitted mean can differ from the group median |
| `comparisons.tsv`, `finite-tests.tsv` | All source-compatible contrasts and the subset with finite tests, positive standard errors and converged fits |
| `experiment-power.tsv`, `sample-size.tsv` | Original design grids for comparison with MSstats. Check assumptions before planning a study |

The design calculation uses the median residual variance across eligible proteins, a 5% FDR, a 99 to 1 null-to-alternative ratio and signed log₂ fold changes. The power search uses 0.01 increments. Values below a fold change of one can return the bottom of the grid. Disregard rounded sample sizes below two and any infinite CVs. If the median residual variance is zero or unavailable, the command warns and omits both planning tables while retaining valid tests.

**Exit 3 (SKIP3)** means a required file is unavailable. Restore it and retry in a fresh output directory. **Exit 2 (FAIL2)** means the command, design or fit failed. Check the error, keys, contrast, replicate counts and residual variation. No estimable tests is a failure. For a run that created an output directory, inspect `analysis-status.json` and `WARNINGS.md`.

## What was checked

The [P032 study](https://doi.org/10.1038/s41586-024-08314-y) used artMS 1.18.0 and MSstats 4.8.7. Its public data lack the original feature intensities and complete settings needed to repeat the paper's fit. [See the study audit](P032.md). The checks below use separate public controls. They do not establish equivalence for other designs or reproduce P032.

| Reference profile | Prepared rows | Processed rows | Protein-run rows | All contrasts | Finite converged tests |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cal33 versus HSC6, PH | 10,508 | 8 | 5 | 2 | 1 |
| Same evidence, AB | 18,700 | 12 | 6 | 2 | 2 |
| UPS1, 10 versus 5 fmol, AB | 100,386 | 84,462 | 12,764 | 2,212 | 2,206 |

In PH the P20020 effect was −0.03519 with P ≈ 0.9898. Q8IU81 lacked one condition. In AB, Q8IU81 had no eligible feature and was omitted. UPS1 has six technical measurements with distinct replicate keys. Use this calibration to assess measurement behavior only. Its 7,996 imputed cells included a fit for P02753upsedyp that reached the iteration limit. Of 2,212 rows, five had a missing side and one further row failed convergence. The standalone `msstats summarize-native` retains its strict failure behavior.

[Comparison results](ARTMS-RESULTS.json) cover three prepared tables and 24 downstream tables. The verifier checks identifiers, row counts, missing values and signs of infinity. It checks raw intensities and counts exactly, with absolute tolerance 10⁻⁹ for transformed values and a relative allowance of 10⁻¹⁰ for large t statistics. The additional confidence intervals and finite-test selection are Java outputs.

## Reproduce the comparisons

The release checks used saved original R outputs under R 4.6.2. To regenerate controls, install the pinned [artMS](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/artMS_1.18.0.tar.gz), [MSstats](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/MSstats_4.8.7.tar.gz) and MSstatsConvert 1.10.5 with their dependencies, yaml, data.table and digest. The [reference script](../../../tools/literature/artms_native/reference.R) loads the Cal33 example from artMS. Extract the original `evidence.txt` from `Ratio2_txt.zip` in [PXD002370](https://ftp.pride.ebi.ac.uk/pride/data/archive/2015/11/PXD002370/). Run from the project root with new output directories.

```sh
Rscript --vanilla tools/literature/artms_native/reference.R controls /path/to/Ratio2/evidence.txt
python tools/literature/artms_native/verify.py --data controls --out verification --jar build/cli/omicsmatic-0.4.1.jar
```

The [Python verifier](../../../tools/literature/artms_native/verify.py) requires Python 3.10 or newer. The new R script passed parsing and the missing-package check. The numerical comparisons used the archived original fits. Read [artMS quantification](https://biodavidjm.github.io/artMS/reference/artmsQuantification.html), [MSstats design calculations](https://rdrr.io/bioc/MSstats/man/designSampleSize.html) and the [survival optimizer](https://github.com/therneau/survival/blob/master/src/survreg6.c) for the original behavior.
