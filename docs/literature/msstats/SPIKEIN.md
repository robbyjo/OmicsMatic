# Original MSstats 4.8.7 spike-in benchmark

MSstats recovered the direction of every known concentration change across six protein standards and 15 pairwise comparisons. Its effect sizes differed from the known log₂ concentration ratios by a median of **0.969 log₂ units** under the release's default median normalization. The 95% technical intervals included the known ratio in **30 of 90** comparisons. These standards measure analytical performance across replicate injections. P032's human T-cell experiment has a different design and input requirements. [Published spike-in design, Table 3](https://doi.org/10.1021/pr900610q) · [P032 study audit](P032.md)

The unchanged Bioconductor 4.8.7 package supplies `DDARawData`. Its 2,070 observations cover 115 features, with 698 missing intensities. Each of six mixtures was injected three times. Every row carries the single biological-replicate label `1`. Mixtures cover 25–800 fmol for each protein. Each contrast here subtracts the earlier-numbered mixture from the later one. [Original data collection](https://doi.org/10.1002/pmic.200700057) · [Original MSstats package](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/MSstats_4.8.7.tar.gz)

## Fold changes and uncertainty

| Protein, C2 minus C1 | Normalization | Known log₂ ratio | Original log₂ estimate | Standard error | Residual df | Derived 95% interval | BH-adjusted P |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: |
| Bovine carbonic anhydrase | Equalize medians | 1 | 0.605 | 0.425 | 11 | −0.330 to 1.539 | 0.182 |
| Bovine carbonic anhydrase | None | 1 | 1.166 | 0.425 | 11 | 0.230 to 2.103 | 0.0192 |
| Horse myoglobin | Equalize medians | −5 | −7.972 | 0.281 | 12 | −8.583 to −7.360 | 1.35 × 10⁻¹¹ |
| Horse myoglobin | None | −5 | −7.199 | 0.227 | 12 | −7.694 to −6.705 | 3.65 × 10⁻¹² |

Both modes yielded finite estimates and standard errors for every comparison. Without normalization, 25 of 90 intervals included the known ratio, and the median absolute difference was 1.114 log₂ units. The 15 contrasts share runs and are statistically dependent. The intervals use the original standard error and residual degrees of freedom with a two-sided Student t critical value. [All 180 contrast rows](SPIKEIN-CONTRASTS.tsv) · [Summary and dependency versions](SPIKEIN.json)

## Comparing an implementation

1. Compare source protein-run summaries after log₂ transformation, the selected normalization, Tukey median polish and the original missing-intensity processing. Keep the original 107 protein-run rows in each mode. Both omit bovine run 9. The table includes run-level measured and imputed feature counts and missingness. [Original run-level output](SPIKEIN-RUNS.tsv)
2. On retained run summaries, this single-subject design selects the original fixed-effects model `ABUNDANCE ~ GROUP`. Rebuilding the comparisons from group means, residual mean square and observed group sizes reproduced all 180 log₂ fold changes, standard errors, t statistics, residual degrees of freedom, two-sided P values and within-contrast BH adjustments. The largest absolute differences were 7.11 × 10⁻¹⁵ for log₂ fold change, 6.94 × 10⁻¹⁶ for SE, 2.42 × 10⁻¹³ for t and less than 1.00 × 10⁻¹⁵ for both P-value columns. Degrees of freedom were identical. [Reproducible calculation](../../../tools/literature/msstats/spikein.R)
3. A parity test should preserve each protein/contrast key, all original issue and missingness columns, and the distinction between the expected spike ratio and the fitted value. A mixed-effects implementation needs independent data with multiple biological replicates and a design that actually invokes that model. Both original runs here completed with zero R warnings or issue rows. [Complete software comparison](SPIKEIN.json)

## Replay

With R, install MSstatsConvert 1.10.5 and MSstats 4.8.7 from Bioconductor 3.17. The run used R 4.6.2 and the package versions listed in the JSON. Give the script a new output directory. Two fresh R processes reproduced the two TSVs and the JSON byte-for-byte. [Reference archive and restore information](SPIKEIN-REFERENCE.json)

```sh
Rscript tools/literature/msstats/spikein.R spikein-replay
```
