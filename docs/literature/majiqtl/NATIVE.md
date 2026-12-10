# MAJIQTL correlated hypothesis weighting

`majiqtl weighted-test` computes a gene-level empirical P value for each coefficient on the MAJIQTL weighting grid. Its inputs are observed variant–junction test statistics, fitted Gaussian-process (GP) predictions and joint-null replicates. This entry point compares weight settings on identical draws. The original pipeline also estimates associations and fits or loads its weighting model. [P190 article](https://doi.org/10.1016/j.ajhg.2025.10.012) · [Published MAJIQTL code](https://bitbucket.org/majiqtl/majiqtl/src/624e75ac6f8a7796b4891bca5e79ae95709314c0/)

```text
java -jar omicsmatic.jar majiqtl weighted-test --tests observed.tsv --null draws.tsv.gz --out weighting
java -jar omicsmatic.jar majiqtl sgene-fdr --format weighted-test --input weighting/genes.tsv --out discoveries
```

Both inputs are tab-separated with a header and can be gzip-compressed. The tests file has these columns in order.

```text
gene	variant	junction	nominal_p	statistic	gp_prediction
G1	v1	j1	0.08	-1.75	0.14
G1	v2	j1	0.002	3.09	0.38
```

Use the nominal P and signed association statistic for each pair. The code takes the absolute statistic when constructing the maximum. Supply the fitted GP prediction **before** applying the author’s one-minus transformation. In the release driver the prediction uses strand-aware variant distance from the two splice junction endpoints. Inside the junction the coordinate ranges from 0 to 1. Outside it the distance is expressed in megabases relative to the nearest endpoint. The coordinate is clipped to [−1, 2]. The published `make_dist_mat` accepts a missingness argument and uses only the positional predictor in this branch. The native calculation begins after GP prediction and resampling. [Original inference functions](https://bitbucket.org/majiqtl/majiqtl/src/624e75ac6f8a7796b4891bca5e79ae95709314c0/src/sqtl/cis/window2.py)

The null input is rectangular within each gene. Any row order is accepted. Each draw column must refer to the **same joint replicate for every pair** in that gene. Supply each combination of observed variant and junction once in both files. This small null illustrates the format.

```text
gene	variant	junction	draw1	draw2	draw3	draw4
G1	v2	j1	0.1	-1.4	0.6	-0.5
G1	v1	j1	0.3	-1.1	0.8	-0.7
```

A four-draw null has P-value resolution 0.25. The release driver normally generates 1,000 joint draws. Independent shuffling of each row would change the correlations and the gene-level P value. For large files, group null rows by gene to free each completed matrix as soon as possible. Optional `--fwer` sets the rejection budget, which defaults to 0.05. Optional `--lambda 0,0.5,2` sets a custom grid. The default fifteen slopes are 0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 7.5 and 10.

## Calculation and outputs

For each slope λ and pair with prediction h, the weight is exp(λ(1−h)). The reference computes the linearly interpolated (1−FWER) quantile of the maximum absolute null statistic for each replicate. It bisects a single scale factor between that quantile divided by the largest and smallest weights. The target is the fraction of joint draws for which every absolute statistic is less than or equal to its scaled boundary. The stopping tolerance is 10⁻⁵, with up to 1,000 iterations. When binary64 rounding makes the midpoint stationary, returning that boundary immediately gives the same result.

The observed gene statistic is the largest absolute observed statistic minus its corresponding boundary across all pairs. The calculation applies the same transformation to each null draw. The reported P value is the number of null maxima **strictly greater** than the observed maximum, divided by the total draw count. Ties contribute zero exceedances. A zero P value is possible. A slope of zero produces equal boundaries. The nominal lead is the first test in the supplied table attaining the smallest P below 1, independent of slope. If all nominal P values equal 1 or are missing, the source leaves both lead IDs empty and its lead P at 1.

| File | Contents |
| --- | --- |
| `genes.tsv` | One row per gene and slope with nominal lead, null quantile, fitted scale, attained coverage, observed maximum, exceedances and empirical P. Genes are emitted as their last required null row arrives. |
| `bounds.tsv` | One row per calculable gene, slope and variant–junction pair with its weight and critical value. |
| `WARNINGS.md` | Missing null sets and combinations whose discrete empirical coverage could not attain the target. |

A gene containing any null `NA` or `NaN` receives missing P values at every slope. `DISCRETE_VOLUME` retains the finite, source-calculated boundary and P value. An undefined observed statistic, infinite input, missing or duplicated test, or unrepresentable weight returns FAIL2 with a diagnostic. Header-only inputs produce header-only output and a warning. An absent input file returns SKIP3.

## Numerical verification

The qualification driver uses the original `window2.find_bounds`, GP model and matrix-t sampler. Its independent human panel covers six genes from the published BLUEPRINT monocyte splicing association summaries. It uses reported nominal P and signed beta/SE for 360 variant–event pairs. The GP is evaluated on a single positional anchor as a sensitivity because the BLUEPRINT event IDs supply one coordinate. The variant and event correlations for the null draws are explicitly specified numerical controls. Four additional cases exercise nominal ties, empirical zeros, missing draws and finite-null coverage. This comparison qualifies the conditional calculation. Repeating the P190 GTEx participant analysis would require its original inputs and stochastic draws. [Qualification driver](../../../tools/literature/majiqtl/native_qualify.py)

On 1,000 shared draws per BLUEPRINT gene, the packaged tool and original Python calculation returned identical empirical P values and nominal leads at all 90 gene–slope combinations. The largest difference across 5,400 critical values was 3.56 × 10⁻¹⁵. All 84 nonzero-slope settings changed the empirical P from its unweighted counterpart. The designed controls additionally produced 30 zero P values and 15 missing P values, in agreement with the source. [Numerical comparison](NATIVE-QUALIFICATION.json)

The Java implementation independently expresses the published statistical procedure. The public MAJIQTL repository examined contains no standalone software license. Users of the original commands provide their own permitted copy of the source. The article separately identifies licensing for MAJIQ quantification. [Data and code availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC12626415/)
