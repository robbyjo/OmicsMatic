# Fit a DESeq2 variance-stabilizing trend in Java

Use raw count data to compare a feature across samples or prepare a matrix for [sample PCA](deseq2-pca.md). Java estimates size factors, fits gene-wise dispersions, estimates the trend and transforms every row. No R installation is needed for these commands.

```sh
java -jar omicsmatic.jar deseq2-normalize vst --counts counts.tsv --engine native --fit parametric --out blind
java -jar omicsmatic.jar deseq2-normalize vst --counts counts.tsv --groups groups.tsv --engine native --fit parametric --out grouped
java -jar omicsmatic.jar deseq2-normalize vst --counts counts.tsv --engine native --fit mean --nsub 400 --out fast
```

Use a new private directory for each output. The first column of the tab-separated matrix must be `gene`. Subsequent columns must be unique sample IDs with nonnegative integer counts. Supply biological replicates and include features with a range of expression levels. The existing [input rules](deseq2-vst.md) apply.

- Omit `--groups` to estimate the trend without group information. To account for one factor, provide columns `sample` and `group` in matrix order. At least two groups and residual degrees of freedom are required. Group fitting leaves the differences between groups in the transformed matrix.
- Use the default median ratio estimator, `--type poscounts` or a table supplied via `--factors` with columns `sample` and `size_factor`. Positive supplied factors are used as provided.
- Choose `--fit parametric` for the curve `asymptDisp + extraPois / baseMean`. Choose `--fit mean` deliberately for a constant trend. Changing this option changes the transformation.
- For a fast fit, `--nsub N` selects N rows spaced across ordered normalized means strictly above 5. The full fit uses all rows. The threshold only controls fast selection.
- Keep the original counts and study design for differential testing. The Java fitter supports unweighted intercept and one-factor designs. It does not estimate shrunken dispersions, replace outliers or fit arbitrary covariates.

## Results and recovery

Read `analysis-status.json` and `WARNINGS.md` first. A successful run writes `vst.tsv` in the original row and column order, `size-factors.tsv`, `fit-rows.tsv`, `gene-dispersions.tsv` and a reusable `trend.tsv`. The gene table reports the normalized mean, gene-wise dispersion and optimizer iteration count in fitting order. An all-zero row in a full fit has missing dispersion and iteration values. The transformation still applies to that row.

To repeat the transformation on the same counts, use the saved trend and size factors together.

```sh
java -jar omicsmatic.jar deseq2-normalize vst --counts counts.tsv --trend grouped/trend.tsv --factors grouped/size-factors.tsv --out replay
```

**SKIP3 means the analysis did not produce a matrix.** A local trend or an unsuccessful parametric curve needs the original smoothing implementation. Use `--fit parametric --engine original --rscript PATH` with R 4.6.1 and DESeq2 1.52.0 to allow the upstream local fallback. If installation is prohibited, supply a matching frozen trend or leave this analysis skipped. The native command never silently swaps in a constant fit. Omitting `--engine` when requesting a new fit preserves the original R workflow.

**FAIL2 means correct the input or fit request.** Check sample order, replication, library sizes, count variation and the number of eligible rows. Remove R-specific flags for a native fit. Omit `--nsub` if too few rows qualify. Run again in a fresh directory.

## How the papers used VST

| Paper | Operation reported |
| --- | --- |
| [P032](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) | The authors applied DESeq2 `vst` to resting and stimulated samples before preparing a summarized experiment. Their version was 1.32.0. |
| [P086](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807868/) | Bulk RNA datasets underwent separate variance stabilization before z scoring. The paper leaves the VST function unspecified. |
| [P092](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649587/) | The authors used `varianceStabilizingTransformation` to compare peak read counts across genotypes in box plots. |
| [P098](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649585/) | The authors stabilized expression across samples to compare subgroups. Their reported DESeq2 version was 1.40.2. |
| [P137](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/) | The authors used VST to compare the same gene across samples. Their [EPICC notebook](https://github.com/JacobHouseham/EPICC_transcriptome/blob/ca98c2362073d66297a9d2d552ba8c6b06440fb0/2.gene_expression_normalisation_and_filtering.Rmd#L13-L48) defines the patient groups. |

The papers motivate these operations. The comparison below targets the [DESeq2 1.52.0 release](https://bioconductor.org/packages/3.23/bioc/html/DESeq2.html). Its gene-wise estimation uses normalized group means, a negative binomial likelihood with Cox–Reid adjustment, a line search on log dispersion and a two-stage grid for eligible unconverged estimates. For this design the adjustment can be computed from per-group weight sums. The parametric fit uses repeated Gamma regression with an identity link. The mean trend trims 0.1% from each tail of eligible estimates.

## Reproduce the checks

Place the five [public EPICC source files](deseq2-vst.md#study-roles-and-verification) in an absolute directory named `source` and verify the [recorded hashes](deseq2-vst/RESULTS.json). Run from a new private directory with the original R packages available and Python 3.11 or newer. Set the paths to this checkout, the input directory and the built JAR.

```sh
Rscript --vanilla "$REPO/tools/literature/deseq2_trend/check.R" "$INPUT/source" epicc-ref trend-only
python "$REPO/tools/literature/deseq2_trend/compare.py" --reference . --jar "$JAR" --out checked
```

Five synthetic cases compare 80,000 transformed values, including a 400-row fast fit. The grouped EPICC control compares 19,671 genes in 297 samples and 28 groups. All 5,842,287 EPICC values were within 1.14 × 10⁻⁹ of the original R transformation. The check uses an absolute matrix tolerance of 10⁻⁸.

**The intermediate estimates differ.** In EPICC, 115 optimizer iteration counts differed and four of the 18,704 nonzero genes exceeded the initial absolute dispersion tolerance of 10⁻⁵. The largest absolute difference was 0.000140. Re-evaluating those four pairs on the same fitted means gave absolute differences below 10⁻⁸ in the adjusted log likelihood. This diagnostic was added after observing the exceptions. The checker records them and issues a warning. Use original DESeq2 if you need the exact gene estimates or iteration counts.

The EPICC comparison uses a new patient-group trend fit on public inputs. The authors' expanded coefficient model, replacement of outliers, saved matrix and paper conclusions remain outside this check. See the [numeric results and source hashes](deseq2-trend/RESULTS.json).
