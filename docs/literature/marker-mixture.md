# Marker signal-to-noise ratios in Java

Use `study-stats mclust-java` for two-component, one-dimensional Gaussian mixtures. The Java path reads measured intensities directly. It needs Java 17 or newer. The [existing R adapter](../trait-evidence.md) remains available as `study-stats mclust` for the upstream implementation.

**Check the inputs first.** Use a tab-separated file with one row per cell, a unique `id` and one or more finite numeric marker columns with unique names. Keep the original cell and marker order. Use the original expression scale when comparing with P040. The command does no scaling or imputation. Supply a new directory for each run.

## Fit a small example

Save this table as `markers.tsv`.

```tsv
id	A	B
c1	1	1
c2	2	2
c3	3	3
c4	4	4
c5	5	5
c6	12	10
c7	13	15
c8	14	20
c9	15	26
c10	16	30
```

```sh
java -jar omicsmatic.jar study-stats mclust-java --input markers.tsv --out cells
java -jar omicsmatic.jar study-stats mclust-java --input markers.tsv --assignments false --out summary
```

Marker A uses a common variance (E). Its two empirical means are 3 and 14 and its signal-to-noise ratio is 14/3. Marker B uses separate variances (V). Compare `results.tsv` from both runs. The second omits the potentially large `assignments.tsv` while keeping exactly the same summaries.

| Output | How to interpret it |
| --- | --- |
| `model`, `bic`, `bic_E`, `bic_V` | The larger BIC wins, with E first in a tie. The score is twice the log likelihood minus the parameter count times ln(n). E has four parameters, V has five. |
| `class1_n`, `class2_n`, `class1_mean`, `class2_mean` | Counts and mean observed intensities from the most probable class for each cell. Equal posterior probabilities select class 1. |
| `signal`, `noise`, `snr`, `log2_snr` | Larger and smaller empirical class means, their ratio, and log2 of that ratio. Component numbers do not indicate which class is the signal. |
| `assignment_sha256` | SHA-256 of one byte per cell in input order, using byte values 1 and 2. Use the same cell order when comparing two fits. |
| `assignments.tsv` | Cell ID, marker, chosen component and both posterior probabilities, in marker-major order. |

A two-component fit assumes two populations. It does not establish that either class represents a distinct cell type. Review both BICs and the posterior probabilities, particularly when the components overlap. A failed variance model has BIC `NA`. Inspect the warning before accepting the remaining model.

## Interpret warnings and failures

Save the following as `signed.tsv`.

```tsv
id	signed
c1	-10
c2	-9
c3	-8
c4	-7
c5	-6
c6	15
c7	16
c8	17
c9	18
c10	19
```

```sh
java -jar omicsmatic.jar study-stats mclust-java --input signed.tsv --out diagnose
```

**Read `WARNINGS.md` when present.** Here the empirical noise mean is negative. The logarithm of the ratio is `NaN`. A zero denominator can yield an infinite ratio. No offset or absolute value is applied. Check the measurement scale and leave undefined results out of downstream summaries.

* **SKIP3** means restore the input, or skip this analysis until it is available.
* **FAIL2** means correct the input or options and rerun in a new directory. Examples include duplicate IDs, missing or nonfinite values, constant initialization data, two failed fits and empty assigned classes. One failed marker invalidates the table. The command publishes no partial results.

## Statistical settings

This implementation follows the [mclust 6.1.4 source](https://cran.r-project.org/src/contrib/mclust_6.1.4.tar.gz) for `Mclust(x, G=2)` with a scalar marker and default variance candidates. Initial classes use distinct type-7 quantile breaks, with a value on the split assigned to the upper interval. For more than 2,000 cells, initialize from a uniform sample of 2,000 without replacement, then update posteriors and fit on all cells. The program uses R's Mersenne Twister with rejection sampling and switches to hash sampling above ten million rows. It applies the positive integer `--seed` once (default 220224). Changing column order changes which sample initializes a marker.

The two fits use unconstrained component weights, a relative likelihood convergence tolerance of 0.00001, and the [package singularity tolerance](https://mclust-org.github.io/mclust/reference/emControl.html). Java stops with an error if a fit has not converged after 10,000 iterations. The command covers only this two-component case. It does not select component counts or fit multivariate models.

## Reproduce the comparisons

The [P040 article](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645638/) is linked to the [authors' Figure S1 code](https://github.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/blob/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/scripts/Figures/FigureS1.Rmd#L23-L48). The code computes marker ratios from the expression assay. This is distinct from image acquisition and thresholding. Keep CyTOF acquisition pending.

Run the [synthetic comparison](../../tools/literature/marker_mixture/verify.py) from the repository root with Python 3.11 or later, Java 17 or later, and a private R installation with mclust 6.1.4. No R packages are needed by the native command itself. If the package is unavailable, skip the R comparison until you can supply it. Use fresh destinations.

```sh
python -B tools/literature/marker_mixture/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --work synthetic
```

The test compares 16 fits on matrices with 42, 2,000, 2,001 and 8,200 cells, including tied and overlapping values. It checks models, class sizes, likelihoods, both BICs, means, 48,972 assignments and both posterior columns. It also checks a missing file, a constant column and a signed marker.

For the [full study comparison](../../tools/literature/marker_mixture/study.py), obtain `spe_TDLN_Mela.rds` from [Zenodo record 20038486](https://zenodo.org/records/20038486). The script checks the [original data digest](p040-spatial/STUDY-REFERENCES.json) before the [R reference](../../tools/literature/marker_mixture/reference.R) reads the dense expression matrix. The extraction reads the stored assay directly from this specific object and uses one-based cell positions as IDs. The test uses a 3 GiB Java heap. Allow space for the 1.1 GB source, the 689 MB TSV and the classification files.

```sh
python -B tools/literature/marker_mixture/study.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --spe spe_TDLN_Mela.rds --work p040
```

The output includes `P040-comparison.tsv`, `study.json` and the Java summaries under `native`. To check a second JAR, supply `--prepared p040/reference` in place of `--rscript` and `--spe`, using a new work directory. Only reuse a trusted reference. The script rechecks its inventory, the R source and the [original aggregate table](p040-spatial/P040-FIGS1-MARKER-SNR.tsv).

The numerical tests require exact matches for model choice, counts and classifications. Absolute tolerances are 1e-6 for log likelihood and BIC, 1e-10 for means and ratios, and 1e-9 for synthetic posterior probabilities. The full study checks each assignment through the classification digests. It does not compare every full-study posterior probability.
