# Ordering gene profiles along pseudotime

[R021, Trajectory analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) describes a heatmap of selected osteogenic profiles after spline smoothing with 12 degrees of freedom. It lists seriation 1.3.0. The article omits the distance, ordering algorithm and precise evaluation grid. The [released code](https://github.com/Teichlab/skeletal_dev_atlas/tree/91630a160f2fb62bf7a1cec3df4643fb7e5ede46) has no seriation or smooth.spline call. The choices below are explicit defaults for reuse. Treat the gene set, expression scale and pseudotime as upstream inputs.

## Run

```sh
java -jar omicsmatic.jar seriation trajectory --input genes.tsv --time cells.tsv --rscript Rscript --out curves
java -jar omicsmatic.jar seriation order --input curves/smoothed.tsv --out native
```

Use a new output path per run. Each TSV has a header. Supply at least three gene rows. Put `gene` first, then one column per cell, with unique names and finite values. The second file has `cell` and `pseudotime` columns. Supply one row per cell, with exactly matching identifiers. Require at least 12 distinct pseudotimes after R's near-tie handling. For example, these are the first few fields of the two inputs.

```text
gene	cellB	cellA	cellC
G1	1.5	0.3	2
G2	2	0	1
G3	0.4	1	0
```

```text
cell	pseudotime
cellA	0
cellB	0.1
cellC	0.2
```

* **trajectory** needs R and [seriation](https://cran.r-project.org/package=seriation). It passes all observed times to `stats::smooth.spline(df=12)`, predicts each gene at the observed times in ascending order, and preserves input order within ties. It checks the effective degrees of freedom within 0.1 of the target. It applies Euclidean distance to the resulting rows without additional scaling. The default `--method Spectral` follows the historical package's default for distance objects. Use `--method OLO` for optimal leaf ordering with the installed package's default linkage. Inspect `cells.tsv`, `smoothed.tsv` and `versions.txt`. The fitted table retains the incoming gene order.
* **order** is Java only. It expects prepared gene rows with at least two numeric columns. It preserves the column order. The Spectral method computes weights as 1/(1 + Euclidean distance) and sorts the second-smallest eigenvector of the unnormalized graph Laplacian. The orientation can reverse across solvers. Check known time markers before interpreting direction. The native implementation rejects an ambiguous spectral axis when the relative gap to either neighboring eigenvalue is at most 10⁻¹². The eigenproblem uses dense memory quadratic in the number of genes.

In both modes `order.tsv` maps each one-based rank to the gene and original one-based data row. Use `ordered.tsv` as the heatmap matrix. Keep its row and column order when plotting. Neither mode infers a trajectory or selects genes.

## Warnings and verification

**SKIP3** means restore the named file or supply an installed Rscript. Install seriation in the selected R library if permitted. Otherwise leave the trajectory analysis skipped. **FAIL2** means check the diagnostics, unique identifiers, finite values, distinct times and spectral separation. Increase `--timeout` from 300 seconds for long R fits as needed. Check `WARNINGS.md` and the R provider log. Retry with a fresh output location.

Run the independent comparison with Python 3.11 or later, Rscript, seriation and a packaged JAR.

```sh
python seriation/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --work verification --receipt verification.json
```

The verifier downloads the [archived R source](https://cran.r-project.org/src/contrib/Archive/seriation/seriation_1.3.0.tar.gz) or accepts a local copy via `--archive`. It checks the archive SHA-256 before evaluating the original Spectral function and its parameter helper. It compares both R modes against direct calls, including every fitted value, the sorted cells and gene ranks. Native order is checked against the historical implementation allowing only reversal. The test includes shuffled columns, tied times, a mismatched time table and a missing executable.

The Windows check used R 4.6.1 and seriation 1.6.0 on 16 synthetic profiles across 42 observations. All 672 fitted entries agreed with direct R, and the Java order matched the historical function. Only the Spectral calculation used the archived source. These checks do not reproduce the human cohort heatmap or establish which algorithm the authors selected.
