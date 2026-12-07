# ashr 2.2-63 original validation

ashr estimates a unimodal prior from effect estimates and their standard errors, then reports posterior effect sizes, uncertainty and sign probabilities. P244 used those probabilities to interpret enrichment log odds ratios. The CRAN release tested here predates P244 by nearly two years. The study’s release calls `ash()` with default options and gives no ashr package version. Version 2.2-63 is the available CRAN release at publication. [Study](https://doi.org/10.1016/j.ajhg.2025.07.003) · [Original ashr release](https://github.com/stephens999/ashr/tree/cba7ded0d9ca0d7843dfe7ca3eecabde1202aa20) · [Method paper](https://doi.org/10.1093/biostatistics/kxw041)

## Measured-data and upstream benchmarks

| Benchmark | Reference | Comparison |
| --- | --- | --- |
| Two upstream simulations | The original vignette generates 1,000 observations for a peaked prior and 1,000 for a broad normal prior, with heterogeneous standard errors and seed 100. | Reconstructing the exact observations preserved the original vignette's fitted uniform mixtures and all posterior values. Both examples were also run with normal mixtures. |
| Pasilla knockdown RNA-seq | Seven public *Drosophila* cell-culture libraries, four controls and three treated libraries, 14,599 measured genes. The condition-only DESeq2 contrast yielded 12,359 finite effect and standard-error pairs. | DESeq2’s own `lfcShrink(type="ashr")` returned identical posterior means and standard deviations to the direct normal, `method="shrink"` fit across all 14,599 genes. The finite observations were also fitted with default ashr. |
| Mixture and likelihood controls | The first 72 complete measured estimates from the same gene table. | Symmetric and asymmetric uniform mixtures, one-sided mixtures, truncated normal components, Student-t errors, the mixEM optimizer and two fixed three-component priors. |
| Missing values and zero standard errors | Seven observations including missing effects or standard errors, and two observations including zero standard error. | The original package retains input order and can return nonmissing estimates for excluded observations. The original fixed-prior tests independently validate posterior mathematics on complete observations. |

Across sixteen scientific profiles, the packaged runner reproduced 1,052,923 finite numeric values exactly and preserved 4,531 nonfinite classifications. The comparison covers 31,543 observation rows, 731,767 posterior component weights and 9,152 credible interval bounds. The fixed-prior check independently integrates the Gaussian likelihood against finite uniform or normal components. Among 144 measured observations, posterior means, standard deviations, component probabilities, signs, local error rates and ranked error rates agreed within 1.21 × 10⁻¹⁴. The largest difference between exact 95% mixture quantiles and the original's rounded numerical bounds was 0.000703. Original `ashci` uses an inversion tolerance of 0.001 and rounds its output to four significant digits at that tolerance. [Independent posterior comparison](ORIGINAL-CLOSED-FORM.json) · [Original vignette](https://github.com/stephens999/ashr/blob/cba7ded0d9ca0d7843dfe7ca3eecabde1202aa20/vignettes/adaptive_shrinkage.Rmd) · [Pasilla source data](https://github.com/bioc/pasilla/tree/748200e03ebbf3cd21ee282c3d774add6fa06e3b/inst/extdata) · [DESeq2 shrinkage caller](https://github.com/bioc/DESeq2/blob/6a2a0ee60fa29c9152b997b6cbb3f3aeb0f32e7b/R/lfcShrink.R)

The measured normal-shrink likelihood has 12,359 complete observations and 23 candidate components. mixsqp returned eight nonzero weights after 20 EM and four SQP progress rows. The original rank-approximation helper returned an empty decomposition on this matrix, so the solver used the full matrix. The original `ashr::mixSQP` wrapper returned a missing iteration count because it queries `out$data`. The underlying optimizer retained the iterations in `out$progress`. [Source optimizer trace](ORIGINAL-OPTIMIZER.json)

## Warnings and failed cases

- **Missing estimates, missing standard errors and zero standard errors.** Review the original probabilities before interpreting those rows. For two rows with one missing field in the seven-row control, the original component weights summed to approximately 1.545 and 0.455. The original all-row credible interval call failed with `f.lower = f(lower) is NA`. Request the posterior without intervals to retain those rows. Run intervals on an explicitly chosen complete-data analysis when scientifically appropriate.
- **Optional cxxMixSquarem optimizer.** On the measured 72-gene panel, this option terminated R with signal 11. The same failure occurred in both the existing installation and an independent rebuild from the verified CRAN archive. Use the validated default mixSQP optimizer for this case. The separate mixEM control also completed. [Runtime and failure probes](ORIGINAL-RUNTIME.json)
- **Study interpretation.** Each public RNA-seq row is an estimated gene effect. The Pasilla and simulation benchmarks validate the software separately from the P244 enrichment analysis.

## Original R runtime

The immutable CRAN source was published on 21 August 2023. Its SHA-256 is `7fa1957ed3cf0f1f20939b6ebf71fc04ab983ca77616f7b80ce9e9e6fad457c9`. The source has GPL-3-or-later licensing. The authorized Linux host already contained ashr 2.2-63. A clean build of the immutable archive and the deployed version produced matching formals and bodies for all 230 R functions. The upstream package test harness recorded 125 passed expectations, two CRAN-declared skips, zero failures and zero errors in 60 tests. The two skips cover optional mixIP controls and a weighted EM comparison. Runtime dependencies include R 4.6.2 and mixsqp 0.3-54. [Source release](https://github.com/cran/ashr/tree/4a2b36250ed24dbbc56fc4e9364146a1f9ee80b9) · [Package documentation](https://cran.r-project.org/web/packages/ashr/refman/ashr.html) · [Runtime receipt](ORIGINAL-RUNTIME.json)

## Recovery and verification

The manifest records 13 generation-specific public sources and reusable input tables under `gs://fhs-data/joehanes/omicsmatic/references/ashr/2.2-63/`. Every GCS generation was read back and compared to the complete SHA-256. Four benchmark inputs can also be recreated from the original source code and count files. The RNA-seq input reconstruction uses DESeq2 1.52.0. The recovered benchmark effect tables can be used directly for ashr-only comparisons. [Reference and restore receipt](ORIGINAL-REFERENCES.json)

On the authorized host, set `JAR` to the tested OmicsMatic CLI, and run the following commands from a new private work directory. Set `src` to the repository scripts. The existing private library supplies ashr and its dependencies.

```bash
src=/path/to/OmicsMatic/tools/literature/ashr
export R_LIBS_USER="$HOME/.local/opt/omicsmatic/cause/1.2.0/library"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$src/original_references.py" --root . --out restored.json
Rscript --vanilla "$src/original_inputs.R" refs inputs
Rscript --vanilla "$src/original_benchmarks.R" inputs original-final
python3 "$src/original_closed_form.py" --original original-final --out closed-form.json
Rscript --vanilla "$src/original_optimizer.R" inputs/pasilla.tsv optimizer.json optimizer
python3 "$src/original_compare.py" --original original-final --inputs inputs \
    --jar "$JAR" --out packaged --receipt comparison.json
```

To rerun the release's original R tests, extract the verified tarball into `expanded/`, compile it into a fresh directory `rebuilt/` using `R CMD INSTALL --library="$PWD/rebuilt" refs/ashr_2.2-63.tar.gz`, and invoke `original_testthat.R expanded/ashr/tests/testthat CRAN-QUALIFICATION.json` with `$PWD/rebuilt` first in `R_LIBS_USER`. The runtime audit then compares that namespace to the deployed package. [Benchmark driver](../../../tools/literature/ashr/original_benchmarks.R) · [Original and packaged comparison](ORIGINAL-COMPARISON.json)
