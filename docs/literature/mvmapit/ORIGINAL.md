# Original univariate mvMAPIT

`mvmapit univariate-original` fits the marginal epistatic variance component for each focal variant against the background of all polymorphic variants. The command calls the exported `mvMAPIT::mvmapit` once for one trait. P242 used the package’s univariate MAPIT comparator. The project documentation cites version 2.0.3, which CRAN published in September 2023. The paper leaves the exact installed version unspecified. Release 2.0.4, published in February 2026, provides an additional version comparison. Both original R packages use GPL version 3 or later. [P242](https://doi.org/10.1016/j.ajhg.2025.07.004) · [Original project](https://github.com/lcrawlab/mvMAPIT) · [CRAN archive](https://cran.r-project.org/src/contrib/Archive/mvMAPIT/)

## Install and run

A working R installation, C++ and Fortran toolchains, BLAS/LAPACK and the R packages listed in the selected release's DESCRIPTION are required. On Windows, use Rtools matched to the R installation. Qualification used Linux and R 4.6.2. The installer checks the selected public source against its SHA-256 and loads the finished package in a fresh R process. Choose a new private library in a writable parent directory.

```sh
Rscript --vanilla tools/literature/mvmapit/runtime_install.R ./mvmapit-203 2.0.3
java -jar omicsmatic.jar mvmapit univariate-original \
    --genotypes genotypes.tsv --phenotypes phenotypes.tsv --trait height \
    --covariates age,PC1 --variants focal.txt --test normal \
    --r-library ./mvmapit-203 --version 2.0.3 --out height-mapit
```

For an existing installation, supply `--r-library DIR` or `MVMAPIT_R_LIBRARY`, or put the release on R’s library path. Use `--rscript PATH` or `MVMAPIT_RSCRIPT` to select the interpreter. R can resolve additional dependencies through `R_LIBS`. Install 2.0.4 to a separate directory and pass `--version 2.0.4`. A local set of verified tarballs can be supplied as the third installer argument. Offline mode requires previously installed dependencies for packages outside the archived source set. The restoration manifest records the exact GCS generation, SHA-256 and archive members. [Original source restoration manifest](ORIGINAL-REFERENCES.json)

## Inputs and outputs

The first header in the genotype TSV is `variant`. Other headers are unique sample IDs. Each row contains one variant ID and its finite genotype values. The phenotype TSV starts with `sample` and contains named numeric trait and covariate columns. Every genotype sample must appear exactly once in the phenotype table. The program aligns the two inputs by ID and writes analysis results in genotype-file order. `--variants` takes a plain text file with one unique focal ID per line. The complete polymorphic genotype background contributes even when only a subset is tested. The adapter maps each focal ID to its position after upstream removal of constant rows.

The default `--test normal` runs the original normal approximation. `--test davies` invokes the original two-sided mixture test, including the package’s saddlepoint fallback when its Davies algorithm reports a fault. `--test hybrid` starts with the normal test and recalibrates focal p-values at or below `--threshold` (default 0.05). `--accuracy` supplies the requested Davies error tolerance (default 1e-8). One core is the default. Increase `--cores` only after considering available working memory and the size of the source's dense sample matrices.

- `results.tsv` reports variant, trait, original p-value, PVE and a status. Constant, unrequested and unreportable rows have distinct statuses. A constant variant requested alongside polymorphic variants remains in the table. A request containing only constant focal variants fails.
- Version 2.0.4 also supplies `interaction_variance` (the source's VC field) and `normal_se` (its SE field). The variance-component fields in hybrid mode refer to the last Davies fit and can contain initialization values for untested rows. The Davies routine does not supply the normal standard error. Estimates can be negative because the source uses method of moments.
- `runtime.tsv` identifies the actual package, interpreter and numerical dependencies. `manifest.yaml` records input hashes, cohort dimensions, selected method and settings. `original.log` preserves the child process diagnostic. `WARNINGS.md` and `analysis-status.json` summarize any warnings or failures.

## Interpreting a skip or error

**SKIP3** means Rscript, the requested R package release or its dependencies could not load. Check `original.log`, restore the matching release, and retry in a new output directory. **FAIL2** indicates invalid inputs, a timeout, or an unsuccessful model fit. Check genotype and phenotype variation, full-rank covariates including the intercept, and the focal IDs. A bounded run may require a longer `--timeout-seconds`.

A constant phenotype can produce apparently finite p-values in the original program from numerical roundoff. The adapter rejects it before fitting. A constant or linearly dependent covariate can terminate the original C++ worker during inversion. The adapter checks the intercept-plus-covariate design before invoking the model. Warnings accompanying a completed result can identify undefined p-values, PVE, or a source approximation. Preserve them when interpreting the reported estimates.

The independent qualifier reads the original package’s simulated GWAS object, selects the same 40 samples and 19 polymorphic variants in both releases, inserts a constant row before focal variants, and compares direct and packaged values. Its input is a simulation distributed by the mvMAPIT authors. The P242 study reconstruction and its access limitations are documented separately. [Qualification driver](../../../tools/literature/mvmapit/runtime_qualify.py) · [Independent R calls](../../../tools/literature/mvmapit/runtime_reference.R)
