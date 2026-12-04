# CAUSE Mendelian randomization

`cause-mr` fits CAUSE 1.2.0 to paired GWAS effect estimates. It estimates nuisance parameters, including correlation between the two studies’ errors, and compares null, sharing and causal models. Java can clump candidate variants against a PLINK BED panel, independently recalculate the paired ELPD comparison and replay statistics from published tables. [Original CAUSE release](https://github.com/jean997/cause/tree/8d86fc8e9a4509feec84b60b03a3048fe7562c4c) · [Authors’ worked example](https://jean997.github.io/cause/ldl_cad.html)

## Fit new data

For each trait, supply a tab-separated file with `snp`, `beta_hat`, `se`, `A1` and `A2`. The effect is relative to A1. Original CAUSE aligns alleles and filters the two studies. Alternatively, use `--merged` with a trusted CAUSE RDS or a plain or gzipped TSV containing `snp, beta_hat_1, seb1, beta_hat_2, seb2`. A merged table must already express both effects relative to the same allele. Use unique SNP IDs and positive standard errors.

```sh
java -jar omicsmatic.jar cause-mr --exposure trait.tsv --outcome dcm.tsv \
  --ld-reference /references/EUR --ld-kb 10000 --ld-r2 0.0005 \
  --p-threshold 0.001 --nuisance-count 1000000 --seed 100 --out dcm-fit
```

The LD prefix names the shared stem of the BED, BIM and FAM files. The command uses two-sided exposure P values strictly below the threshold. With `--variants`, supply a previously clumped, direction-specific list of SNP IDs, one per line without a header. The command records the input hashes and reports model variants and excluded clump candidates. An explicit `--nuisance-variants` list replaces random sampling. The default requests one million variants. For a smaller GWAS, select the count or list deliberately.

```sh
java -jar omicsmatic.jar cause-mr --merged harmonized.tsv.gz --direction reverse \
  --variants reverse-clumped-ids.txt --q-beta 2,10,100 \
  --p-threshold 0.001 --nuisance-count 1000000 --out reverse-fit
```

Reversing direction swaps both effect estimates and standard errors before candidate selection and nuisance fitting. Each requested Beta(1, b) prior on the shared fraction q uses the same estimated nuisance parameters and seed. `results/posterior.tsv` reports posterior medians and 95% intervals for each fitted parameter. `variants.tsv` includes pointwise ELPD differences, model-specific shared-factor probabilities and Pareto k diagnostics. `elpd.tsv` contains the three original comparisons per prior. The fit RDS files retain the full grids. `nuisance-variants.txt`, `mixture.tsv`, `run.tsv` and `session.txt` record the model inputs and runtime.

## Replay a published comparison in Java

```sh
java -jar omicsmatic.jar cause-mr --replay comparisons.tsv --out paper-replay
```

Each row needs `id`, `model1`, `model2` and either `z` or both `delta_elpd` and `se_delta_elpd`. When all three statistics are supplied the command checks their consistency. Delta is model 1 minus model 2. For sharing minus causal the one-sided P value is Φ(z). For causal minus sharing it is Φ(−z). Null-model rows retain their Z scores and receive `NA` in the causal-over-sharing P column.

| Study | Model choices and released results |
| --- | --- |
| Dilated cardiomyopathy, P088 | After discovery and MR-Egger screening, the authors used one million nuisance markers and pruned candidates at P < 0.001, r² < 0.0005 over 10 Mb. Java reproduced all six one-sided P values in Supplementary Table 29 from the authors’ **causal-minus-sharing** Z scores. [Paper](https://doi.org/10.1038/s41588-024-01975-5) · [Authors’ pipeline](https://github.com/seanjosephjurgens/MR_pipeline_sjj/blob/af873188faf02a3db741eda27e8ff27a8176380e/MR_run_v2.R) |
| Depression and gastrointestinal disease, P131 | The authors tested both directions at three q priors using P < 0.001 and r² < 0.01 with a European Phase 3 reference. Extended Data Fig. 2 supplies 18 comparisons. All 18 Z scores were checked from ELPD differences and standard errors. The clumping window is unspecified. The authors caution that correlated pleiotropy may inflate the evidence. [Paper](https://doi.org/10.1038/s41588-026-02735-3) |

The study comparisons use the released statistics. The original study-level GWAS fits and biological conclusions remain unverified. [Reviewed paper uses](literature/cause-studies/SOURCE-ROLES.json)

## Warnings and recovery

- **Exit 3 means the fit was skipped.** Supply an Rscript installation with CAUSE 1.2.0 and **loo 2.4.1**. The original CAUSE release failed during model comparison with loo 2.10.1 in both benchmark directions. Native paper-table replay runs without R.
- **Exit 2 means the analysis failed.** Consult `WARNINGS.md` and the named stage logs. Correct malformed inputs, absent SNPs or nonconverged nuisance parameters before retrying in a new output directory. Failed runs withhold result tables.
- **Review original warnings and the LD exclusions before interpreting estimates.** The wrapper surfaces CAUSE warnings on stderr and in `WARNINGS.md`. A validation run with 20,000 nuisance markers triggered the authors’ small-sample warning. A significant model comparison quantifies evidence relative to the sharing model under the chosen variant set and prior.

## Runtime and independent validation

The validated Linux installation uses R 4.6.2 and a private library at `$HOME/.local/opt/omicsmatic/cause/1.2.0/library` with a sibling `loo-2.4.1` directory. `--r-library` selects another installation. A standard R library containing the two qualified package versions also works. Restore a private installation with the original GPL CAUSE release and archived loo source. Match the remaining dependencies to the recorded versions, and check `packageVersion("cause")` and `packageVersion("loo")` in that same R process. [Dependency versions](literature/cause-studies/PACKAGE-LOCK.tsv) · [CAUSE tarball](https://codeload.github.com/jean997/cause/tar.gz/8d86fc8e9a4509feec84b60b03a3048fe7562c4c) · [loo 2.4.1 source](https://cran.r-project.org/src/contrib/Archive/loo/loo_2.4.1.tar.gz)

For a new private Linux installation with R and a C++ toolchain, run the following in a temporary download directory. The package library stays outside the checkout.

```sh
private="$HOME/.local/opt/omicsmatic/cause/1.2.0"
mkdir -p "$private/library" "$private/loo-2.4.1"
export R_LIBS_USER="$private/loo-2.4.1:$private/library"
curl -fL https://cran.r-project.org/src/contrib/Archive/loo/loo_2.4.1.tar.gz -o loo_2.4.1.tar.gz
curl -fL https://codeload.github.com/jean997/cause/tar.gz/8d86fc8e9a4509feec84b60b03a3048fe7562c4c -o cause-1.2.0.tar.gz
echo 'bc21fb6b4a93a7e95ee1be57e4e787d731895fb8b4743c26b30b43adee475b50  loo_2.4.1.tar.gz' | sha256sum -c -
echo '931c1f8bbdcb27557deb5e56cee1432334ad718269b430fd76e0183a646fed50  cause-1.2.0.tar.gz' | sha256sum -c -
Rscript --vanilla -e 'p <- c("Rcpp","RcppParallel","mixsqp","numDeriv","ashr","dplyr","ggplot2","scales","gridExtra","matrixStats","purrr","tidyr","intervals","readr","checkmate"); missing <- p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]; if(length(missing)) install.packages(missing,lib=commandArgs(TRUE)[1],repos="https://cloud.r-project.org")' "$private/library"
R CMD INSTALL --library="$private/loo-2.4.1" loo_2.4.1.tar.gz
R CMD INSTALL --library="$private/library" cause-1.2.0.tar.gz
Rscript --vanilla -e 'library(cause); stopifnot(as.character(packageVersion("cause"))=="1.2.0", as.character(packageVersion("loo"))=="2.4.1")'
```

The packaged command and direct CAUSE calls use the authors’ LDL/CAD summary statistics. The comparison checks fitted SNPs, nuisance mixtures, complete marginal and joint posterior grids, ELPD tables, per-variant contributions, Pareto k diagnostics and directional P values. A separate clumping comparison uses a matched European chromosome 22 panel, deliberately reverses and complements alleles, and compares selected IDs with PLINK 2. The panel comparison’s 250-kb window is a test setting. [Qualification](literature/cause-studies/QUALIFICATION.json) · [Reference objects](literature/cause-studies/REFERENCE-GCS.json) · [Reproduce the comparisons](literature/cause-studies/reproduce.md)
