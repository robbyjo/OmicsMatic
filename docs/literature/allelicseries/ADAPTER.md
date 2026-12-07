# AllelicSeries original R workflows

Use `allelic-series original-summary` to run the original COAST-SS coding-variant allelic series test for one gene. It estimates category-specific and weighted burden effects and combines the two burden tests with allelic SKAT. `original-genotype` runs COAST directly on individual genotypes. `original-sumstats` produces variant estimates and LD from measured genotypes and a phenotype. Those outputs feed either the original or native summary test. [P204](https://doi.org/10.1016/j.ajhg.2025.09.012) · [Original COAST-SS vignette](https://cran.r-project.org/web/packages/AllelicSeries/vignettes/coast_ss.html) · [Native summary test](NATIVE.md)

The release identified in P204 is “1.1.2.” The source archive numbered 0.1.1.2 is a candidate for that build. The project also supports 0.1.1.5, released in April 2025. Both versions are BSD-3-Clause. The output records the exact R package version and runtime dependencies used. [Historical package](https://cran.r-project.org/src/contrib/Archive/AllelicSeries/AllelicSeries_0.1.1.2.tar.gz) · [CRAN release](https://cran.r-project.org/package=AllelicSeries)

## Summary statistics and LD

```sh
java -jar omicsmatic.jar allelic-series original-summary \
  --input gene.tsv --ld gene-ld.tsv --release 0.1.1.2 --r-library RLIB --out gene-coastss
```

Supply one row per variant with a distinct `id`, integer annotation `anno`, signed effect estimate `beta`, positive standard error `se`, and optionally the frequency `maf`. The usual coding categories are 1 (benign missense), 2 (deleterious missense) and 3 (protein truncating). Additional annotation schemes use one weight per category. The package shifts zero-based annotations when it sees zero. Preserve allele orientation across beta, MAF and LD. An LD file has the header `id` followed by all variant IDs, and the first cell of each row identifies its variant. The adapter aligns both axes with the input's IDs and validates a symmetric unit-diagonal correlation matrix.

Omitting LD passes the original identity-matrix assumption and its warning through to the user. Omitting the MAF column invokes the source's unweighted-by-frequency behavior. An allele frequency above one half is forwarded as supplied, with a warning to check the counted allele. The source screens LD for nonpositive or very small eigenvalues and uses its regularization parameter when needed. The output preserves source warnings and missing individual component P values when the original omnibus test remains estimable. [Original v0.1.1.5 source](https://github.com/cran/AllelicSeries/blob/0.1.1.5/R/allelic_series_sumstats.R)

| Option | Original argument and interpretation |
| --- | --- |
| `--weights 1,2,3` | Annotation class weights. Supply zero for a class to give it zero weight in the weighted test. |
| `--lambda 1,1,1` | Inflation factors for baseline burden, weighted sum burden and allelic SKAT. The source resets factors below one to one. |
| `--pval-weights 0.25,0.25,0.5` | Relative weights of the three component P values in the omnibus summary-statistic test. |
| `--eps 1` | Positive diagonal regularization parameter when the source's LD check calls for it. |

## Individual genotypes and phenotypes

```sh
java -jar omicsmatic.jar allelic-series original-genotype \
  --annotations variants.tsv --genotypes genotypes.tsv --phenotypes trait.tsv \
  --covariates covariates.tsv --seed 204 --release 0.1.1.5 --r-library RLIB --out full
java -jar omicsmatic.jar allelic-series original-sumstats \
  --annotations variants.tsv --genotypes genotypes.tsv --phenotypes trait.tsv \
  --covariates covariates.tsv --release 0.1.1.5 --r-library RLIB --out estimates
java -jar omicsmatic.jar allelic-series original-summary \
  --input estimates/sumstats.tsv --ld estimates/ld.tsv --release 0.1.1.5 --r-library RLIB --out summary
```

The annotations TSV contains `id` and `anno`. The genotype matrix uses sample `id` followed by one column per variant. Dosages count the declared allele on the diploid scale [0,2]. The phenotype TSV contains sample `id` and `pheno`. The optional covariate matrix has sample `id` and separately named numeric columns. All supplied sample axes must match, as must the annotation and genotype-variant axes. The adapter aligns by ID and rejects duplicate IDs, missing required values and nonmatching sets. Rows with incomplete observations or monomorphic variants can give undefined estimates or LD. Prepare and document the intended cohort and variant filters before running.

Both genotype-based operations accept `--binary true` for a phenotype coded 0 and 1. For quantitative phenotypes the original COAST and CalcSumstats procedures apply their own transformations. COAST's `--apply-int false` disables its inverse-normal transformation. `--add-intercept` is available in 0.1.1.5. Explicitly supplying the desired intercept in the covariate table permits a consistent design across both versions. A request for an unsupported version-specific option yields a clear **SKIP3**.

Genotype COAST accepts `--score-test`, `--min-mac`, `--ptv-anno`, `--include-skato-all`, `--include-skato-ptv`, `--weights`, `--pval-weights` and `--omni-only`. Booleans use `true` or `false`. The original genotype code includes class counts, indicator burdens, maximum and sum burden tests and allelic SKAT. Optional standard SKAT-O tests change the number of omnibus components and the corresponding p-value weight vector. The separate summary-statistic test uses its three specified components. [Genotype COAST vignette](https://cran.r-project.org/web/packages/AllelicSeries/vignettes/coast.html)

## Outputs and recovery

`pvalues.tsv` preserves the original test names, types, order and P values. `betas.tsv` preserves the original burden coefficient rows and standard errors. The source's repeated test labels remain in order. `counts.tsv` contains the original genotype category counts. `--omni-only true` writes the source's scalar result as one labelled P value. `original/fit.rds` contains the complete original return object. CalcSumstats writes `sumstats.tsv` (`id,anno,beta,se,maf,p`), `ld.tsv` and `original/sumstats.rds`.

Select `--rscript`, `--r-library`, `--release` and optionally a nonnegative `--seed` or `--timeout-seconds`. Without an explicit library, the process inherits `R_LIBS_USER` or checks its managed user-local directories for the requested release. To install the historical CRAN build, install the package's compiled dependencies, then use `R CMD INSTALL -l RLIB AllelicSeries_0.1.1.2.tar.gz`. The release requires an R installation with a working C++ compiler for source builds. [Source and dependency list](https://cran.r-project.org/package=AllelicSeries)

**Read `WARNINGS.md` and stderr before using results.** SKIP3 identifies a missing input, R/package dependency or incompatible release and names the remedy. FAIL2 identifies invalid data, process failure, absent scientific products or an unreportable omnibus test. Check the source log, sample and variant alignment, effective allele counts, annotations and phenotype model. Partial original R objects are retained under `diagnostic-original` when available. Each run requires a fresh output directory. `analysis-status.json` and `manifest.yaml` record the result, options, release and artifact hashes.

## Measured human LDLR expression

The GEUVADIS comparison paired LDLR expression with Phase 3 1000 Genomes genotypes for 445 participants in five populations. The model includes an intercept, sex and four population indicators. Within the GRCh37 LDLR interval, 441 observed biallelic SNPs had counted-allele frequency at most 5%. Ensembl VEP annotation on the canonical LDLR transcript identified five benign and four possibly or probably damaging missense substitutions. No truncating variant met these criteria. [GEUVADIS expression matrix](https://zenodo.org/records/15596289) · [1000 Genomes Phase 3 release](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/) · [Ensembl VEP](https://grch37.rest.ensembl.org/documentation/info/vep_region_post)

For each original R release, all 174 numerical fields agreed with a direct R invocation after deliberately reversing the order of the keyed phenotype and covariate inputs. These checks cover the 9 × 9 LD matrix, single-variant effects, genotype counts, burden estimates and component P values. Native summary P values differed from the originals by at most 1.12 × 10⁻¹⁶, and the maximum absolute difference among the burden coefficients and standard errors was 3.56 × 10⁻¹⁵. The individual-level and summary omnibus P values were both 1. The absence of a truncating variant triggered the original missing-category warning. This independent molecular phenotype assesses the software on measured human data. The separate study record covers P204's lipid analyses. [Human comparisons](ADAPTER-HUMAN.json) · [P204 study record](PAPERS.md)

When filtering leaves no nonzero variant class, the original can emit a warning followed by an R model error. Check the counted alleles and the requested minimum minor allele count, then rerun on input with an estimable class. The packaged diagnostics also exercise the identity-LD assumption, original omnibus-only output, missing dependencies, mismatched sample and variant IDs, and binary coding. [Diagnostic results](ADAPTER-DIAGNOSTICS.json)

Each public reference record contains its size, SHA-256 and an exact-generation restoration command. Compare the restored SHA-256 before regenerating the benchmark. The matched participant data and model objects are retained on the authorized analysis host. [Reference sources and restoration commands](ADAPTER-REFERENCES.json) · [Private readback totals](ADAPTER-HUMAN-RETENTION.json)
