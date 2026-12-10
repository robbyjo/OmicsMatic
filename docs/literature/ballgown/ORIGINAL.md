# Original Ballgown expression and statistical tests

The two original operations load five StringTie/Ballgown CTAB files per sample into the Bioconductor R package. `expression-original` exports an expression matrix. `stattest-original` fits Ballgown's differential-expression model to those estimates. P223 identifies the HISAT2, StringTie and Ballgown RNA-seq workflow and uses Salmon counts with edgeR for differential expression. Its methods leave the Ballgown version and individual accessor unspecified. Version 2.36.0 was available in the publication-era Bioconductor 3.19 release. Version 2.46.0 is the Bioconductor 3.24 release. Both package sources have the Artistic-2.0 license. [P223](https://doi.org/10.1016/j.ajhg.2024.06.018) · [Bioconductor package](https://bioconductor.org/packages/ballgown/) · [source restoration manifest](ORIGINAL-REFERENCES.json)

## Set up a private R library

Install R and the Bioconductor dependencies appropriate for your source release and R installation. Ballgown 2.36.0 imports GenomeInfoDb. The 2.46.0 package requires R 4.6.0 or higher and imports Seqinfo. Both require Biobase, GenomicRanges, IRanges, S4Vectors, RColorBrewer, sva, limma and rtracklayer. Use an R library to which you have write access. For example, in an R installation configured for Bioconductor 3.24:

```r
if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
BiocManager::install(c("GenomicRanges", "IRanges", "S4Vectors", "RColorBrewer",
                       "sva", "limma", "rtracklayer", "Biobase", "Seqinfo"))
```

The installer verifies the upstream archive SHA-256, installs into a new directory, loads the requested version, and reads two included CTAB samples. Install a historical edition using a compatible R with its dependencies and a separate library. The validation host ran both original package releases on R 4.6.2. This checks the contemporaneous package on that R stack. P223's historical interpreter and dependency library are unknown.

```sh
python3 tools/literature/ballgown/runtime_install.py --version 2.46.0 --rscript /usr/bin/Rscript --download --prefix "$HOME/r-libs/ballgown-246"
python3 tools/literature/ballgown/runtime_install.py --version 2.36.0 --rscript /usr/bin/Rscript --archive ballgown_2.36.0.tar.gz --prefix "$HOME/r-libs/ballgown-236"
```

Use the exact-generation GCS restore commands and SHA-256 values in the source manifest for offline installations. Existing installations work with `--rscript` and `--r-library`. The corresponding defaults are `BALLGOWN_RSCRIPT` and `BALLGOWN_R_LIBRARY`; the CLI can also discover Rscript and Ballgown on the normal R paths.

## Prepare the input tables

Use a tab-separated manifest headed `sample` and `directory`. Each row declares one unique sample and one unique directory, absolute or relative to the manifest. Each directory must contain `t_data.ctab`, `e_data.ctab`, `i_data.ctab`, `e2t.ctab` and `i2t.ctab` from a common assembly. The adapter checks feature IDs, coordinates, transcript names and gene IDs, and exon/intron links across samples. It stages only those five files under unique private directory names. Output columns follow the manifest sample names and order. Source files stay unchanged. For a model, also provide a phenotype TSV headed `sample` with named covariates and one row per manifest label in any order.

| Feature | Expression measurements |
| --- | --- |
| transcript | FPKM, cov |
| gene | FPKM |
| exon | rcount, ucount, mrcount, cov, mcov, cov_sd, mcov_sd |
| intron | rcount, ucount, mrcount |

Gene expression uses the original length-weighted transcript aggregation over the gene's merged exons. The transcript, exon and intron exports retain the input numeric feature IDs. Gene matrix row IDs come from the original gene grouping.

```sh
java -jar omicsmatic.jar ballgown expression-original --samples samples.tsv --feature gene --measure FPKM --version 2.36.0 --r-library "$HOME/r-libs/ballgown-236" --out gene-expression
java -jar omicsmatic.jar ballgown stattest-original --samples samples.tsv --phenotypes phenotypes.tsv --covariate condition --reference control --adjust batch --feature transcript --measure FPKM --fold-change true --r-library "$HOME/r-libs/ballgown-246" --out condition-test
```

Inspect `expression.tsv` for the expression matrix or `stattest.tsv` for the original feature IDs, P values, FDR-adjusted Q values and any requested effect estimates. Each successful run records release, dimensions and model options in `settings.tsv`, and file sizes and SHA-256 checksums in `input-files.tsv`.

## Interpret a statistical test

The default model compares the declared categorical phenotype with optional adjustment variables and Ballgown's feature-dependent library-size adjustment. Set `--lib-adjust none` to omit library adjustment. Complete numeric adjustment columns enter as quantitative values; other columns enter as factors. The original categorical test requires at least two samples per group. `--type continuous --df 3` invokes the original natural-spline time-course model. If the number of distinct values is too small for the requested degrees of freedom, Ballgown warns and uses a categorical test.

`--log true` applies log2(expression+1). For a two-group model `--fold-change true` returns the original multiplicative estimate relative to the chosen reference. With `--log false`, the source returns a difference on the original scale. For three or more groups the source warns and reports the overall P and Q values. The raw exon variance columns are available for expression export only. Model output preserves the source's feature set and its handling of nonfinite P values. The optional `--min-transcript-fpkm-variance 1` retains transcripts with across-sample FPKM sample variance strictly above one, using the original genome subsetting method before the fit. The resulting gene aggregates, library-size covariate and multiple-testing denominator use the retained features. The cutoff and transcript counts before/after are recorded in `settings.tsv`. Omitting the option fits the full input. The measured Griffith Lab reference RNA workshop used this filter. P223 did not report it.

## Warnings and recovery

**SKIP3** means the selected interpreter or exact Ballgown package is unavailable. Inspect `WARNINGS.md` and `original.log`, install the version you requested into that interpreter's R library or supply the matching configuration, and retry in a new output directory. **FAIL2** identifies an invalid or incompatible input, a model error or an exceeded timeout. Check the named CTAB file, common assembly, phenotype IDs, replication and covariate values. A duplicated group adjustment produced the original LAPACK error “system is exactly singular” on the package example. Remove the redundant term or use a design where the tested phenotype varies independently of its adjustments. For expensive genuine fits, increase `--timeout-seconds`. Successful runs can still have scientific warnings. Check `WARNINGS.md` for omitted fold changes, categorical fallbacks or feature P values that could not be estimated.

The independent comparison runs original R directly on each source release's 20-sample simulated example and compares the normal CLI on the same values, including permuted phenotypes and repeated directory basenames. These controls check accessor and model semantics. The separate P223 study evidence records the availability of the paper's own data and the independent measured UHR/HBR benchmark.

## Comparison results

Each release passed 13 expression exports, eight statistical fits and seven expected failures or skips on the final packaged JAR. Across 21 result tables per release, 132,113 finite numbers agreed within comparison tolerance and four nonfinite entries matched. Twenty tables per edition were byte-identical. The continuous-time spline produced the largest absolute difference, 9.81 × 10⁻¹⁴, after the time covariate was serialized to a decimal TSV. The variance filter retained 96 of 100 transcripts and 90 of 93 genes. Both the computed feature IDs and the order of all 20 sample columns matched. [Ballgown 2.36.0 results](ORIGINAL-2.36.0.json) · [Ballgown 2.46.0 results](ORIGINAL-2.46.0.json) · [installer results](ORIGINAL-INSTALLER.json)
