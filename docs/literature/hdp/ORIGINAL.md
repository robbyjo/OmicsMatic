# Original HDP software qualification

The original `nicolaroberts/hdp` package represents each catalog as categorical observations at a node in a Dirichlet-process hierarchy. The sampler retains clusters for each draw; `hdp_extract_components` merges them into components across draws and chains. The qualification covers both steps and independently checks the exported posterior summaries. [Original source and examples](https://github.com/nicolaroberts/hdp/tree/c78989b537a3b1c677a10df6c23725dca10bdac5)

## Compared data and results

| Source and operation | Catalogs × channels | Retained draws | Inferred components |
|---|---:|---:|---:|
| Package mutation catalogs, fresh de novo fit | 300 × 96 | 2 chains × 6 | 6 |
| Eight catalogs from each cancer type, two illustrative priors | 24 × 96 | 2 × 6 | 6 |
| Published `mut_example_multi`, extract all archived chains | 300 × 96 | 4 × 50 | 10 |
| Published `luad_multi`, extract all prior-conditioned lung chains | 100 × 96 | 4 × 50 | 8 |
| First archived `mut_example_multi` chain | 300 × 96 | 1 × 50 | 11 |
| Repeat fresh de novo sampling with an independent held-out input state | 300 × 96 | 2 × 6 | 6 |

The three original groups are lung adenocarcinoma, ovarian cancer and melanoma. The package’s source builds the 96-channel catalogs from the SomaticCancerAlterations resource. The short fresh chains test seeded software agreement. The archived runs carry the original sampler settings. The inferred-component counts exclude the unassigned component, which remains present in every exported tensor. [Original data preparation](https://github.com/nicolaroberts/hdp/blob/c78989b537a3b1c677a10df6c23725dca10bdac5/data-raw/somatic_cancer_alterations_example.R)

For each case the comparator checked every per-draw category and node count, the ordered identifiers, valid draws, posterior means and 95% highest posterior density limits. It also checked original settings, concentrations, cluster counts and every iteration log density. For example, the full published de novo case matched all 211,200 category counts, 668,800 node counts and 60,000 iteration log densities. Across the six cases, the largest absolute difference in any reported mean or HPD endpoint was below 5 × 10⁻¹⁶. Text export of log densities introduces rounding at roughly 5.24 × 10⁻¹⁰ or less. Replaying the held-out state also matched the original saved histories exactly before extraction. [All six comparisons and boundary results](ORIGINAL-COMPARISON.json)

The original warns about single-chain extraction. With four observed rows of two items each, a literal original `hdp_setdata` call retained four of eight observations because R simplified equal-length vectors to a matrix. The adapter verified all eight observations in each sampled chain. A second control supplied two priors with equal rounded totals. The historical original stored two of ten requested pseudo-observations. The adapter stopped with exit 2. Review prior weights or use an independently verified original saved state. Combining chains with different observed multisets also returned exit 2. [Comparison program](../../../tools/literature/hdp/original_qualify.py)

## Runtime and recovery

Qualification used version 0.1.5 at commit `c78989b537a3b1c677a10df6c23725dca10bdac5`. The original license contains Genome Research Ltd.’s GPLv3 notice and the inherited Yee Whye Teh research/education notice. The upstream source and dependency notices belong with a restored installation. [Original license](https://github.com/nicolaroberts/hdp/blob/c78989b537a3b1c677a10df6c23725dca10bdac5/LICENSE)

The recorded source archive is 2,571,467 bytes, SHA-256 `539264b011ab30be1364faac904051d3b30a31fff1397b59719f86cb5d3a2b63`. Verify it and the CRAN archive hashes before installation. R 4.6.2 handled de novo fits and existing posterior objects. Fresh prior fits used R 4.0.5 because the original prior constructor’s matrix class check raises an error on current R. The adapter returns exit 3 there and names a compatible R version. [Runtime versions, files, source URLs and checksums](ORIGINAL-RUNTIME.json)

Install into a dedicated R library for each interpreter. Expose that interpreter’s bin directory in `PATH`, set `R_LIBS_USER` to the new library and install any missing pinned dependencies there with `R CMD INSTALL -l "$R_LIBS_USER" PACKAGE.tar.gz`. The observed dependency order is class and cluster when required, SnowballC, clue, lsa, then flexclust. Matrix and coda came from the corresponding existing R installation. A recursive check of Depends, Imports and LinkingTo also found lattice 0.22-9, modeltools 0.2-24 and MASS 7.3-65 on R 4.6.2. On R 4.0.5 it found lattice 0.20-45 and modeltools 0.2-23. Restore missing modeltools, lattice and other R-distributed dependencies before installing flexclust. The remaining transitive dependencies were base R packages. Extract the checksum-verified upstream archive. For the original hdp package only, point `R_MAKEVARS_USER` to the lines below and run `R CMD INSTALL --preclean -l "$R_LIBS_USER" /path/to/extracted/hdp`. The modern GCC linker needs common-symbol linking for the original shared DEBUG variable. R 4.6 additionally requires the public name of R’s deallocator.

```make
PKG_CFLAGS = -fcommon
PKG_CPPFLAGS = -DFree=R_Free
```

For R 4.0.5 use only the first line. A clean replay writes genuine per-catalog posterior products to the supplied private working directory and a compact aggregate receipt to the specified output file.

```sh
python3 tools/literature/hdp/original_qualify.py \
  --work /private/new-hdp-qualification --jar /path/to/omicsmatic.jar \
  --rscript /usr/bin/Rscript --r-library /private/hdp/current-library \
  --legacy-rscript /private/R-4.0.5/bin/Rscript --legacy-library /private/hdp/r40-library \
  --out /private/ORIGINAL-COMPARISON.json
```

Six reusable original reference files, comprising simulated examples, their source and the license, have verified immutable GCS generations with full readback. The full upstream archive, including the published human catalogs, is reproducible from its pinned source URL. The authorized host retains original human inputs, direct clustered objects and corresponding computed results in `~/omicsmatic-private/analyses/hdp-20261206/original-tcga-example/`, with a private per-file checksum manifest. The official lung posterior is already sampled under its original priors. Re-extracting that object requires its ordered category and node labels. [Reference restoration commands](ORIGINAL-REFERENCES.json)
