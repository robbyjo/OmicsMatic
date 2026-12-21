# Estimating SNP heritability and polygenicity with GENESIS M2

Use `genesis-m2` for the univariate two-component model in [Zhang et al.](https://www.nature.com/articles/s41588-018-0193-x). It fits GWAS summary statistics to an external linkage disequilibrium (LD) panel in Java. The separate `genesis-tools` workflow concerns genetic relatedness.

**Before reporting a fit**, check `WARNINGS.md`, `qc.tsv` and the `converged` flag in `estimates.tsv`. A run with `--sensitivity-n` uses a single assumed sample size. To reproduce [Fu et al., R051](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256796/) obtain the actual sex- and trait-specific counts for each region. The published totals alone cannot establish them.

## Fit your own data

Replace `omicsmatic.jar` with your executable and use a fresh output directory. Both input tables are tab-delimited with headers. A `.gz` suffix denotes gzip.

```sh
java -Xmx4g -jar omicsmatic.jar genesis-m2 fit --stats stats.tsv --reference ld.tsv --markers 38231 --filter true --out fit --no-config --no-log
```

* Supply `SNP`, signed `Z` and positive effective `N` per summary row. Set `--markers` to the panel denominator M for the trait and region. K is the number of fitted rows after filtering and joining.
* In the LD file supply a unique canonical rsID in `SNP`, positive integer `CHR` and `BP`, positive `Nstar`, nonnegative `LD.score.correct`, exactly Nstar comma-separated rsIDs in `TaggingSNPs` and `HM3` equal to 1 for non-MHC HapMap3 membership or 0 otherwise. Use LD from the intended population and assembly. Keep self tags when present in the original panel.
* Filtering defaults off for `fit`. With `--filter true`, retain N ≥ 0.67 times its type-7 90th percentile, HM3 membership and Z² ≤ 80. The percentile uses all summary rows in the selected region. Supply the full distribution when N varies.
* The join is by rsID. Keep repeated summary IDs together, preserving their original order. All passing rows count toward K. A tag resolves to the last retained row for that rsID, matching the [original lookup](https://github.com/yandorazhang/GENESIS/blob/e4e6894d2e11ece6715d0572b0febceff1480f85/src/EM_EM.cpp). The score sum includes each focal row and its listed tags. Self tags contribute again. Unmatched tags add zero to this sum while Nstar retains its reference value.

The model uses Z/√N and sampling variance 1/N. A binomial count of nonzero effects among Nstar tags determines the normal variance through the corrected LD score. The algorithm starts at π = 0.01 with LD regression for variance initialization. The truncation cap starts at 10. Two Newton updates are used per EM step. `--max-iterations` defaults to 3000. This implementation covers the M2 fit with a fitted residual term on the observed scale. The three-component model, liability transformation and simulation plots are outside its scope.

| File | What to check |
| --- | --- |
| `estimates.tsv` | π is the estimated nonzero fraction, σ² the variance per nonzero effect and a the residual variance adjustment. The estimated count is Mπ and h² is Mπσ². Check their standard errors, log likelihood, effective dimension, AIC, BIC, iteration count and final cap. |
| `matrices.tsv` | Observed information, score product matrix J and sandwich covariance in π, σ², a order. Directional tag lists can yield asymmetric matrices. The h² standard error uses both cross terms. |
| `qc.tsv` | Regional counts, assumed N flag, sequential exclusions, tag coverage, initial parameters and retained rows. Add `--save-snps true` to write the exact fitting order in `snps.txt`. |

**Stop if the model did not converge.** Check matching, trait scale and boundary warnings before increasing the iteration limit. When the cap reaches 20, the original algorithm can report the prior parameters with a likelihood from a later step. Discard that fit. Negative sandwich variances yield missing standard errors. A missing file or insufficient overlap produces `SKIP3`. Restore the input and rerun. Invalid data or a singular fit produce `FAIL2`. Fix the indicated problem and choose a new directory. Neither error admits partial estimate tables.

## Check the R051 height analysis

Use [Fu’s study files](https://github.com/yufugen/DC_GWAS/tree/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/GENESIS_analysis). Place these two files in `refs` and verify their SHA-256 before loading RData.

| File | SHA-256 |
| --- | --- |
| `LDwindow1MB_cutoff0.1.RData` | `981447c6653befcbb8fd88bedd859c442c7be8555367e9237422241cd0245100` |
| `w_hm3.noMHC.snplist.RData` | `1fa5fe922c471634c709d045ff1d9606698cb20dda53313504c1cd48b5e733b9` |

Add the [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/PMC12256796.1.xml) and [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/mmc2.xlsx) to `refs`. In `raw` put `UKB_female.height.bgen.stats.gz` from [Zenodo 15125257](https://zenodo.org/records/15125257) and `UKB_male.height.bgen.stats.gz` from [Zenodo 15148429](https://zenodo.org/records/15148429). These CC BY 4.0 summary statistics are from Fu and colleagues. [slices.py](../../tools/literature/genesism2/slices.py) verifies the originals and projects five columns for matching panel IDs, retaining order and duplicates. Each file has 18,116,736 input rows and 1,109,075 projected rows. This projection preserves the sample-size filter for these constant-N checks.

Run from the repository root with Python 3.11+ and base R for the [one-time panel export](../../tools/literature/genesism2/reference.R). The model itself runs without R. If R is unavailable, supply already exported tables and skip the independent R comparison.

```sh
Rscript --vanilla tools/literature/genesism2/reference.R refs panel
python -B tools/literature/genesism2/slices.py --raw raw --panel panel --out slices
mkdir fits
java -Xmx4g -jar omicsmatic.jar genesis-m2 r051 --stats slices/female.height.genesis.tsv.gz --reference panel/X.tsv --panel X --sensitivity-n 184213 --save-snps true --out fits/female-X --no-config --no-log
java -Xmx4g -jar omicsmatic.jar genesis-m2 r051 --stats slices/male.height.genesis.tsv.gz --reference panel/X.tsv --panel X --sensitivity-n 158744 --save-snps true --out fits/male-X --no-config --no-log
java -Xmx4g -jar omicsmatic.jar genesis-m2 r051 --stats slices/female.height.genesis.tsv.gz --reference panel/autosome.tsv --panel autosome --sensitivity-n 184213 --save-snps true --out fits/female-autosome --no-config --no-log
java -Xmx4g -jar omicsmatic.jar genesis-m2 r051 --stats slices/male.height.genesis.tsv.gz --reference panel/autosome.tsv --panel autosome --sensitivity-n 158744 --save-snps true --out fits/male-autosome --no-config --no-log
python -B tools/literature/genesism2/study.py --refs refs --fits fits --out study
```

The study mode sets Z = BETA/SE, filters by default and uses M = 1,070,777 for chromosomes 1–22 or 38,231 for X. Use BOLT chromosome 23 for all X rows. For regional N, intersect each trait inclusion list with the appropriate autosome, non-PAR or pseudoautosomal (PAR) sample list. Replace the sensitivity option with `--n-autosome N` or both `--n-nonpar N1 --n-par N2`. Supply the original `IS_PAR` field as `yes` or `no` when available. In its absence the study reference assigns 23 to non-PAR and 25 to PAR for matched rows. Unmatched X rows require that field when the two counts differ.

| Height analysis | Retained K | Fitted h² with Table S2 totals | Published h² |
| --- | ---: | ---: | ---: |
| Female, X | 38,111 | 0.022026 | 0.0220 |
| Male, X | 38,092 | 0.035821 | 0.0358 |
| Female, autosomes | 1,065,174 | 0.556196 | 0.556 |
| Male, autosomes | 1,066,247 | 0.567975 | 0.568 |

[study.py](../../tools/literature/genesism2/study.py) checks 192 published sex-specific estimates for 48 traits and 96 sex-combined pairs. Table S3 uses percentages and Tables S4 and S5 use fractions. The four h² estimates above agree at the paper’s precision. Some underlying parameters and standard errors differ. Inspect all 24 differences in `study/comparison.tsv`. Only height was refitted.

## Compare against the original software

Use [Zhang GENESIS 1.0](https://github.com/yandorazhang/GENESIS/tree/e4e6894d2e11ece6715d0572b0febceff1480f85) with Rcpp, RcppArmadillo, doParallel and foreach. The study does not pin a specific GENESIS build. [oracle.R](../../tools/literature/genesism2/oracle.R) binds the study’s data objects to the original fit. It can also load the original R sources and compiled exports by appending the source directory and shared library path to each R command. For the Windows validation we used R 4.6.1, the linked source, Rtools45, OpenMP and the compiler definition `-DPI=M_PI`.

```sh
mkdir oracle
Rscript --vanilla tools/literature/genesism2/oracle.R refs slices/female.height.genesis.tsv.gz X 184213 oracle/female-X
Rscript --vanilla tools/literature/genesism2/oracle.R refs slices/male.height.genesis.tsv.gz X 158744 oracle/male-X
Rscript --vanilla tools/literature/genesism2/oracle.R refs slices/female.height.genesis.tsv.gz autosome 184213 oracle/female-autosome
Rscript --vanilla tools/literature/genesism2/oracle.R refs slices/male.height.genesis.tsv.gz autosome 158744 oracle/male-autosome
python -B tools/literature/genesism2/compare.py --oracle oracle --java fits --out comparison.json
```

The [software comparison](../../tools/literature/genesism2/compare.py) requires identical fitting order including repeats, identical M, K and final cap, and finite results. It compares 52 numerical fields, four derived AIC values and 108 matrix entries across four runs with a relative tolerance of 10⁻⁶. This checks the implementation on the same inputs. The separate paper comparison records differences without assuming regional sample counts.
