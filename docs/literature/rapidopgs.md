# RapidoPGS-single for polygenic score weights

Use `rapidopgs plink` with aligned PLINK statistics and frequencies for the [R048 shaPRS comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179256/). Use `rapidopgs single` with a harmonized TSV. Both fit one causal variant or a null model per linkage disequilibrium (LD) block. The weights are the reported effects multiplied by each variant’s posterior inclusion probability (PPI).

**Check before scoring.** Confirm the genome build, block coverage, allele coding and sample size. Review `WARNINGS.md`, `exclusions.tsv` and `analysis-status.json`. The package’s hg38 map has 1,336 single positions. It matched only 15 of 100,000 variants in the bundled hg38 example. The hg19 map matched all 100,000 in its separate example. Use an appropriate validated block file when coverage is inadequate. No lift-over, strand inference or allele realignment is performed.

## Run the study workflow

Use a new output directory for each command. Replace `omicsmatic.jar` with your executable JAR. Use the [2.3.2 source archive](https://cran.r-project.org/src/contrib/RapidoPGS_2.3.2.tar.gz) or the [2.3.0 archive](https://cran.r-project.org/src/contrib/Archive/RapidoPGS/RapidoPGS_2.3.0.tar.gz). The optional exporter checks the source archive, data member and normalized map. It requires base R on PATH or an explicit `--rscript PATH`. If you already have assigned blocks or a map, all fitting and scoring below runs in Java.

```sh
java -jar omicsmatic.jar rapidopgs blocks --archive RapidoPGS_2.3.2.tar.gz --build hg19 --out hg19 --no-config --no-log
java -jar omicsmatic.jar rapidopgs plink --assoc A.qassoc --freq panel.frq --blocks hg19/blocks.tsv --n 13302 --out model --no-config --no-log
java -jar omicsmatic.jar genotype-score --bfile panel --weights model/weights.tsv --genome-build GRCh37 --missing error --out scores --no-config
```

The [authors’ wrapper](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/main/R/RapidoPGS_PLINK.R#L37-L87) joins on all common fields. Supply unique SNPs in whitespace-delimited files. Association rows require `CHR SNP BP BETA SE P`. An `OR` column selects case-control mode and replaces BETA with log(OR). A standard association file without SE is insufficient. The frequency table needs `CHR SNP A1 A2 MAF`. Effects must refer to A1. The join maps A1 to ALT, A2 to REF and MAF to ALT_FREQ. These are scoring conventions. Verify allele orientation against the source panel. Reconcile unmatched rows and conflicting fields before relying on a score.

Use the correct study N for each run. The [simulation driver](https://github.com/mkelcb/shaprs-paper/blob/c6d0aa25a0a0261eed9b13392d8e553fdd69948b/revisions_ajhg/bash/shaPRS_revisionSim2_AJHG.sh#L1137-L1253) uses the single model without an LD matrix and uses a combined N for some comparisons. The example N of 13,302 comes from the public phenotype A example. For an external [PLINK sum](https://www.cog-genomics.org/plink/1.9/score), use `plink --bfile panel --score model/plink.score 1 2 3 sum --out scored`. Check missing-genotype handling separately. The validation panel has complete calls.

## Aligned data and prior scale

```sh
java -jar omicsmatic.jar rapidopgs single --input direct.tsv --trait quant --n-column N --out quant --no-config --no-log
java -jar omicsmatic.jar rapidopgs single --input direct.tsv --trait cc --pi 0.03 --sd-prior 0.18 --filter 4 --out top --no-config --no-log
java -jar omicsmatic.jar rapidopgs prior --input direct.tsv --h2 0.3 --pi 0.02 --n-column N --out prior --no-config --no-log
```

* Supply tab-separated `SNPID CHR BP REF ALT BETA SE`, plus `ALT_FREQ` for quantitative traits. An absent SNPID column becomes CHR:BP. Use unprefixed CHR and one-based BP. Supply `ld.block` or pass `--blocks` with tab-separated `CHR START END`, chromosome names such as chr1, and inclusive endpoints. The last overlapping row wins. Use `--build hg38` for hg38. Unassigned variants are omitted.
* Quantitative fits require `--n` or `--n-column`. An input column named N takes precedence over a scalar in the R function. Rename that column to force the scalar. A missing per-row N excludes only that observation from the outcome scale estimate. The model still scores the variant. At least one usable N must remain at each fit.
* The quantitative prior SD defaults to 0.15 times estimated outcome SD. Upstream fixes quantitative pi at 0.0001 even if you pass another value. The Java command warns about this. Case-control fits use log odds ratios, omit zero SE and default to SD 0.2 and pi 0.0001. The separate prior estimator uses the first occurrence of each SNPID, positive SE, N, heritability and pi.
* A filter retains strictly larger PPIs. For case-control fits a positive integer instead selects that many largest absolute weights in descending order. Ties retain input order. By default the model refits the selected rows, including re-estimating the quantitative scale. Use `--recalc false` to keep first-pass weights.

Inspect initial and final PPI, block, effect and weight in `posteriors.tsv`. Missing or duplicate score IDs or missing ALT withhold both exports. Missing REF or identical alleles withhold `weights.tsv`. Check the alleles even when the three-column, headerless `plink.score` is available.

**SKIP3** means an input or runtime is unavailable. Restore the named file or install R only if using the exporter. **FAIL2** means the inputs, options or computation need correction. Read the error before retrying in a fresh directory. Neither outcome yields usable scores.

## Reproduce the comparisons

The [comparison script](../../tools/literature/rapidopgs/compare.py) checks archive hashes before running the original R functions and the paper wrapper. Supply Python 3.11+, R with data.table and GenomicRanges, Java and PLINK 1.9. Put the three RapidoPGS archives (2.2.0, 2.3.0, 2.3.2) in `refs` under their original names. Save the linked wrapper as `paper-RapidoPGS_PLINK.R`. Save [phenotype A](https://github.com/mkelcb/shaprs/blob/db1f068ae42b22fd576b98c2e66995d69cd4adf3/inst/extdata/phenoA_sumstats) and [phenotype B](https://github.com/mkelcb/shaprs/blob/db1f068ae42b22fd576b98c2e66995d69cd4adf3/inst/extdata/phenoB_sumstats) as `shaprs-phenoA_sumstats` and `shaprs-phenoB_sumstats`. Use the raw files.

```sh
python -B tools/literature/rapidopgs/compare.py --refs refs --jar omicsmatic.jar --plink /path/to/plink --out check.json
```

The 2.3.0 and 2.3.2 controls cover both bundled data sets, the shared hg19 endpoint, filtering, per-row N and four wrapper runs. Each wrapper run compares seven effects and 48 sample scores. Both source tables use placeholder frequencies. The [panel generator](../../tools/literature/rapidopgs/panel.py) supplies synthetic genotypes and frequencies, swaps some BIM allele orders and adds unmatched rows. The 2.2.0 checks use preassigned blocks only. The paper’s exact package release is unresolved. The checks do not reproduce its simulation outcomes, evaluate the multi-variant LD model or test the optional reference alignment path.
