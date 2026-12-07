# Gene-mask combinations and reported-association scans

The two native commands read a single TSV or a manifest of phenotype tables, including files compressed as `.gz`. The published four-column layout is `CHR GENE pval mask` with tab separators. The original R output with `CHR GENE Group Pval` and the other runtime columns is also supported. A result is grouped by phenotype, chromosome and gene. Gene symbols on different chromosomes stay separate. [Released tables](https://doi.org/10.5281/zenodo.17292561) · [Meta-SAIGE v1.0](https://doi.org/10.5281/zenodo.17292443)

```sh
java -jar omicsmatic.jar meta-saige scan-results --tables phenotypes.tsv --out significant
java -jar omicsmatic.jar meta-saige combine-masks --input meta_153_all.txt --phenotype 153 --out colorectal
```

A manifest has two tab-separated columns. Relative paths resolve from the manifest directory. Phenotype identifiers are strings, so `070` retains its leading zero.

```text
phenotype	file
070	meta_070_all.txt
153	meta_153_all.txt
```

**Reported results.** `scan-results` writes `significant.tsv` and a per-phenotype `summary.tsv`. The default exome-wide cutoff is strictly below `2.5e-6`. The cross-phenotype cutoff is strictly below `2.5e-6 / 83`, including when a user inspects just one of the original 83 phenotypes. For a different study design, pass `--exome-threshold P --phenotypes-tested N`. Missing reported values, invalid values and missing underlying mask rows generate diagnostics. A valid scan can return zero hits.

**Combining masks.** `combine-masks` writes `combined.tsv`, with the number of supplied component rows, computed and reported P values, and a status for each gene. The publication release’s equal-weight CCT gives zero precedence over one. When any P is exactly one and all others are positive, it returns the minimum multiplied by the number of supplied masks, capped at one. Below `1e-16` it uses the inverse-P approximation. Above a Cauchy statistic of `1e15` it uses the asymptotic tail. The other branch retains the R expression `1 - pcauchy(statistic)`, including its rounding. This implementation uses the project’s extended-precision R summation and JDistlib Cauchy CDF. [Tagged CCT function](https://github.com/leelabsg/META_SAIGE/blob/83700615c97d1b0eb2603378af64b9a37c2e2465/R/MetaSAIGE.R#L1450-L1504)

**Warnings and recovery.** A numeric value outside the probability domain, or a positive value below representable precision, is recorded with the exact input token. Restore a valid mask result before combining that gene. An explicit NA invalidates the combination. An absent mask is tallied through the per-gene mask count, and combination uses the rows supplied. With no component rows, the native result is NA. A positive-input arithmetic overflow retains the source's raw zero and flags it for exclusion. The per-phenotype difference count uses `|computed - reported| > 1e-8 × max(computed, reported) + 8 ULP(max)`. If the R release's preadjustment mask P values are available separately, add them as a column and specify `--mask-p-column NAME`. The archived Cauchy row always comes from the standard reported P column.

A missing file returns exit 3 and identifies the file to restore. Invalid structure, duplicate masks, or a run without a usable test returns exit 2. Use `WARNINGS.md` and `analysis-status.json` in the named output, then rerun with a fresh `--out`. Every completed run records its input hashes. The original estimator requires the cohort score and LD inputs described in the adapter guide. [Original command](ADAPTER.md) · [Native CCT verifier](../../../tools/literature/meta-saige/native_cct_compare.py)
