# Preparing cross-ancestry instruments for TEMR

`temr select-instruments` implements the exposure-variant ranking and target-population LD clumping described in the application section of Hou et al. A variant enters the union when its exposure association has P < 5 × 10⁻⁸ in at least one population. For a complete row the command computes an unsigned normal quantile for each two-sided P-value, sums the quantiles and reports the two-sided normal tail of their sum. The paper calls this Fisher’s method. Its printed expression uses neither Fisher’s chi-squared statistic nor a normalization by the square root of the population count. Use `combined_neglog10_p` for ranking when the displayed probability underflows. [Study methods](https://doi.org/10.1016/j.ajhg.2024.11.006)

Use a tab-separated exposure table ordered by chromosome and position. Give each variant a unique SNP ID and the same genome coordinates as the PLINK reference. The first three columns are `chrom`, `pos` and `snp`. The remaining column names and order must match `--populations`. Use the original two-sided P-values or supply negative log10(P) with `--scale neglog10`. An unknown P-value can be written as `NA` or `.`. An input P rounded to zero needs the original log-scale value.

```sh
java -jar omicsmatic.jar temr select-instruments \
  --associations exposure.tsv --populations EAS,AFR,AMR,EUR \
  --target EAS --bfile reference/EAS --window-kb 10000 \
  --scale neglog10 --build GRCh37 --out selected-EAS
```

Supply an ancestry-matched, variant-major PLINK BED/BIM/FAM prefix for each target. The reference uses unphased founder genotypes and maximum-likelihood haplotype r². A variant is removed when a higher-ranked variant lies within the requested window and r² ≥ 0.01. Equal scores use ascending SNP ID. The authors did not publish the window, exact LD panel or tie rule. The 10,000 kb in the example is a user-selected analysis setting. The manifest records the population, thresholds, scale, build, window and input checksums.

`reference-qc.tsv` lists every selected instrument in rank order. It reports BIM allele labels and copy counts, the three genotype counts, and the numbers of called and missing FAM founders. Allele counts use the diploid BED coding used for LD calculations. A monomorphic marker can remain a lead because the reference gives no evidence for clustering it with another marker. All-missing markers, a single called heterozygote and invariant heterozygous calls have separate diagnostics. Review these markers and the target panel’s coverage, ancestry and ploidy before interpreting independence. Pairwise LD also depends on the founders called at both markers.

`ranking.tsv` includes every complete hit. `instruments.tsv` lists the selected SNPs for that target. `exclusions.tsv` identifies incomplete statistics, absent reference markers and variants assigned to a lead. Check `WARNINGS.md` before fitting. Provide the missing study or reference inputs for SKIP3. Correct invalid data, inconsistent coordinates or a rounded-zero P-value for FAIL2. To fit the cross-ancestry model, match the selected keys to allele-harmonized exposure and outcome beta/SE estimates for every population. [Native TEMR fitting](NATIVE.md) · [Original R fitting](ORIGINAL.md)
