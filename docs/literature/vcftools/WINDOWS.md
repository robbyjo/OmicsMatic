# Native VCFtools window statistics

The Java commands use the one-based, inclusive bins in VCFtools 0.1.16. With width 10 and step 5, the first bins are 1–10, 6–15 and 11–20. Position 10 contributes to the first two. A missing, nonpositive or oversized step defaults to the width. Both commands retain the nominal right edge of the final bin. Group records by chromosome and sort positions within each chromosome. [Original FST and diversity code](https://github.com/vcftools/vcftools/blob/93ec375c933228a91edf30ee28129d9df19fe646/src/cpp/variant_file_output.cpp) · [VCFtools manual](https://vcftools.github.io/man_latest.html)

## Differentiation between two populations

```sh
java -jar omicsmatic.jar vcftools fst-windows --input cohort.vcf.gz --pop1 first.txt --pop2 second.txt --window 20000 --step 2000 --min-sites 10 --out fst-run
```

Provide two disjoint lists of VCF sample IDs and biallelic diploid hard calls. The Java estimator excludes an individual at a site if either allele is missing. Sites with undefined FST contribute to neither component nor to the site count. Negative estimates are retained. In `windows.tsv`, `N_VARIANTS` counts sites with a defined estimate. `WEIGHTED_FST` divides the sum of the Weir–Cockerham numerators by the sum of their denominators. `MEAN_FST` averages the individual ratios. The genome-wide `summary.tsv` uses all eligible sites before window filtering.

**Minimum-site interpretation.** P248 reports removing windows with fewer than ten SNPs. An input VCF can contain SNPs with undefined FST for a population pair. Use `--min-sites 10` to filter the count emitted by VCFtools. If a study filtered a different initial count, replay its filtering rule separately. [P248 Methods](https://doi.org/10.1038/s41588-026-02682-z)

## Diversity within one population

```sh
java -jar omicsmatic.jar vcftools pi-windows --input cohort.vcf.gz --keep first.txt --window 500000 --step 50000 --out diversity-run
```

At polymorphic sites the original counts differing pairs of observed chromosome copies and the total number of observed pairs. Across the rest of each window it assumes that every retained individual contributed both chromosomes at each base. A fixed site with missing calls counts under this full-sample convention. Regions with uneven callability can therefore yield different estimates from a method with a callable-base mask. Empty or invariant windows have no output row.

**Ploidy and study access.** P171 specifies 500-kb windows stepped by 50 kb for diversity and FST in tetraploid wheat. The native examples use diploid genotype calls. Confirm the released genotype representation before interpreting them as a reproduction of that paper. P192 used controlled human cohorts. Public 1000 Genomes calculations on the same locus provide a reference-panel comparison. [P171 Methods](https://doi.org/10.1038/s41588-026-02678-9) · [P192 Methods](https://doi.org/10.1016/j.ajhg.2024.10.001) · [All 11 paper settings](PUBLIC-STUDY-USES.md)

## Warnings and recovery

An unavailable required input gives exit 3. Restore the VCF or sample list and rerun in a fresh directory. An invalid sample, genotype, position or population definition gives exit 2. Correct the reported input and run again. If no FST windows pass, inspect `WARNINGS.md` and the defined site count in `summary.tsv`. [Command options](../../vcftools.md) · [Original-tool comparisons](QUALIFICATION.md)
