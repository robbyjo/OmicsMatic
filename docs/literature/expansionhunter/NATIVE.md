# ExpansionHunter v5 result review

## Review published genotypes

```sh
omicsmatic expansionhunter review-genotypes --json genotypes.json --out reviewed-json
omicsmatic expansionhunter review-genotypes --vcf genotypes.vcf --out reviewed-vcf
omicsmatic expansionhunter review-genotypes --json-list shard-paths.txt --out reviewed-shards
```

Provide one input mode and a new output directory. The shard manifest lists one JSON path per line, relative to the manifest or absolute. Each file should cover distinct sample–locus combinations. Use plain files or files with a `.gz` suffix. The JSON reader makes two passes and holds one locus at a time, including when the sample metadata comes last.

`repeats.tsv` lists the genotype, reference and called copy numbers, confidence intervals, evidence category, three read-support counts, coverage, filter and call status. Coordinates are 0-based and half-open. The JSON reader reproduces the v5 writer’s reference-first allele ordering. Spanning support uses an exact size match. Flanking and in-repeat support sum observations up to that size. The evidence category uses an exact spanning match, then an exact flanking match, then in-repeat. Each homozygous allele carries the same supporting counts. Adding these counts would count reads twice. [Read-support calculator](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/core/ReadSupportCalculator.cpp) · [VCF writer](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/io/VcfWriter.cpp)

`histograms.tsv` preserves all observed bins from JSON, including evidence for uncalled genotypes. VCF supplies support at the called alleles. JSON supplies locus identifiers and expected ploidy. VCF supplies FILTER. A dot denotes unavailable information. `small-variants.tsv` retains the source depths, genotype and any allele-presence scores. VCF rows preserve the POS, REF and ALT representation, including the anchor base of an indel. `summary.tsv` counts samples and variant findings by call status.

## Estimate neighboring small-variant genotypes

```sh
omicsmatic expansionhunter small-genotype --input reviewed-json/small-variants.tsv --out estimated
```

Supply `ploidy` (1 or 2), `coverage`, `read_length`, `ref_reads` and `alt_reads`. The genotyper evaluates each candidate genotype. A separate calculation estimates allele presence, absence or uncertainty and reports the log10 likelihood ratio for each allele. The genotype model uses a Poisson error mean of 0.05. The presence model defaults to a binomial error rate of 0.02 and a likelihood-ratio threshold of 10,000. The latter two parameters can be supplied in `error_rate` and `lr_threshold`. Review original likelihoods at the precision emitted by the upstream writer. [Genotype model](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/genotyping/SmallVariantGenotyper.cpp) · [Allele-presence model](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/genotyping/AlleleChecker.cpp)

Low coverage or zero read length produces an uncalled genotype. The default minimum coverage is 10. Supply both `left_spanning` and `right_spanning` to assess the breakpoint filter. The default diploid minimum is five at each breakpoint, and the haploid minimum is two. Insufficient support at either breakpoint retains the calculated genotype with a LowDepth filter. Missing breakpoint observations produce UNASSESSED_BREAKPOINTS. The upstream SMN subtype has its own filter behavior. Use `min_coverage` and `min_spanning` to override defaults.

## Summarize repeat classes

```sh
omicsmatic expansionhunter repeat-spectrum --input table-s5.tsv --denominator 2300 --out spectrum
```

The tab-separated input requires `variation`, `count`, `reported_percent`, `length`, `ggt`, `gac`, `agt` and `cgc`. The motif columns contain copies per allele. The output preserves the source rows, compares observed and reported percentages, and totals alleles by length. For each interruption motif, it reports both the number of alleles carrying it and the number of copies across listed alleles.

The default denominator is the sum of class counts. Supply a published denominator with `--denominator` to preserve both numbers. P179 Table S5 lists 27 counts that sum to 2,299. The caption reports 2,300 alleles. Using the reported denominator leaves one allele unaccounted for and generates a warning. [Ataxia study and supplementary material](https://doi.org/10.1016/j.ajhg.2023.11.008)

**Warnings and errors.** Inspect `WARNINGS.md`, terminal diagnostics and `analysis-status.json`. SKIP3 identifies a missing input or runtime. Restore the named file, index or executable. FAIL2 identifies invalid input or failed execution. Correct the indicated problem and use a new output path. Completed results can include warnings for uncalled genotypes, missing breakpoint evidence and denominator discrepancies. [Original genotyping command](ORIGINAL.md)
