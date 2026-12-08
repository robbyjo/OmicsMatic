# ExpansionHunter 5.0.0

Use ExpansionHunter for targeted repeat genotyping from aligned reads. The OmicsMatic command runs the original v5 caller and includes three native Java analyses for reviewing its output, checking nearby small variants and summarizing published repeat classes. [Tagged upstream release](https://github.com/Illumina/ExpansionHunter/releases/tag/v5.0.0) · [Paper-specific methods](PAPERS.md)

| Command | Input | Result |
|---|---|---|
| `original-genotype` | One sample’s BAM or CRAM, matching indexed reference FASTA and locus catalog | Original VCF, JSON, graph-realigned BAM and a call summary |
| `review-genotypes` | Original v5 JSON, a list of JSON shards, or VCF | Repeat and neighboring-variant tables, available read histograms and a call-status summary |
| `small-genotype` | Ploidy, depth, read length and counts supporting the reference and alternate alleles | Genotype, allele-presence likelihood ratios, statuses and breakpoint coverage assessment |
| `repeat-spectrum` | Counts of repeat classes, lengths and interruption copies, with an optional published denominator | Class percentages, length distribution, motif carriers, copy totals and any unaccounted alleles |

```sh
omicsmatic expansionhunter --help
omicsmatic expansionhunter original-genotype --reads sample.bam --reference genome.fa \
  --catalog loci.json --sex male --executable /path/to/ExpansionHunter --out target-calls
omicsmatic expansionhunter review-genotypes --json target-calls/original/genotypes.json --out reviewed
```

**Before interpreting a call**, check the reference assembly, sample sex, genotype filter, confidence interval, coverage and read support. Seeking mode requires an index with the extension appended to the full alignment filename, such as `sample.bam.bai`. The default sex is female. Supply the value appropriate for the sample when studying sex chromosomes. Regional alignments can lack distant mates. The adapter reports these upstream warnings with counts, and the local `caller.log` preserves the individual messages. [Original workflow and runtime setup](ORIGINAL.md) · [Native inputs and output fields](NATIVE.md)

**If an analysis skips or fails**, read `WARNINGS.md` and `analysis-status.json`. Exit 3 identifies a prerequisite that must be restored. Exit 2 identifies an input or runtime error. Follow the recorded recovery step and choose a fresh output directory on retry. For biological results, retain warnings about low depth, uncalled alleles and missing evidence.

## What was validated

- The original caller was checked across seven profiles. On measured HG002 data, all six independently benchmarked neighboring SNVs and eight independently benchmarked repeat alleles matched. Regional seeking runs emitted 39 missing-mate warnings across four profiles. [Original comparisons](ORIGINAL-COMPARISON.json) · [Failure and recovery checks](ORIGINAL-DIAGNOSTICS.json)
- Native review reproduced the source fields for 865,549 deposited repeat records and 8,978,991 histogram bins. All 3,023 no-calls remained visible. The separate comparison with assembled genomes reports biological concordance and ploidy differences. [Human benchmark results](REVIEW.md)
- In the ataxia study, ExpansionHunter Denovo supplied a discovery candidate. Targeted ExpansionHunter used the added ZFHX3 catalog. The targeted workflow matched direct v5 execution on 91 independent public controls. Of 39 with paired assembly evidence, 38 had matching diploid calls. The source supplement’s 27 class counts sum to 2,299 against its reported denominator of 2,300. [Ataxia study analysis](PAPERS.md)
- All 12 focused Java tests passed. Across 5,760 numerical comparisons the native small-variant calls and allele statuses matched the tagged C++ implementation. The largest absolute difference in log10 likelihood ratio was 2.28 × 10⁻¹³ or less. [Final build and class identities](BUILD.json) · [Numerical comparison](MODEL-RECOVERY.json)
