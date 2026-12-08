# ExpansionHunter Denovo 0.9.0

ExpansionHunter Denovo (EHdn) discovers approximate locations and motifs of repeat expansions in short-read alignments. Its evidence consists of in-repeat read pairs and reads with a mapped mate. For targeted allele sizes and genotype confidence intervals, see the separately cataloged ExpansionHunter workflow. [Original EHdn release](https://github.com/Illumina/ExpansionHunterDenovo/tree/v0.9.0) · [Targeted ExpansionHunter](../expansionhunter/README.md)

| Operation | What it does |
|---|---|
| `original-profile` | Runs the original caller on one sample and retains its profile, locus and motif tables. |
| `original-merge` | Runs the original merger on sample profiles, preserving counts and depth metadata. |
| `case-control-locus`, `case-control-motif` | Compare groups using the one-sided rank test and Bonferroni correction. |
| `outlier-locus`, `outlier-motif` | Bootstrap a cohort reference distribution and report cases above the outlier cutoff. |
| `intersect-ibd` | Intersect discovery candidates with labeled family segments and preserve every matching row. |
| `match-loci` | Compare discovery calls with assembled expansions using motif, distance and optional confidence regions. |

```sh
omicsmatic expansionhunter-denovo --help
omicsmatic expansionhunter-denovo original-profile --reads sample.bam --reference genome.fa --out sample-profile
omicsmatic expansionhunter-denovo original-merge --manifest cohort.tsv --reference genome.fa --out cohort
omicsmatic expansionhunter-denovo case-control-locus --manifest cohort.tsv \
  --multisample-profile cohort/original/cohort.multisample_profile.json --out case-control
```

The manifest lists sample ID, group (`case` or `control`), and profile path. Use matching reference assemblies, consistent sample identifiers and comparable sequencing protocols. Read `WARNINGS.md` for caller diagnostics, zero evidence and filter outcomes. SKIP3 identifies a missing prerequisite or an unusable null count table. FAIL2 identifies invalid input or failed execution. Correct the reported problem and choose a fresh output directory. [Runtime setup and diagnostics](ORIGINAL.md) · [Native analyses and input formats](NATIVE.md)

## Validation

In P179, the investigators followed up an EHdn ZFHX3 candidate inside their shared family haplotype. The supplement gives a nominal P value of 0.07864 and a Bonferroni-adjusted P value of 1.0. All five published family-segment rows overlap the candidate. Recomputing the original P value would require the private discovery profiles and cohort details. The study guide separately reports a measured public FGF14 comparison and a ZFHX3 control with no repeat evidence. [Study and public controls](PAPERS.md)

For the four statistical workflows, 38 comparisons matched the authors' pinned NumPy 1.17.1 and SciPy 1.3.1 scripts across two supplied examples and two settings for six public human genomes. The comparisons produced 558 rows across those settings. [Package and tests](BUILD.json) · [Native cohort comparison](NATIVE-COMPARISON.json)

At 30× in the CHM1/CHM13 assembly benchmark, the workflow detected 321 of 361 pure expansions with a long allele of at least 150 bp. Of 45,071 calls in the confidence mask, 44,158 had no matching expansion in the specified truth set. The benchmark guide reports both denominators and the limits of interpreting unmatched calls. [Independent benchmark](REVIEW.md)
