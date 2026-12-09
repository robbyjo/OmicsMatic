# GWAS summary-statistics harmonisation

Align association results to the forward reference strand and express each retained effect per copy of the alternate allele. The multiple sclerosis study P123 describes following the GWAS Catalog procedure to infer strand from nonpalindromic variants. It converted results to hg19 before meta-analysis. Its methods do not identify a harmoniser executable, release or numerical consensus threshold. [P123 methods](https://doi.org/10.1038/s41588-026-02741-5)

| Command | When to use it | Main products |
| --- | --- | --- |
| `gwas-sumstats-harmoniser consensus` | Inspect strand votes with the summary statistics and VCF on the same assembly. | Strand counts, consensus policy and a decision for each record |
| `gwas-sumstats-harmoniser harmonise` | Align effects to the alternate allele on that reference using native Java. | Counts, decisions and a GWAS-SSF table with harmonisation codes |
| `gwas-sumstats-harmoniser original --stage aligned` | Run the pinned GWAS Catalog strand-count and allele-harmonisation programs on aligned coordinates. | Upstream counts, harmonised rows, code statistics and runtime record |
| `gwas-sumstats-harmoniser original --stage workflow` | Run the original Nextflow pipeline with its GRCh38 references, metadata, liftover and QC. | Upstream indexed summary statistics, metadata, QC log and task trace |

```sh
omicsmatic gwas-sumstats-harmoniser consensus --sumstats cohort.tsv.gz \
    --reference population.grch37.vcf.gz --out strand-check
omicsmatic gwas-sumstats-harmoniser harmonise --sumstats cohort.tsv.gz \
    --reference population.grch37.vcf.gz --threshold 0.99 --out aligned
```

The threshold of 0.99 in this example is the implementation default. In full-count mode only informative nonpalindromic variants contribute to the denominator. Both forward and reverse consensus include the exact threshold. A/T and C/G pairs cannot establish strand by allele letters alone. Inspect their decisions when there is no informative consensus. If the effect allele changes, beta and z change sign, the odds ratio inverts, and the confidence interval bounds invert and exchange positions. [Native options and handling of missing values](NATIVE.md) · [Independent allele-count checks](ALLELES.md)

**Check the assembly and unresolved rows before meta-analysis.** Match source coordinates and contig names to the VCF in both aligned stages. A successful command can include unresolved harmonisation codes and missing harmonised effects. Inspect `WARNINGS.md`, the per-variant codes and strand counts before selecting records. For an upstream runtime skip, install the pinned source and dependencies, then supply their paths. For a failed input check, correct the reported column, coordinates or VCF index and rerun in a fresh output directory. [Original runtime requirements](ORIGINAL.md) · [Study-specific inputs and limitations](PAPERS.md)
