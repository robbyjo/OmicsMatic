# Reference-strand consensus for GWAS summary statistics

The P123 multiple sclerosis study aligned cohort coordinates to hg19 and assessed strand consensus using nonpalindromic variants before meta-analysis. The paper cites the GWAS Catalog procedure and gives no exact invocation or release. The native commands implement the post-conversion stage for one cohort and one forward-strand VCF on the same assembly. [P123 methods](https://doi.org/10.1038/s41588-026-02741-5) · [GWAS Catalog harmoniser v1.1.12](https://github.com/gwas-catalog/sumstats-harmoniser/tree/9151eef7e99cba7b30393ba98a2b0781979e3876)

```sh
java -jar omicsmatic.jar gwas-sumstats-harmoniser consensus --sumstats cohort.tsv.gz --reference hg19.vcf.gz --out cohort-consensus
java -jar omicsmatic.jar gwas-sumstats-harmoniser harmonise --sumstats cohort.tsv.gz --reference hg19.vcf.gz --out cohort-aligned
```

Use the canonical GWAS-SSF names `chromosome`, `base_pair_location`, `effect_allele` and `other_allele` in the tab-separated input. Coordinates are one-based and contig names must match the VCF exactly. Small VCF panels can be supplied as text. For genome-wide data, supply a coordinate-sorted BGZF VCF with an adjacent `.tbi` index. Indexing retrieves overlapping loci without loading the genome-wide VCF into memory. Each command requires a fresh output directory.

The default `full` consensus counts every nonpalindromic match. For example, 99 forward and one reverse match give a forward fraction of 0.99. At the default inclusive threshold of 0.99, this selects forward for palindromes. A reverse fraction at or above the threshold selects reverse. Mixed strands below both thresholds and cohorts with no informative matches produce `drop`. Each nonpalindromic marker keeps its own reference orientation even when the cohort has mixed strands.

`--consensus-method two-stage` implements the original pipeline's screen. Each chromosome contributes a uniform sample without replacement when one tenth of its line count, including the header, exceeds 100 after rounding down. Smaller chromosomes contribute every row. A sampled strand fraction at or above 0.995 can select a strand directly. An intermediate fraction at or above `1 - 10 × (1 - threshold)` triggers a full count. The Java sampler uses a reproducible `--seed` (default 1). GNU shuf in the original pipeline may choose different rows.

`--palin-mode forward|reverse|drop` explicitly sets the strand policy. For frequency inference, supply `--palin-mode infer` and an ancestry-matched ALT frequency field, for example `--af-field AF`. The default INFO field is `AF_NFE`. A missing frequency or zero submitted effect-allele frequency yields code 17. Minor-allele frequency above 0.42 in either dataset yields code 18. `--infer-maf-threshold` changes that limit.

## Reading the outputs

| File | Interpretation |
| --- | --- |
| `counts.tsv` | Full strand counts, forward fraction, detected consensus and applied palindrome mode. Two-stage runs also give sampled counts and the screening decision. The original no-VCF-record count includes invalid and ambiguous rows. |
| `decisions.tsv` | One row per submitted record in input order. Source coordinates, alleles and IDs accompany the selected reference variant ID, rsID, strand category, code and swap flag. |
| `harmonised.tsv` | The `harmonise` command writes ALT as the effect allele and REF as the other allele. A supplied variant ID is preserved. With no input ID column, accepted variants receive `chrom_pos_ref_alt`. Unresolved rows carry their code and missing harmonised fields. |
| `WARNINGS.md` | Counts and actions for unresolved rows and upstream numerical edge cases. Missing prerequisites return exit 3. Malformed inputs return exit 2. Retry in a fresh directory. |
| `manifest.yaml` | Input hashes, method choices and row counts. |

| Harmonisation code | Meaning |
| --- | --- |
| 1, 2 | Frequency-inferred forward palindrome, direct or swapped |
| 3, 4 | Frequency-inferred reverse palindrome, direct or swapped |
| 5, 6 | Forward-assumed palindrome, direct or swapped |
| 7, 8 | Reverse-assumed palindrome, direct or swapped |
| 9 | Dropped palindrome |
| 10, 11 | Forward match, direct or swapped |
| 12, 13 | Reverse-complement match, direct or swapped |
| 14 | Invalid coordinate or allele pair |
| 15 | No eligible reference record, including duplicate records with no matching rsID |
| 16 | Multiple compatible reference records or ALT alleles remained |
| 17, 18 | Palindrome frequency unavailable, or MAF above the inference limit |

On a swap, the program negates beta and Z, inverts the odds ratio, reciprocates and exchanges both confidence bounds, and complements a nonzero effect-allele frequency. v1.1.12 leaves a submitted zero frequency and a lone bound unchanged on a swap. Before transforming effects, it replaces zero beta, Z, odds ratio and confidence bounds with the smallest positive normal double. The warnings file counts affected values. Standard errors, P values and additional columns pass through. Negative log10 P values are converted to P values. Review the orientation of additional effect columns such as hazard ratios separately.

Reference lookup includes overlapping VCF records and tests every REF/ALT pair on both strands. If several records fit, only a unique exact rsID match resolves them. Use `gwas-sumstats-harmoniser original --help` for upstream preprocessing and build conversion. [Original harmonisation and counting code](https://github.com/gwas-catalog/sumstats-harmoniser/blob/9151eef7e99cba7b30393ba98a2b0781979e3876/bin/main_pysam.py)
