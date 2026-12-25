# Multi-signal colocalization in Java

Use `coloc-signals --method susie --engine native` to fine-map two or more traits and compare their credible signals. Each trait needs signed regional effects, positive sampling variances and a matching signed LD matrix. The calculation runs locally in Java 17 or later. Omit `--engine native` for the original R tools.

## Prepare the comparison

The [batch input guide](coloc-signals.md#prepare-regional-input) describes the complete schemas. Use literal tabs and paths relative to the traits file. In this example, two expression traits are compared with the same protein. The two comparisons share a group, so its maximum covers all qualifying signal pairs from both comparisons.

`traits.tsv`

```tsv
trait	type	n	sdY	s	stats	ld
expr1	quant	8000	1	NA	expr1.tsv	expr1.ld.tsv
expr2	quant	8000	1	NA	expr2.tsv	expr2.ld.tsv
protein	quant	6000	1	NA	protein.tsv	protein.ld.tsv
```

`pairs.tsv`

```tsv
comparison	group	trait1	trait2
first	gene_1	expr1	protein
second	gene_1	expr2	protein
```

Use `SNP`, `beta`, `varbeta` in that order for the statistics. If the source supplies a standard error, square it once. Use `SNP` and the exact SNP IDs for the LD header. Both LD axes must follow the summary order **within each trait**. The two traits can differ in variant coverage and order. Use distinct, harmonized identifiers. Verify the reference assembly, ancestry and effect allele coding before fitting. An ID match alone cannot establish allele alignment. Squared LD cannot recover the signs. The example assumes standardized quantitative traits. For a case-control study use `cc`, `NA` for sdY and the case fraction for s.

```sh
java -jar omicsmatic.jar coloc-signals --engine native --method susie --traits traits.tsv --pairs pairs.tsv --effects 5 --iterations 100 --coverage 0.95 --purity 0.5 --overlap 0.5 --out signals
```

## Read the results

**Start with `WARNINGS.md`, `analysis-status.json` and `comparisons.tsv`.** Use only rows marked OK. An incomplete group has no reportable maximum. Partial overlap can remove some signal pairs even when a comparison succeeds.

| File | How to interpret it |
| --- | --- |
| `susie-fits.tsv` | Successfully fitted traits, variant counts, iterations, minimum LD eigenvalues and retained set counts. Reused traits are fitted once per batch. |
| `susie-sets.tsv` | Original one-based effect ID, minimum absolute correlation and actual posterior mass summed over the members. Purity order can differ from effect order. |
| `susie-overlap.tsv` | For each admitted pair, the fraction of each full signal's posterior mass on the shared variants. Both fractions must meet `--overlap`. |
| `signals.tsv` | H0 through H4 for every admitted pair. H0 means neither trait, H1 and H2 one trait only, H3 different causal variants and H4 a shared variant. |
| `snps.tsv` | Ranked SNP probabilities conditional on H4. The credible-set flag additionally requires the pair to pass. |
| `maxima.tsv` | Largest H4 for each complete group, including ties. Inspect the decision separately. A maximum does not control the false discovery rate. |

By default the decision requires H4 > 0.8. Set `--h4-rule ge` to include equality. A positive `--odds` additionally requires H4/H3 strictly above the supplied value. If H3 rounds to zero, odds are unavailable. Review any UNRESOLVED decision with the original fit.

**When an analysis is skipped or fails**

- **SKIP3** means an input or required runtime is unavailable. Restore the indicated file or install the original R packages where permitted. Native analysis needs no R installation. Choose the engine explicitly and rerun in a fresh directory.
- **FAIL2** means the run or a particular comparison failed. Check IDs, sample size, positive variances, LD order, symmetry, unit diagonal, positive semidefiniteness, priors and convergence. Use [RSS diagnostics](susie-rss-diagnostics.md) before increasing iterations. Discard output from a global failure.
- **NO_RESULT** means no credible set or no qualifying pair. Inspect the signed LD and shared SNP coverage. Do not assign H0 or insert an H4 of zero.

## Match the study design

- [P157](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525184/) used the maximum over pure mRNA and protein credible-set combinations as a benchmark. Group by gene and retain the declared purity filter. The study's main PIP-product analysis is separate.
- [R053](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) used an inclusive 0.8 threshold and maximum shared probability for multiple instruments. Use `--h4-rule ge --h4 0.8` and specify the priors for the intended model. For the single-instrument ABF method the paper reports `--p1 1e-4 --p2 1e-4 --p12 1e-5`.
- [P219](https://pmc.ncbi.nlm.nih.gov/articles/PMC11393713/) defines p1 and p2 as the probabilities for only one trait. To reproduce this convention use `--prior-mode exclusive` with explicit positive p1, p2 and p12 summing to less than one. Let g = 13550/5275301 and m = 63976/5253496. For each fraction f of 0.10, 0.25, 0.50 or 0.75 use p12 = fg, p1 = g − p12 and p2 = m − p12. This arithmetic uses the reported counts. The paper gives rounded values of 0.0019 and 0.00193 and reports both 83,529 and 83,530 pairs. Recover the original inputs before interpreting any discrepancy.
- [P246](https://pmc.ncbi.nlm.nih.gov/articles/PMC12414667/) and [R037](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) motivate separate phenotype and expression comparisons. [R043's supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC13441992.1/41586_2026_10627_MOESM1_ESM.pdf) describes cohort LD for fine-mapping the Crohn's disease association at RNF14. Do not apply that method to every reported IBD comparison.

The default `--prior-mode checked` keeps the batch limits on marginal prior times SNP count and requires p12 ≤ min(p1,p2). In exclusive mode p12 can exceed either single-trait probability. Multiplying a prior by the variant count can exceed one. The scalar per-variant priors enter the five-hypothesis calculation unchanged. Review sensitivity rather than selecting a prior after observing H4.

## Numerical scope

Java uses the [RSS solver](susie-rss-fit.md) with known sample size, z = beta/√varbeta, initial prior variance 0.2, estimated effect variances, unit residual variance and tolerance 0.001. The dense implementation supports up to 5,000 variants per trait subject to heap limits. The native purity calculation uses all member pairs. Some upstream large-set purity checks may subsample. Use the original tools for alternative variance models, weighted variant priors or incompatible input formats.

Only effects with retained credible sets enter the comparison. Each contributes its entire per-SNP log Bayes factor row, including SNPs outside its credible set. Shared variants are aligned to trait one by exact ID. The scalar prior cancels in the overlap fraction. The [coloc 6.0.3 log-difference](https://github.com/chr1swallace/coloc/blob/27776b1bb14e19d1542798ac7477fa378fc2fc0d/R/claudia.R) for H3 can round very small support to zero. The existing [stable enumeration API](../vignettes/coloc-susie-native.md) remains available separately. Earlier coloc 5.2.3 can treat the last variant differently during trimming and may handle reordered axes differently. Check borderline results against the intended edition.

## Repeat the checks

Use R 4.6.1, susieR 0.14.2 and either coloc 5.2.3 or 6.0.3 in the active R library. [Installation instructions](coloc-signals.md#install-and-check-the-r-runtime) cover both environments. If installation is unavailable, skip the R comparisons. Use a new output directory for each version.

```sh
python tools/literature/coloc_susie/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --out checks
```

The [verifier](../../tools/literature/coloc_susie/verify.py) checks original and native fits, exact component identities, retained SNPs, rankings, decisions, maximum ties and incomplete groups. The [controls](../../tools/literature/coloc_susie/controls.R) include the package's simulated D1–D4 example, partial windows, negative LD, a case-control trait and an uninformative trait. A [separate R script](coloc-signals/reference.R) checks the three-trait comparison without the Java adapter. The [verification record](coloc-susie/RESULTS.json) covers software comparisons. These controls do not establish a biological replication.
