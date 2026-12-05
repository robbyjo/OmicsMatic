# Psychiatric-disorder LAVA hotspots

Grotzinger et al. used LAVA 0.1.0 to test local genetic correlations between psychiatric disorders. They screened 1,093 regions for local heritability in each trait. Testing the eligible trait pairs gave 24,273 bivariate tests. The study reported 458 significant results at the study-wide threshold. It published pair-level results for the ten leading hotspots in Supplementary Tables 14–23. [Nature study and methods](https://doi.org/10.1038/s41586-025-09820-3) · [Original supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx)

The native `lava hotspots` command reproduced the number of significant pairs and the minimum reported P value in **all ten tables**. All 76 published estimates in these tables were positive. Locus 739 on chromosome 11 ranked first with 17 significant pairs, followed by locus 194 with ten and locus 95 with nine. Four hotspots had six significant pairs each and share rank five under hit-count ranking. [All ten comparisons](P035-HOTSPOTS.json)

```bash
java -jar omicsmatic.jar lava hotspots --bivar bivariate.tsv.gz --tests 24273 > hotspots.tsv
```

Supply tab-separated columns `locus`, `phen1`, `phen2`, `rho` and `p`. Use the total number of bivariate tests performed after screening. The command checks `p × tests < alpha` with decimal arithmetic. The default `alpha` is 0.05. Tied counts share a rank, with locus identifiers sorted lexically for display. Reversed duplicate trait pairs within a locus trigger an error. Missing P values and missing directions are counted and reported on standard error.

**A partial input ranks only the supplied loci.** With the 76 published rows, the command warns that the denominator is 24,273. Using 76 as the denominator would change the study-wide threshold. The supplementary tables cannot establish how the other 382 reported discoveries ranked or reproduce the original LD-based fits. Rerunning the full analysis requires the original GWAS inputs, LD reference, partitions and sample-overlap estimates. [Workbook recovery with its verified GCS generation](P035-REFERENCE-GCS.json)
