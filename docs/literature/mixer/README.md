# MiXeR genetic architecture and overlap

MiXeR estimates how many common variants contribute to a trait and how many are shared by a pair of traits, including shared variants with opposite effect directions. P035 used MiXeR 1.3 for psychiatric disorders. Its published tables contain 14 univariate models and all 28 pairs among eight selected disorders. The software distribution is tagged 1.3.0 and contains a pinned engine whose banner reports 1.2.0. [Study](https://doi.org/10.1038/s41586-025-09820-3) · [Pinned distribution](https://github.com/comorment/mixer/tree/4960c85cb2a43e499b616dc16178becfe48203f8) · [Source audit across 250 papers](SOURCE-ROLES.json)

| Task | Command |
|---|---|
| Fit or test one trait from GWAS summary statistics and reference LD | `mixer fit1`, `mixer test1` |
| Fit or test overlap between two traits | `mixer fit2`, `mixer test2` |
| Calculate counts, heritability, overlap and genetic correlation from one fitted model | `mixer architecture` |
| Combine pruning replicates, model-selection contrasts and diagnostic curves | `mixer combine` |
| Estimate the sample size needed for a target fraction of SNP heritability to be explained by significant variants | `mixer power` |
| Check study selection and reconstruct overlap from published unique and shared counts | `mixer eligibility`, `mixer overlap` |

The four fitting and testing commands run the original engine. The five post-fit and study-table operations run in Java. The original LD files, BIM files and allele-oriented GWAS statistics are required for fresh model fitting. Published table calculations run directly on the summary values. [Original commands and prerequisites](ADAPTER.md) · [Native commands and file formats](NATIVE.md)

**Study interpretation.** Seven disorders passed the authors’ strict power threshold. Anorexia nervosa entered by explicit exception. The paper reports a product of 11,800, while multiplication of its rounded marginals gives 12,038. Both numbers and the decision are recorded. Across the 28 pairs, five fitted overlap models improved AIC relative to **both** extreme overlap models. The rounded table alone cannot reconstruct the replicate estimates used for every published average. [Study tables](STUDY-TABLES.json) · [Per-pair comparisons](STUDY-ROUNDED-COMPARISON.tsv)

**Comparison with the original engine.** The six paired-replicate model summaries for the ADHD and anorexia chromosome 21 analysis contained 1,034,224 numeric values. Java matched every missing or nonfinite classification and differed from the original by at most 4.45 × 10⁻¹⁶ in absolute value. All mean-curve and joint-density points are included; the source’s undefined conditional QQ values remain visible. [Full comparison](NATIVE-STUDY.json) · [Private study output recovery](NATIVE-STUDY-RETENTION.json)

**Sample-size projections.** The native power calculation agreed with all six original projections on the public ADHD and anorexia chromosome 21 fits, including the four per-pruning-replicate estimates and the two combined curves. At 90% discovery yield, the combined curves gave effective sample sizes of 20.12 million for ADHD and 14.51 million for anorexia nervosa. The paper reported 19.5 million and 15.0 million from its genome-wide analysis. [Six original and native projections](STUDY-POWER.tsv) · [Independent comparison](STUDY-NATIVE-POWER.json) · [Power build](POWER-BUILD.json)

**Warnings and action.** Exit 3 identifies missing software or input data. Restore the named component, then choose a new output directory. Exit 2 identifies malformed inputs or an unsuccessful fit. Inspect the reported cause and the original log when available. For new GWAS inputs, set A1 to the allele for the signed Z statistic. The authors’ simulation tutorial labels REF as A1 although PLINK reports T for ALT on both traits; the source benchmark retains that convention for comparison. Before interpreting a chromosome-specific result, check its reference SNP count, effective sample size, model-selection contrasts and uncertainty. [Packaged diagnostic cases](ADAPTER-DIAGNOSTICS.json) · [Local build and tests](BUILD.json)
