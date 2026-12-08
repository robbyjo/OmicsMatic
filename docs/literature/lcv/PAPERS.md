# LCV in the depression and physical comorbidity study

P131 applied the latent causal variable (LCV) model to European-ancestry major depressive disorder (MDD, trait 1) and a gastrointestinal common factor (trait 2). The factor combined gastro-oesophageal reflux disease (GORD), gallstone disease, irritable bowel syndrome (IBS) and peptic ulcer disease (PUD). The authors used roughly one million common, non-MHC HapMap3 SNPs and an LD score regression intercept to account for sample overlap. They specified a significantly nonzero absolute genetic causality proportion (GCP) above 0.6 for partial genetic causality. Among all 250 fixed articles, P131 uses this method in Results paragraph 14 and Methods paragraph 42. P160 uses the same initials for large coronary vessels. [P131 article](https://doi.org/10.1038/s41588-026-02735-3) · [250-paper audit](SOURCE-ROLES.json)

**The published LCV estimate was +0.23, posterior SE 0.09, P = 0.01.** Its positive sign points toward greater shared genetic influence in the MDD-to-GI direction. It satisfies the authors’ nominal significance criterion and falls below their 0.6 magnitude threshold. Supplementary Results lines 425–439 call the estimate a posterior median. The original public `RunLCV.R` computes a posterior mean over its GCP grid. The exact script and revision used for the article were unavailable. CAUSE supplied a separate bidirectional comparison in Extended Data Figure 2. The LCV estimate alone does not establish bidirectional causality. [Supplementary Results](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553304.1/41588_2026_2735_MOESM1_ESM.pdf) · [Pinned LCV source](https://github.com/lukejoconnor/LCV/blob/39950a8b9c67d812a5f7ec8a1df6951942cb258e/R/RunLCV.R) · [Published result and source audit](STUDY-PUBLISHED.json)

## Data available for reproduction

The authors’ `commonfactor_GWAS.R` fits a per-SNP first-order GI factor with `GenomicSEM::userGWAS`, diagonally weighted least squares and the SNP heterogeneity test. It loads `LDSCoutput_gastro.RData` and `gastro_linearsumstats.RData`. Neither object, the first-order factor GWAS, the munged LCV pair, the original SNP mask nor an LCV analysis command was present in the inspected release. Figshare contains eight GWAS files for four **second-order** MDD–disease factors. Reusing the second-order GI file in this analysis would include MDD in both traits. The cited depression GWAS from Als et al. requires investigator registration and agreement with iPSYCH. We did not obtain it. Exact reproduction requires both the registered MDD input and the authors’ first-order GI input with the original variant selection. [Analysis code](https://doi.org/10.5281/zenodo.21711189) · [Factor GWAS deposit](https://doi.org/10.6084/m9.figshare.32916761.v1) · [Als et al.](https://doi.org/10.1038/s41591-023-02352-1) · [iPSYCH access instructions](https://ipsych.dk/en/research/downloads/)

We used the publicly released PGC 2025 European MDD GWAS excluding 23andMe for an independent comparison. The GI inputs came from P131 Supplementary Table 1. GORD and PUD came from Wu et al., IBS from GCST90016564, and gallstones from GCST90128518. Supplementary Table 2 gives standardized GI loadings of 0.780679, 0.441302, 0.743405 and 0.728374 for GORD, gallstones, IBS and PUD, respectively. We used these to construct a prespecified signed-Z sensitivity and also evaluated equal weights. Both use the intersection of the four aligned GWASs. Their SNP-level statistics and overlap adjustment differ from the authors’ GenomicSEM likelihood. [PGC 2025 aggregate data](https://doi.org/10.6084/m9.figshare.27061255.v5) · [Wu data](https://cnsgenomics.com/content/data) · [IBS accession](https://www.ebi.ac.uk/gwas/studies/GCST90016564) · [Gallstone accession](https://www.ebi.ac.uk/gwas/studies/GCST90128518) · [Input checks](STUDY-INPUTS.json)

**The gallstone file and the published sample size differ.** P131 and the GWAS Catalog list 550,437 participants. All 14,692,573 rows of the cited GCST90128518 download record N = 377,000, the size of Fairfield et al.’s UK Biobank discovery cohort (28,627 cases and 348,373 controls). The larger figure includes FinnGen. The downloaded bytes match the GWAS Catalog depositor MD5. The gallstone analyses here therefore describe the deposited table with its observed N. [Original gallstone study](https://pubmed.ncbi.nlm.nih.gov/34651315/) · [Participant and variant checks](STUDY-INPUTS.json)

Each input was filtered to autosomal European LD-score variants outside GRCh37 chr6:25–34 Mb, excluding ambiguous A/T or C/G pairs, duplicate rsIDs, MAF below 0.01 and INFO below 0.90 when available. We obtained each Z from the original two-sided association P and effect direction, aligning the GI effect to the MDD allele. We used 100 jackknife blocks in genomic order, default estimated intercepts and default LD weights. The two sensitivity composites scale the weighted sum by a correlation estimate obtained from the low-association SNPs of the four GI inputs. The P131 report does not supply a comparable SNP-level scaling formula. [Original LCV methods](https://doi.org/10.1038/s41588-018-0255-0) · [Analysis and alignment scripts](../../../tools/literature/lcv)

## Scientific comparisons and recovery

Six complete autosomal comparisons used the PGC 2025 MDD GWAS as trait 1. The original and native implementations assessed the same alleles. The four-trait loading-weighted sensitivity gave GCP 0.173 (P = 0.0633). Equal weights gave GCP 0.234 (P = 0.0410). This change in nominal significance shows why the construction of the missing factor matters. None of the six estimates met P131’s magnitude and significance criteria. Similarity to the paper’s rounded +0.23 estimate cannot identify the original input or replication status. [Direct R and Java fits](STUDY-PACKAGE.json) · [Final release replay](STUDY-FINAL-REPLAY.json)

| GI trait or sensitivity | Matched SNPs | GCP | Posterior SE | Two-sided P | Genetic correlation |
|---|---:|---:|---:|---:|---:|
| GORD | 1,050,557 | 0.225 | 0.0932 | 0.0165 | 0.512 |
| Gallstones | 1,075,787 | 0.517 | 0.316 | 0.109 | 0.296 |
| IBS | 1,078,689 | −0.0460 | 0.0980 | 0.663 | 0.548 |
| PUD | 1,050,557 | 0.0757 | 0.251 | 0.811 | 0.511 |
| Four published standardized loadings | 1,045,540 | 0.173 | 0.0928 | 0.0633 | 0.622 |
| Equal weights for four traits | 1,045,540 | 0.234 | 0.113 | 0.0410 | 0.608 |

The public comparison record contains totals and model estimates. The authorized host retains the complete summary-statistic source files, the independently harmonized genome-wide pair inputs, source R outputs and packaged comparisons. Restore shared LD and publication data by exact GCS generation. Use the private archive and checksums for study-specific GWASs. [Packaged comparisons](STUDY-PACKAGE.json) · [GCS references](STUDY-REFERENCES.json) · [Private study recovery](STUDY-PRIVATE-RETENTION.json)

To repeat the reflux comparison from the verified private study archive, run the following from its extracted root. Each output directory must be new. The release receipt records the final JAR and the initial full direct-R comparison receipt identifies its independently tested JAR.

```sh
java -jar "$JAR" lcv harmonize --trait1 analysis/MDD2025.munged.tsv.gz --trait2 analysis/GORD.munged.tsv.gz --ld analysis/ld.tsv.gz --out replay-gord-aligned
java -jar "$JAR" lcv fit --input replay-gord-aligned/aligned.tsv --blocks 100 --out replay-gord-native
java -jar "$JAR" lcv original --input replay-gord-aligned/aligned.tsv --blocks 100 --source "$LCV_R_SOURCE" --out replay-gord-original
```

Inspect `result.tsv` in both fit directories. A positive estimate favors trait 1 toward trait 2 under LCV's shared-variant model. The two-sided GCP test and the absolute effect threshold are separate. Source-script warnings about weak heritability or weak genetic correlation accompany qualifying inputs. [Original source and diagnostics](ORIGINAL-DIAGNOSTICS.json)
