# P141 · RareEffect in UK Biobank exomes

Nam and colleagues developed RareEffect to estimate gene-level heritability and variant-level effects from exome data. They applied it to 61 quantitative traits and 39 binary traits in 392,748 White British UK Biobank participants. The study fitted a null mixed model, estimated gene-specific variance components for loss-of-function (LoF), missense and synonymous variants, then estimated variant effects and prediction error variance (PEV). For prediction they split participants 80:20. The maximum held-out cohort contained 78,550 people, with fewer observations for individual phenotypes. P141 was the only direct RareEffect application in the 250 audited articles. [Paper](https://doi.org/10.1038/s41588-026-02705-9) · [Corpus audit](SOURCE-ROLES.json)

**Original UKB fitting and individual prediction were skipped.** The public release provides aggregate estimates and the supplement provides performance tables. A new UKB fit would require approved individual genotypes, phenotypes, covariates, masks, training/test assignments and common-variant scores. The measured external genotype check below has its own cohort and cannot estimate lipid prediction accuracy. [Authors’ data release](https://doi.org/10.5281/zenodo.20935280) · [Archived software](https://doi.org/10.5281/zenodo.20933696)

## What the two summary archives contain

| Released phenotype class | Traits | Trait–gene rows | Coordinate-labeled effects | Collapsed category effects | Total effects with PEV |
|---|---:|---:|---:|---:|---:|
| Quantitative | 61 | 2,644 | 357,229 | 7,901 | 365,130 |
| Binary | 39 | 390 | 41,082 | 1,166 | 42,248 |
| Total | 100 | 3,034 | 398,311 | 9,067 | 407,378 |

The packaged Java summary reproduced the independent rankings, signed values, three variance components and effect counts for all 3,034 trait–gene records. All 100 phenotype IDs reconciled to Supplementary Table 1. Every effect row had a unique phenotype–gene–marker key and matched a gene record. All PEVs were positive. Nine effect estimates were exactly zero. The labels `lof_UR`, `mis_UR` and `syn_UR` represent collapsed ultra-rare effects for their corresponding phenotype and gene. A coordinate marker can recur across traits or genes. [Summary verification](STUDY-SUMMARIES.json) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553284.1/41588_2026_2705_MOESM4_ESM.xlsx)

The magnitude of each signed gene estimate agreed with its three unsigned annotation contributions, with a maximum absolute difference of 8.68 × 10⁻¹⁷. The paper determines direction from the sign of the MAF-weighted LoF effects. The archived tool also specifies a fallback when the gene lacks LoF variants and reports coordinate-marker effects per ALT after fitting on the minor allele. The summary archives lack the training MAFs and per-variant group labels needed to independently reconstruct the published signs. The paper's prediction procedure selects genes with training-set SAIGE-GENE+ P < 2.5 × 10⁻⁶, supplementing to the top ten when necessary. Five binary traits contain nine genes in the deposited tables. The reason for the reduced deposit count is undocumented. Gene-level estimates cannot simply be added to obtain exome-wide heritability because contributions across genes can correlate. [Methods](https://doi.org/10.1038/s41588-026-02705-9) · [Archived code](https://doi.org/10.5281/zenodo.20933696) · [Archive audit](STUDY-SUMMARIES.json)

## Lipid estimates in the figures

All 159 signed values in Figure 2 could be matched one-to-one to the values in the public release, within 0.02 PDF points on the calibrated vertical axis. Several points near zero are too close to resolve their gene identities from height alone. The archived APOC3 estimates were +0.003590 for HDL cholesterol and −0.007480 for triglycerides. For LDL cholesterol, APOB was −0.02929, PCSK9 −0.005186 and LDLR +0.01333. [Figure and table audit](STUDY-FIGURES.json)

| Figure 2 trait | Plotted values | Top-100 S18 rows matched by gene | Matched unsigned estimates agreeing with S18 before pruning | S18 top-100 genes satisfying the figure’s nominal P cutoff |
|---|---:|---:|---:|---:|
| HDL cholesterol | 45 | 44 | 44 | 45 |
| LDL cholesterol | 69 | 68 | 68 | 68 |
| Triglycerides | 45 | 44 | 44 | 42 |

**Gene identities at several ranks differ when reconstructed from S18.** The signed-value comparison above establishes agreement of the plotted values as a set. Using the S18 P values and threshold to assign genes to individual plot ranks reproduced 43 HDL, 35 LDL and 26 triglyceride values within 0.1 PDF point. The released materials do not resolve every rank. [Calibrated positions, rank matches and discrepancies](STUDY-FIGURES.json)

Figure 3 illustrates mixed directions within genes for HDL cholesterol. The release contains 13 positive and seven negative APOC3 effects, and 128 positive and 116 negative SLC12A3 effects. All 18 rendered APOC3 markers and 233 rendered SLC12A3 markers could be matched one-to-one to deposited genomic positions or category sentinels and effect sizes within 0.8 PDF points on both axes. Two additional APOC3 and 11 additional SLC12A3 rows lack a separate matching mark. Some close marks have several plausible mappings within graphical precision. [Variant comparison](STUDY-FIGURES.json)

## Published predictive performance

On the full reported test sets, Table S2 shows a higher composite-score R² than the SBayesRC common score for all 61 quantitative traits. The median absolute R² increase was 0.00460. AUC increased for 30 of 39 binary traits, with a median difference of 0.000812. Tables S2 and S5 separately support the following numbers. [Prediction audit](STUDY-PREDICTION.json)

| Quantitative trait, own-score top/bottom 0.5% | Common R² | RareEffect R² | Composite R² |
|---|---:|---:|---:|
| HDL cholesterol | 0.6028 | 0.4737 | 0.6619 |
| LDL cholesterol | 0.6046 | 0.6174 | 0.7012 |
| Triglycerides | 0.3626 | 0.3658 | 0.3732 |

Each column selects people at the extremes of its own score. For the separate Table S5 method comparison, the published LDL composite gain was 0.1066 for RareEffect and 0.0273 for PrimateAI-3D. Using the reported rounded whole-test S2 values, RareEffect R² strictly exceeds each burden comparator in 58 of 61 quantitative traits, with one tie for each comparator. The displayed precision cannot establish whether that tie contributes to the paper’s stated 97%. In the full binary test sets, DeLong P < 0.05 favored the composite for 13 of 39 traits with each common score. Neither common-score method had a nominally significant difference for the 0.5% tails. [Performance and DeLong checks](STUDY-PREDICTION.json)

**Ten quantitative improvement counts in Table S4A remain unresolved.** Using the printed S2 R² values for the separate common- and composite-defined tails recovered two of 12 strict relative improvement counts in S4A. The other 48 checks in S4B–E reproduced. S4F would require AUC in a tail defined by the combined common, RareEffect and burden score, which S2 does not release. The receipt preserves each reported and recalculated count, the subgroup definition and the source precision. It also verifies the published direction-concordance fractions in S22 and finds matching signs across sexes for all 30 top lipid-gene entries in S15. [Table checks](STUDY-PREDICTION.json)

## External genotype score

A separate 8,236-base GRCh38 APOC3 region from the NYGC 30× release contained 296 biallelic alleles in 3,202 publicly genotyped people. Ensembl VEP release 116 and the canonical transcript ENST00000227667.8 identified 11 coding or essential-splice alleles. Ten met the scorer's panel MAF < 0.01 (two splice-donor variants, four missense and four synonymous). The more common synonymous allele was excluded. These are release-116 consequence labels, and the original UKB LOFTEE masks are unavailable. [Study input and allele audit](STUDY-APOC3.json) · [IGSR collection](https://www.internationalgenome.org/data-portal/data-collections/1000genomes_30x/) · [Ensembl VEP](https://rest.ensembl.org/documentation/info/vep_region_post)

**The external score assumes direct coordinate-marker effects are per ALT.** The legacy deposit describes `beta` as an estimated effect without naming its effect allele. The archived scorer uses ALT-oriented coordinate effects, and every retained PLINK A1 was verified to equal the public VCF ALT. All ten ALT alleles were minor in this panel. Four had direct triglyceride effects; the other six inherited their group’s collapsed coefficient following upstream scoring behavior. Direct GT-times-effect calculation gave 50 nonzero total scores. Including the category fallbacks changed 16 participant scores. [Regional comparison](STUDY-APOC3.json) · [Packaged and original comparison](STUDY-NATIVE.json)

**The original v1.5.2 PLINK reader changed five APOC3 scores.** Independent decoding matched all 32,020 scored BED calls to the measured VCF genotypes. When the archived R scorer requested the first BIM variant after a loss-of-function variant, its reader skipped seeking to the first marker and consumed the next sequential genotype record. This substituted the ninth marker’s three ALT copies for the first marker’s two. LoF and synonymous scores agreed for every participant. Five missense and total scores differed by up to 0.0615441, and the original returned 48 nonzero totals. Adding the measured, unscored variant `11:116827022:C:A` as the first BIM row preserved all ten scored genotypes and restored exact agreement for all four score fields in all 3,202 participants. For this source release, use a leading variant outside the scored group or verify the original results against independently decoded genotypes. The final native Java scorer exactly reproduced all 12,808 VCF-derived score fields in each panel. The packaged original returned byte-identical output to direct R in each case and warned about the first BIM marker on the affected panel. Whether this reader behavior affected the authors’ UKB estimates remains unknown. [Measured control](STUDY-ORDER-CONTROL.json) · [Original reader](https://github.com/saigegit/SAIGE/blob/365deeff9149fc2b5a66da8fa3799637bcb30af3/src/PLINK.cpp#L194-L221) · [Packaged comparison](STUDY-NATIVE.json)

## Reproduction and recovery

Restore the five immutable author/publisher objects and two public APOC3 reference objects from the generation-specific receipts. The regional bundle includes all VEP responses, the gene and release metadata, and the original IGSR tabix index. The study scripts document the method and source joins. The paper-figure script uses PyMuPDF 1.26.7. Run the reference archive summaries before the supplementary prediction checks, then prepare APOC3. Run `study_order_control.py` with the exact source R script and version-qualified Rscript, followed by `study_package.py <study-root> <jar> --out <fresh-directory>`. Individual scores and full working result tables have private, checksum-verified restoration records. [Author/publisher references](STUDY-REFERENCES.json) · [Regional references](STUDY-APOC3-REFERENCES.json) · [Private retention](STUDY-PRIVATE-RETENTION.json) · [Study scripts](../../../tools/literature/rareeffect)
