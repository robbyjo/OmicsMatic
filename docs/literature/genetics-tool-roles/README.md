# Software roles in human genetics and comparative genomics

These eleven paper–tool records link the authors’ analyses to specific primary-source paragraphs. The full evidence includes section names, versions reported in the methods and paragraph checksums. [Source evidence](SOURCE-ROLES.json)

| Paper | Tool | Version in the article | How the authors used it |
|---|---|---|---|
| [P036](https://doi.org/10.1038/s41586-025-09792-4) | NanoSeq | 3.5.5 | The cancerit NanoSeq 3.5.5 pipeline called somatic variants in normal tissues of individuals exposed to cancer treatment. Whole-genome sequence or a separate NanoSeq sample from the same individual supplied the normal control. |
| [P066](https://doi.org/10.1038/s41586-026-10932-7) | plotsr | Unreported | The authors plotted SyRI structural rearrangements with plotsr after aligning the 22 primary autosomal scaffolds of Nearctic Myotis assemblies using minimap2. |
| [P098](https://doi.org/10.1038/s41588-026-02745-1) | DAVID | 6.8 | DAVID 6.8 grouped enriched Gene Ontology biological-process terms for 666 Group 4 medulloblastoma genes with bivalent enhancers. The authors ranked the clusters, displayed the top ten and followed expression of the resulting neurogenesis genes after KDM2B inhibition. |
| [P103](https://doi.org/10.1038/s41588-025-02400-1) | DAVID | Unreported | The authors used DAVID to identify molecular-function and biological-process terms enriched in known developmental-disorder genes relative to other genes. They retained terms with adjusted P < 0.05 present in at least 10% of known genes and compared 123 novel candidates against them. |
| [P103](https://doi.org/10.1038/s41588-025-02400-1) | popEVE | Unreported | The authors calibrated EVE and ESM-1v missense scores against human population variation to compare variant severity across proteins. They used popEVE scores in per-variant and gene-level analyses of de novo variants in severe developmental disorders and reported 123 novel candidate genes. |
| [P109](https://doi.org/10.1038/s41588-024-01967-5) | plotsr | 1.0.0 | The authors used plotsr 1.0.0 to visualize the haplotype alignments from SyRI 1.6.3 in a comparative analysis of grape assemblies. |
| [P111](https://doi.org/10.1038/s41588-026-02738-0) | NanoSeq | Unreported | The authors used NanoSeq duplex reads to call somatic single-nucleotide variants and indels in normal esophageal tissue. Matched muscle whole-genome sequence supplied the germline control. They retained variants that passed all calling filters. |
| [P147](https://doi.org/10.1038/s41588-025-02370-4) | LTPI | Unreported | LTPI estimated posterior genetic liability from electronic health record phenotypes. The authors evaluated chronic kidney disease prediction in eMERGE and used LTPI scores as phenotypes for nine UK Biobank disease GWAS, selecting up to 30 binary and 20 quantitative traits. REGENIE performed the association tests. |
| [P177](https://doi.org/10.1016/j.ajhg.2024.11.006) | TEMR | Unreported | The authors applied TEMR to estimate effects of 16 biomarkers with at least two genetic instruments on five disease outcomes. They used European summary statistics to inform estimates in East Asian, African and Hispanic/Latino populations. |
| [P205](https://doi.org/10.1016/j.ajhg.2026.05.006) | DiscoDivas | Unreported | DiscoDivas interpolated polygenic scores that had been fine-tuned in different ancestry groups, using distances based on 1000 Genomes principal components. The authors evaluated seven quantitative UK Biobank traits and used All of Us for fine-tuning and UK Biobank and Mass General Brigham for testing coronary artery disease and type 2 diabetes. |
| [P212](https://doi.org/10.1016/j.ajhg.2025.09.003) | APEX | Unreported | APEX mapped eQTLs separately in GTEx and FUSION muscle, using eGene counts to select 40 and 20 PEER factors, respectively. It combined the studies and identified distinct signals using fixed-effect stepwise conditional analysis at P ≤ 10⁻⁵. Apex2R supplied isolated signal statistics for multi-signal genes. |

## Software versions and implementation status

The popEVE article links its archived v1.0.0 source release. The Methods do not pin a runtime release. [Archived source](https://doi.org/10.5281/zenodo.17055823)

DAVID has related enrichment methods in Java. Its clustering and numerical behavior still need comparison with the paper-era service. The other seven software families in this review have pending implementations. [Implementation inventory](../omics-2023-2026/implementation-plan.md)

## SPARK name correction

In P103, SPARK identifies the SFARI autism research cohort that contributed de novo variants. The remaining SPARK mentions in the 250 articles refer to Tecan instruments or a funding program. The evidence record retains all six paragraphs and their meanings. [P103 primary source](https://doi.org/10.1038/s41588-025-02400-1) · [Exclusion evidence](SOURCE-ROLES.json)
