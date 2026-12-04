# ANNOVAR, REVEL and AlphaMissense in 25 studies

The 250-paper review identified ten studies using each tool. The groups overlap across 24 human studies and one broomcorn millet study. Six uses were missing from the previous catalog. The 30 reviewed records describe the annotation, the comparison or filter that consumed it, and the section that supports that interpretation. The toolbox already lists an ANNOVAR adapter and two score lookups. This review adds paper evidence for all three. [Study records](literature/variant-annotation-studies/SOURCE-ROLES.json) · [Paper-by-paper catalog](literature/omics-2023-2026/catalog.md)

| Tool | How the studies used it |
| --- | --- |
| ANNOVAR | Annotated GWAS lead variants and LD partners, assigned coding and splicing consequences, and supplied consequence labels for variant filters. P075 combined hg38 3′-UTR labels with known microRNA-binding sites. P105 named the `refGene`, `avsnp150` and `clinvar_20200316` protocols. P101 annotated a millet VCF before a separate script extracted fourfold-degenerate sites. [P075](https://doi.org/10.1038/s41588-026-02776-8) · [P105](https://doi.org/10.1038/s41588-023-01569-7) · [P101](https://doi.org/10.1038/s41588-023-01571-z) |
| REVEL | Studies used scores in burden masks, predictor votes, variant interpretation and benchmarks. P194 accepted REVEL ≥ 0.773 or CADD ≥ 28.1 for eligible protein-altering consequences. P197 required more than two damaging votes across four predictors. P172 reported an individual MAX missense prediction. [P194](https://doi.org/10.1016/j.ajhg.2026.05.013) · [P197](https://doi.org/10.1016/j.ajhg.2024.09.006) · [P172](https://doi.org/10.1016/j.ajhg.2023.11.010) |
| AlphaMissense | P036 used a strict score cutoff above 0.56 for putative somatic drivers. P154 included the score among 34 DeepRVAT annotations and separately compared a score-only rare-variant model. P204 tested score tertiles and gene-specific mean-score weights using dbNSFP v4. P232 compared JAG1 scores with measured membrane expression. [P036](https://doi.org/10.1038/s41586-025-09792-4) · [P154](https://doi.org/10.1038/s41588-024-01919-z) · [P204](https://doi.org/10.1016/j.ajhg.2025.09.012) · [P232](https://doi.org/10.1016/j.ajhg.2024.06.011) |

## Interpreting and matching the scores

**Coordinate conflict in P196.** The LDB1 study labels positions GRCh37 in Table S4 but gives the Thr359Pro allele on accession `NC_000010.11` as `g.102,108,254T>G`. Resolve the assembly and allele identity before joining this row to a coordinate-indexed score table. For each study, retain the reported transcript, software and annotation database versions, inequality direction and variant eligibility criteria. Where a paper reports only a score, the standalone predictor runtime remains unverified. [P196](https://doi.org/10.1016/j.ajhg.2026.05.012)

P091 compared both scores with measured FGFR enrichment. P103 used REVEL and AlphaMissense in its own popEVE severity comparisons. For P103 the direct evidence lies in Results paragraphs 8 and 11, respectively. Paragraph 7 attributes its ancestry-bias comparison to earlier work. P127 names AlphaMissense in a reference title and reports its own reanalysis with ESM-1v. The reference is recorded in the exclusions. [P091](https://doi.org/10.1038/s41588-025-02431-8) · [P103](https://doi.org/10.1038/s41588-025-02400-1) · [Source roles and exclusions](literature/variant-annotation-studies/SOURCE-ROLES.json)

## Replaying the review

Run this command from the repository root with the directory containing the 250 original `PMC*.xml.gz` files. It checks each article digest, repeats the named-context census and verifies the generated catalog against its frozen baseline. Use `--apply` to write the transition in a checkout with matching catalog files. P075’s primary ANNOVAR evidence is the JATS list item `Par51`, with related evidence in `Par53`. Both XML identifiers and their separate list ordinals remain available in the source record. [P075 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649568/#Par51)

```sh
python tools/literature/variant_annotation_studies_catalog.py --xml-cache /path/to/xml
```
