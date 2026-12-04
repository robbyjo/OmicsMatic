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

## Checking published variant scores

In the LDB1 study, the Java lookup recovered all four published REVEL and AlphaMissense score pairs, preserved missing scores for five more single-nucleotide variants, and recognized two absent alleles. Nine additional unscored entries were deletions or other non-SNV representations. The GRCh37 heading in Table S4 conflicts with the GRCh38 chromosome accession for p.Thr359Pro. Its reference base and score pair (REVEL 0.77, AlphaMissense 0.990) were verified under GRCh38. Use the row's RefSeq accession to choose the assembly. [Table S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC13504347.1/mmc2.xlsx) · [Lookup results](literature/variant-annotation-studies/LDB1-LOOKUP.json) · [Reference recovery](literature/variant-annotation-studies/LDB1-REFERENCE-GCS.json)

For the JAG1 membrane-expression study, all 2,832 genomic reference alleles matched GRCh38. The Java lookup returned AlphaMissense scores for all 2,194 missense alleles using the authors’ cited Hege Lab resource. These represent 1,969 distinct protein substitutions. Their mean score was 0.526. The abnormal or likely abnormal group in the supplementary worksheet had a mean of 0.732. [Study methods and Figure 5B](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339624/#fig5) · [Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339624.1/mmc2.xlsx) · [Score export documentation](https://alphamissense.hegelab.org/help)

**Figure 5B has an unresolved denominator.** Table S2 labels 261 missense alleles abnormal and 178 likely abnormal, totaling 439. The paper reports 435. The recalculation uses the worksheet groups, which overlap because the authors’ comparator contains all missense alleles. The two-sided unpaired t test gave *p* = 3.41 × 10⁻²⁶ with pooled variances and *p* = 5.73 × 10⁻²⁶ with Welch’s test. The paper does not specify a variance assumption. The authors’ plotted allele list is needed to identify the four-row difference. [Results and counts](literature/variant-annotation-studies/JAG1-LOOKUP.json) · [Reference recovery](literature/variant-annotation-studies/JAG1-REFERENCE-GCS.json)

To rerun the JAG1 comparison offline, restore the workbook, per-protein score table and GRCh38 sequence to one directory using the generation-specific commands. The replay uses the packaged annotation commands and base R. For LDB1, the replay verifies the source workbook, RefSeq bases and both genome builds. Use a new output directory for each comparison.

```sh
python tools/literature/jag1_annotation_lookup.py --jar omicsmatic.jar --restore-dir restored-jag1 --work jag1-run
python tools/literature/ldb1_annotation_lookup.py --jar omicsmatic.jar --work ldb1-run
```

**If the JAG1 replay is skipped**, supply an installed Java or R executable with `--java` or `--rscript` and rerun. Exit 3 identifies an unavailable executable. Exit 2 reports a failed comparison or file error. Check the source checksums and use a fresh working directory.
