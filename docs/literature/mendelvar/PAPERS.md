# P120 hypothyroidism locus and Mendelian-gene evidence

Rand et al. used MendelVar to inspect genes within ±1 Mb of 350 index variants, using a 1000 Genomes European reference. They searched OMIM, Human Phenotype Ontology and Disease Ontology descriptions for thyroid- and immune-related terms. Mendelian disease evidence contributed one of five gene-prioritization criteria. [Nature Genetics paper](https://doi.org/10.1038/s41588-025-02410-z) · [Published workbook, Supplementary Tables 1–27](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695664.1/41588_2025_2410_MOESM4_ESM.xlsx)

| Analysis set | Loci | Genes | Interpretation |
|---|---:|---:|---|
| Table 7 index roster | 350 | — | 319 hypothyroidism and 31 TSH-derived leads, with GRCh38 coordinates |
| Article’s Mendelian overlap before multi-method selection | 168 of 350 | 278 | Article-wide report for autoimmune or thyroid disease |
| Article’s prioritization across the five methods | 205 | 259 | Genes supported by at least two methods |
| Released Table 17 across the five methods | 202 | 256 | 256 observed gene–variant rows, with positions labeled GRCh37 |
| Released Table 17 with the Mendelian column marked | 84 of 202 | 107 | Selected genes carrying the column K mark |

Every observed Table 17 score equals the sum of its five marks. There are 198 genes with two marks, 53 with three, three with four and two with all five. The three-gene and three-locus differences between the article and Table 17 remain in the reports. The article does not provide all 278 preselection gene assignments in Table 17. A zero in a Table 17 locus rollup describes the released selection. It cannot establish the absence of a disease association.

## Run the study import

```sh
java -jar omicsmatic.jar mendelvar study \
  --workbook 41588_2025_2410_MOESM4_ESM.xlsx --out p120-study
```

The importer writes the 350 lead variants, the five evidence marks and both scores for each Table 17 row, the flagged rows, and a rollup of every Table 7 index variant. `lead_variants.tsv` preserves the lead alleles, reported effects and sample sizes alongside the GRCh38 positions. `prioritization.tsv` and `mendelian_pairs.tsv` preserve the Table 17 GRCh37 positions and transcript coordinates. Source row numbers link the tables back to the workbook. `summary.json` reports both source populations and separate per-method counts. [Archive generations and restore instructions](STUDY-REFERENCES.json) · [Source code for independent workbook verification](../../../tools/literature/mendelvar/verify_p120_study.py)

**Check the build before comparing coordinates.** Join the workbook tables by the original rsID. The released hypothyroidism GWAS, GCST90572791, excludes 23andMe and reports 1-based GRCh37 coordinates. All 350 index rsIDs occurred exactly once in its 34,556,406 rows. Of the 202 index variants with a nominal GRCh37 Table 17 position, 195 agree and seven differ. For all seven, the signed offset from the Table 7 GRCh38 number to the released GRCh37 position equals the offset from that release position to the nominal Table 17 number. The records preserve all three coordinates and leave their cause unresolved. The other 148 leads have no Table 17 coordinate. Allele order agrees for 188 leads and is reversed for 162. Align the alleles before comparing effects. Recovering estimates from the complete discovery sample requires the relevant controlled 23andMe data. [GWAS Catalog release and metadata](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90572001-GCST90573000/GCST90572791/) · [All-release checks and seven disagreements](PUBLIC-RELEASE-CHECK.json) · [Generation-pinned public release](PUBLIC-GWAS-REFERENCE.json)

## Compare an annotation run

```sh
java -jar omicsmatic.jar mendelvar study \
  --workbook 41588_2025_2410_MOESM4_ESM.xlsx \
  --compare disease_overlap.txt --out p120-comparison
```

The comparison accepts a tab-separated source with unique header fields `ID` and `gene_name`, including the original/native overlap output and its literal-keyword selection. It compares exact identifier–gene pairs to Table 17's Mendelian flags. `comparison.tsv` retains shared, published-only and comparison-only pairs and counts repeated records in the supplied file. Two annotations of the same pair contribute two input records and one distinct pair.

The original software intersected the 350 P120 windows with the study-specific reference projection available from the earlier Yap dataset. The projection contains 858 genes and 2,134 annotation records. It returned 981 records and 381 distinct variant–gene pairs. Eighteen pairs appear among the 107 published Table 17 Mendelian pairs, with 89 published-only and 363 comparison-only pairs. This comparison uses the available historical projection and a selected publication table. It does not measure sensitivity, specificity or recovery of the paper’s entire disease reference. Use a separately authorized full annotation reference to investigate broader coverage. [Packaged workbook and pair comparison](STUDY-VALIDATION.json) · [Original standalone software](https://github.com/MRCIEU/mendelvar_standalone)

The published three-keyword screen on the partial reference produced the following separate comparisons. Literal matching uses the original available text fields. Ontology-assisted matching also uses names and definitions for explicitly mapped term IDs in the dated ontologies. It admitted 46 additional distinct pairs while recovering the same 16 published pairs. Each complete comparison was checked independently against the workbook and its actual source records. [Keyword comparison evidence](STUDY-KEYWORD-COMPARISONS.json)

| Reference processing | Source rows | Distinct pairs | Both | Published only | Reference only |
|---|---:|---:|---:|---:|---:|
| Original direct overlap | 981 | 381 | 18 | 89 | 363 |
| Literal keyword review | 74 | 49 | 16 | 91 | 33 |
| Ontology-assisted keyword review | 133 | 95 | 16 | 91 | 79 |

The private results archive contains the measured comparison of 350 public-release variants and the three sets of gene–variant pair classifications. All six members, including the manifest and source note, passed read-back. The public Git record contains aggregate counts, input and output hashes, and the seven coordinate disagreements. [Private restoration record](STUDY-RESULTS-ARCHIVE.json)

**Missing or malformed input.** Exit 3 records a skipped analysis. Restore the named original workbook or requested comparison table from the verified location. Exit 2 records a failure. Check the ST7/ST17 headers, build footnotes, evidence marks, pair-file columns and destination. Read `WARNINGS.md` and retry with a new output directory. The study importer consumes published flags without redistributing underlying OMIM descriptions. Users who build a full OMIM-enabled reference must supply their own authorized data. [Original reference setup](https://github.com/MRCIEU/mendelvar_standalone/blob/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/mendelvar_initial_setup.md)
