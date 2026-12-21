# Classify human genomic intervals with RefSeq

Use `refgene annotate` for ANNOVAR-style region calls from a human transcript table. It runs locally in Java and reports every matching transcript as well as the highest-priority region and corresponding genes. For intergenic intervals it reports the closest flanking genes in both genomic directions.

**Check the assembly, release and interval before using a call.** Exonic means overlap with a coding exon. Synonymous changes are included. A location alone cannot establish a protein change, a disease association or a clinical interpretation. Protein consequences, reference sequence checks, transcript translation, population frequencies, LD, CADD and the original ANNOVAR executable are outside this command.

## Inputs and replay

Use a literal tab-separated table with these five column names. Additional columns are ignored.

| Column | Required values |
| --- | --- |
| id | Unique observation ID. Give repeated observations separate IDs. |
| build | GRCh37 or GRCh38, identical to `--build` in every row. |
| chrom | Human chromosomes 1–22, X, Y or MT. The chr prefix is optional. M maps to MT. |
| start, end | One-based inclusive coordinates in genomic order. Use equal values for a single point. |

Use a headerless, 16-column UCSC refGene table with the leading bin, transcript in field 2 and gene symbol in field 13. Both [hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz) and [hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/refGene.txt.gz) are available from UCSC. The two tested files date to 18 August 2020. A known file from the opposite build fails. For a custom file, verify assembly, release, coverage and gene names yourself. An unrepresented chromosome fails to prevent false intergenic calls. Never mix assemblies or use an unreviewed VCF anchor as a deletion span.

The [verifier](../../tools/literature/refgene/verify.py) uses Python 3.11 or newer with the standard library. From the project root, replace omicsmatic.jar with the executable path. It checks the [five source files](../../tools/literature/refgene/references.json) by size and SHA-256. For offline use supply `--refs DIR` containing those exact filenames. Omit `--examples` for an aggregate report alone. Keep example data private.

```sh
python -B tools/literature/refgene/verify.py --jar omicsmatic.jar --out comparison.json --examples data
java -jar omicsmatic.jar refgene annotate --build GRCh38 --refgene data/hg38.refGene.txt.gz --input data/R037.tsv --out novel
java -jar omicsmatic.jar refgene annotate --build GRCh37 --refgene data/hg19.refGene.txt.gz --input data/P088.tsv --out leads
java -jar omicsmatic.jar refgene annotate --build GRCh38 --refgene data/hg38.refGene.txt.gz --input data/P208.tsv --out coding
```

## Interpret the tables

**Read WARNINGS.md and analysis-status.json first.** For SKIP3 restore the required input. For FAIL2 correct the column, assembly, duplicate ID, transcript definition or coordinate error. Retry in a new directory. A rejected analysis leaves no result tables.

* **regions.tsv** preserves observation order. The function and genes columns retain all winning ties, separated by semicolons. The coding_or_splice flag includes any winning exonic or splicing call. Dots indicate inapplicable or absent flanks. Flank distances count the first base outside the transcript as one and use the closest interval edge. The search has no maximum flank distance. Use the reported distances before assigning a gene.
* **transcripts.tsv** lists nearby transcript definitions, their original line numbers, one-based spans, strand and matching categories. Selected rows contributed to the winning call. Use this table to review overlapping genes, tied categories and lower-priority evidence. Intergenic observations have no nearby transcript rows.

The implementation converts [UCSC coordinates](https://genome.ucsc.edu/FAQ/FAQformat.html#format9) from zero-based half-open spans. It follows [ANNOVAR’s region priorities](https://annovar.openbioinformatics.org/en/latest/user-guide/gene/) with explicit rules for noncoding subcategories. It skips alternate contigs and suppresses noncoding isoforms of genes with a coding definition on canonical chromosomes. The default splice window covers two bases **inside the intron** at each exon boundary. Adjacent exon blocks have no intervening intron. Upstream and downstream extend 1,000 bases outside a transcript in strand order. Use `--splice N` and `--near N` to change these windows. Zero disables the corresponding window.

Priority decreases down this table. Within a row, multiple qualifying labels can coexist.

| Priority | Region |
| --- | --- |
| 1 | exonic, splicing |
| 2–4 | ncRNA_exonic, then ncRNA_splicing, then ncRNA_intronic |
| 5 | UTR5, UTR3 |
| 6 | intronic |
| 7 | upstream, downstream |
| 8 | intergenic |

## Agreement with the studies

An [independent Python calculation](../../tools/literature/refgene/oracle.py) scans each chromosome and checks all 12 fields in regions.tsv across 1,324 observations. Agreement with this independent calculation is separate from agreement with an older study. Inspect the per-study differing_rows and different_gene_rows in comparison.json. Identifiers give the supplementary table and one-based workbook row.

| Study and source | Region agreement | Interpretation |
| --- | --- | --- |
| [R037](https://doi.org/10.1038/s41586-025-09350-y), [Table S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/41586_2025_9350_MOESM3_ESM.xlsx) | 95 of 95 | All 12 exonic calls match. Table S4 positions for rs429358 and rs7412 support GRCh38. The study supplies effect and non-effect alleles, so the comparison uses reported positions, including nine indel anchors. |
| [P088](https://doi.org/10.1038/s41588-024-01975-5), [Tables 6 and 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631763.1/41588_2024_1975_MOESM4_ESM.xlsx) | 111 of 128 | These GRCh37 sheets contain 45 and 83 lead rows. Retain repeats between analyses. The [FUMA methods](https://www.nature.com/articles/s41467-017-01261-5) describe Ensembl annotations. Treat RefSeq as a cross-reference comparison. The historical gene definitions and LD-partner prioritization remain unverified. |
| [P208](https://doi.org/10.1016/j.ajhg.2025.09.009), [Table S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808955.1/mmc2.xlsx) | 1,090 of 1,101 | The source contains 1,098 distinct alleles. Compare the 26 splicing labels to splicing and all other reported coding effects to exonic. Keep two exonic and splicing ties distinct. Of 1,101 observations, 1,094 pass the region screen. |

**R037 has one flank discrepancy.** In S5 row 69 the authors give NONE for the left flank. The unbounded search returns MTRNR2L1 at 4,345,792 bases. Both report LOC105371703 on the right. The study’s exact distance policy is unresolved.

**P208 needs transcript review.** Exclude the shared allele prefix to locate the 72 deletions. For 28 insertions use the last shared base as the left flank. These are explicit coordinate choices. The workbook’s original gene field agrees on 1,046 rows. A further 46 match the separate approved-symbol column and six include the reported gene among tied genes. Rows 16, 217 and 967 remain unresolved. No aliases are silently rewritten. The region screen retains synonymous variants, so compare protein-altering counts only after applying additional evidence.
