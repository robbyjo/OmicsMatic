# DRAGEN in four omics and GWAS studies

## Review the released trio-study tables

```sh
omicsmatic dragen released-variants --study P208 --input P208.xlsx --out cp-primary
omicsmatic dragen released-variants --study P208 --input P208.xlsx --max-af 0.0001 --out cp-strict
omicsmatic dragen released-variants --study P222 --input P222.xlsx --out prkci
```

The native command reads P208 Table S4 or P222 Table S3 (worksheet `Sheet1`) directly from the journal’s supplementary workbook. It also reads a tab-separated worksheet export with the original headers. `rows.tsv` retains source order, hg38 alleles, the reported population frequency and the strict cutoff decision for each observation. `summary.tsv` counts observations, distinct alleles and genes. A site key comprises chromosome, position, reference and alternate allele. A blank frequency has an NA decision. The program keeps it separate from zero. Existing outputs require a new destination. [P208 original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808955.2/NIHMS2115151-supplement-MMC2.xlsx) · [P222 original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12510259.2/mmc2.xlsx)

**Raw call verification requires the underlying pedigrees and variant files.** These public workbooks list selected observations and downstream annotations. Neither supplies per-sample GT, GQ, DP, AD, AB, FT, DN, DQ or site QUAL. They support checks of allele frequencies, recurrence, source cohorts and inheritance labels. Estimating pipeline sensitivity or precision requires an appropriate truth set and access to the original called sites. The scientific comparison used public sources only. [Source results](STUDY-RESULTS.json) · [Command and runtime setup](README.md)

### P208 · Coding de novo variants in cleft palate

The authors used the BaseSpace DRAGEN Germline 3.7.5 aligner and caller to generate CPSeq gVCFs. The joint caller used those gVCFs and a pedigree to produce each family’s candidate de novo tags. GMKF had separate pipelines, including GATK for some sites, and the paper analyzed additional DDD data. The authors required DQ >2 and described site quality as “a quality score of 30”. They set genotypes with GQ <20 or DP <10 to missing, required both parents to have passing homozygous-reference genotypes and required parental allele balance <0.05. The site-quality comparison operator is unspecified. The workbooks preserve the authors’ cohort labels. [AJHG Methods](https://doi.org/10.1016/j.ajhg.2025.09.009)

Table S4 contains 1,101 observations in 998 genes, or 1.346 observations per published trio across 818 trios. There are 1,098 distinct hg38 alleles and 684 observations (62.1%) with published maximum frequency zero. All 1,101 pass the study’s full-analysis cutoff of <0.1% in the released `max_AF` field. The <0.01% sensitivity threshold retains 908, with 36 exactly at the cutoff and 157 above it. [Table S4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808955.2/NIHMS2115151-supplement-MMC2.xlsx) · [Computed summaries](STUDY-RESULTS.json)

| Released cohort label | Observations | Below 0.01% | Exactly 0.01% |
| --- | ---: | ---: | ---: |
| CP | 542 | 441 | 20 |
| DDD | 508 | 422 | 15 |
| GMKF | 48 | 42 | 1 |
| VWS | 3 | 3 | 0 |

Across the full table, the authors classified 713 observations as missense, 166 as loss of function and 222 as synonymous. Combining missense and loss of function in Table S4 yields 879 observations in 793 gene labels. The full-cohort denovolyzeR results in Table S9 sum to 874 protein-altering observations across 788 gene rows. Both give 166 loss-of-function observations. On the exact original gene labels, 14 Table S9 rows differ from the Table S4 protein-altering or loss-of-function counts. Use the working definitions and table corresponding to each result. [Original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808955.2/NIHMS2115151-supplement-MMC2.xlsx)

### P222 · PRKCI and Van der Woude syndrome

P222 likewise named BaseSpace DRAGEN Germline 3.7.5, with separate joint calling of trio gVCFs and pedigree data for candidate de novo variants. The authors described the same site-quality wording, DQ, genotype quality, read depth and parental allele-balance criteria. They retained candidates with MAF <0.5% in gnomAD exomes v2.1.1 or gnomAD v3.1.2. The source table’s `gnomAD_max` field represents an already summarized frequency. [AJHG Methods](https://doi.org/10.1016/j.ajhg.2025.08.008)

Table S3 contains 73 observations of 49 distinct PRKCI alleles. All 73 reported frequencies pass <0.5%. The table labels seven observations de novo (four distinct alleles), 26 inherited, 39 unknown and one suspected de novo. The authors describe two p.Asn383Ser observations in nine complete VWS trios and a third individual whose variant was confirmed by targeted Sanger sequencing and excluded from their WGS enrichment analysis. Across all cohorts in Table S3, p.Asn383Ser appears five times, with four de novo labels and one suspected. These denominators answer different questions. [Paper and results](https://doi.org/10.1016/j.ajhg.2025.08.008) · [Original Table S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12510259.2/mmc2.xlsx)

The papers share two released hg38 PRKCI alleles. The p.Tyr136Cys allele occurs once in each table. The p.Asn383Ser allele occurs twice in P208 and five times in P222. The studies include overlapping recruitment cohorts. There is no public participant-level link that would establish independent replication for these matches. [Cross-study aggregation](STUDY-RESULTS.json)

## P029 and P073 · RNA preprocessing

P029 used the BaseSpace DRAGEN RNA app to align yeast reads to *S. cerevisiae* R64-1-1 after BCL Convert demultiplexing. Rsubread featureCounts produced the released gene counts. The GEO series has 15 samples, and the public matrix includes 7,127 distinct features, 15 sample columns and 185,175,095 total counts. The app version, original alignment options and BAM outputs are unverified. [Paper Methods](https://doi.org/10.1038/s41586-025-09834-x) · [GEO GSE303345](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303345)

P073 listed DRAGEN 3.8.4, Cell Ranger 7.0.1 and Freemuxlet jointly for preprocessing and QC of pooled 10x PBMC libraries, including doublet identification and demultiplexing. The paragraph gives GENCODE release 32 but does not assign a specific command or output to DRAGEN. A search of all 72 UTF-8-readable files in the authors’ pinned public code archive found no occurrences of `dragen`, `cellranger` or `freemuxlet` under case-insensitive matching. The downstream public matrix and figures cannot identify which program performed each jointly attributed step. [Nature Genetics Methods](https://doi.org/10.1038/s41588-024-02019-8) · [Authors’ code revision](https://github.com/boxiangliulab/AIDA_phase1_sQTL/tree/81c54ad947c843d78255ba8ac623f79a6863df43)

## Reproduce the source checks

Run from the repository root with Python 3 and openpyxl 3.1.5. The first command restores or verifies the nine public source files. The second requires the three native outputs in `p208-primary`, `p208-strict` and `p222-primary` beneath the supplied directory.

```sh
python -B tools/literature/dragen/study.py public-inputs public-result.json --fetch
python -B tools/literature/dragen/study.py public-inputs compared.json --compare new-runs
```

The reference manifest contains restoration commands by exact GCS generation. The independent comparison checks every emitted source row, quantitative field, classification, frequency decision and summary count against the original workbooks. [Source verifier](../../../tools/literature/dragen/study.py) · [Input pins](STUDY-INPUTS.json) · [GCS restoration](STUDY-REFERENCES.json) · [Packaged comparison](STUDY-PACKAGED.json)
