# Ballgown in P223

[Native expression commands](NATIVE.md) · [Original R commands and dependencies](ORIGINAL.md)

P223, *RNA variant assessment using transactivation and transdifferentiation*, names Ballgown alongside HISAT2 and StringTie in its short-read GRCh38 workflow. The authors assign read counting to Salmon, differential-expression testing to edgeR and gene-symbol lookup to biomaRt. The paper leaves the Ballgown edition, functions and settings unspecified. Reference 54, attached to the three tool names, describes HISAT2. The public data statement links GSE272900 and makes the remaining RNA-sequencing data available on request subject to participant consent. The article links a GitHub repository within its separate single-cell analysis. The published URL and its GitHub API resource returned HTTP 404 during this audit. [P223 and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339655/) · [GEO deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE272900) · [Author-linked repository](https://github.com/ryanlister/RNA-variant-assessment-Nicolas-et-al-2024-)

P223 supplied the sole direct Ballgown use across the 250 frozen articles. P102 includes Ballgown in the title of reference 73, the Pertea et al. protocol. [Full-corpus source audit](STUDY-SOURCE-ROLES.json)

## What the P223 submission contains

The 16 GEO supplementary files contain five Salmon gene fields, including TPM and estimated read count. Table S16 supplies 33,815 Ensembl gene rows and 16 TPM columns. GEO uses 35,940 distinct gene names per library. The sample titles and workbook column headers agree on four replicates at each of days 0, 10, 20 and 26. The caption calls the third collection day 21. The comparison follows the measurement column headers and GEO titles. [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE272900) · [S16 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11339655.1/mmc2.xlsx)

| P223 table comparison | Result |
| --- | ---: |
| Unique symbols found in both sources | 27,728 |
| S16 rows with a missing symbol / duplicated symbol / unique unmatched symbol | 238 / 3,091 / 2,758 |
| TPM comparisons across 16 matching columns | 443,648 |
| Identical values | 262,008 |
| Absolute difference at most 0.0005 TPM | 441,610 |
| Absolute difference exceeding 0.5 TPM | 292 |

The verifier joins exact, unique gene symbols and preserves discrepancies. The submitter’s 16 gene tables and the supplement do not provide the five StringTie ctab files or an independently identified historical Ballgown result. Recovering that run would require the authors’ ctab tables and analysis settings. The comparisons above establish how the public TPM tables agree. [Source checksums, exclusions and tolerance counts](STUDY-PUBLISHED.json)

## Independent measured human RNA benchmark

The Griffith Lab 2024 workshop distributed original StringTie ctab files for three Universal Human Reference RNA libraries and three Human Brain Reference RNA libraries, with six saved Ballgown result tables. These pooled references have a known source contrast and a historical numerical result for each feature. The frozen analysis script runs `stattest` on gene and transcript FPKM, with reference level HBR, and tests a second object after retaining transcript sample variance greater than one. The nominal lists use unadjusted P below 0.05 on the filtered model. [2024 analysis script](https://github.com/griffithlab/rnabio.org/blob/339c41348daacda886cbcf97b0181fb449a8d3da/_posts/0003-03-01-Differential_Expression-Ballgown.md) · [Griffith Lab archive](https://genomedata.org/rnaseq-tutorial/results/cbw2024/)

| Archived result set | Genes | Transcripts |
| --- | ---: | ---: |
| Full | 1,410 | 4,564 |
| After variance filtering | 830 | 2,924 |
| Filtered, nominal P below 0.05 | 314 | 443 |

Direct upstream Ballgown 2.36.0, a contemporaneous comparator, and 2.46.0 reproduced the feature sets in all six stored outputs. For both editions all nominal and FDR decisions agree. The largest absolute P-value difference was 2.00 × 10⁻¹⁵ and the adjusted P values agreed numerically throughout. The two direct R releases produced identical numerical values. The historical receipt measures numeric and missing-value agreement for every fold change, P value and adjusted P value. This exercise validates the named statistical operations using independent pooled reference RNA. [Full comparisons by edition and feature](STUDY-HISTORICAL.json)

## Packaged comparison

The verified JAR passed 25 operations on the same six reference libraries. Its 13 native extraction routes covered 736,476 gene, transcript, exon and intron expression cells. Every feature ID, feature order, sample label and sample order agreed with each R release. Across those cells 734,189 values agreed exactly and the largest scaled difference was 4.87 × 10⁻¹⁵. The original-R adapter reproduced four gene/transcript expression matrices and eight full or variance-filtered tests across the two releases. Each of the four filtered fits retained 2,924 transcripts and reproduced its archived nominal subset. [Packaged comparison](STUDY-QUALIFICATION.json)

## Restore and reproduce

The reusable ZIP contains 30 original ctab files, six original result tables, their source archive inventory and the historical protocol text. The 3,348,811,490-byte source archive was read in full. Its SHA-256 is `b3134cf8d1165d6ec04413af6b984f96c326ae1b48f4c16bdc60b3c6889430c4`. [Generation, 36 member checksums and restore instructions](STUDY-REFERENCES.json)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/ballgown/griffith-cbw-2024/cbw2024-reference-rna-ballgown.zip#1796924727395515' benchmark.zip
printf '%s  %s\n' cc9c32745a594cca92bba1eefc50d6e167bf36a986af457c9bdfe7dc35662e78 benchmark.zip | sha256sum --check
unzip -q benchmark.zip -d workshop
R_LIBS_USER="$BALLGOWN_236_LIB" Rscript --vanilla tools/literature/ballgown/study_direct.R workshop direct236
R_LIBS_USER="$BALLGOWN_246_LIB" Rscript --vanilla tools/literature/ballgown/study_direct.R workshop direct246
python3 tools/literature/ballgown/study_historical.py --reported workshop/reported --direct236 direct236 --direct246 direct246 --out historical.json
python3 tools/literature/ballgown/study_packaged.py --jar "$OMICS_JAR" --direct236 direct236 --direct246 direct246 --lib236 "$BALLGOWN_236_LIB" --lib246 "$BALLGOWN_246_LIB" --reported workshop/reported --work packaged --out qualification.json
```

Set the two library variables to the directories containing the named R package releases and `OMICS_JAR` to the tested project JAR. Use new output paths. For the publication-source comparison, `study_published.py --sources PRIVATE_DIR --out p223.json` retrieves the published inputs and requires R with readxl. It emits technical aggregate checks only.

The separate [P223 chromosome 22 read comparison](P223-READS.md) uses paired spots from each of the 16 public neuronal libraries.

## Storage after validation

Across the five cleanup operations, measured free space increased by 11,599,073,280 bytes (10.80 GiB). The public genome index and benchmark are restorable from the GCS generations in their manifests. The authorized study host retains the original P223 read prefixes, StringTie tables and native expression matrices. The 162 retained files were verified before removing the temporary analysis directory. [Retained study data](P223-RETAINED.json)

[Windows build](CLEANUP-BUILD.json) · [Native tests](CLEANUP-NATIVE.json) · [Original R](CLEANUP-ORIGINAL.json) · [Public benchmark](STUDY-CLEANUP.json) · [P223 read analysis](CLEANUP-P223-READS.json)
