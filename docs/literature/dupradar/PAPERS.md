# dupRadar in the 250-paper catalog

Katsoula et al. jointly credit Picard and dupRadar for marking optical duplicates in bulk RNA-seq from osteoarthritis cartilage. P182 is the only direct dupRadar use in the 250 frozen papers. The authors report STAR 2.7.9a, Subread 2.0.3 and Ensembl GRCh38 release 105. Their Methods leave the dupRadar and Picard versions, commands, source of the duplicate flags and any model or exclusion threshold unspecified. The upstream `markDuplicates` wrapper can call Picard or bamUtil. A different function, `analyzeDuprates`, reads the existing flags to estimate duplication by gene and expression level. The paper does not distinguish these functions. [Paper](https://doi.org/10.1016/j.ajhg.2024.10.019) · [Original dupRadar method](https://doi.org/10.1186/s12859-016-1276-2) · [Corpus audit](SOURCE-ROLES.json)

## What the cartilage study published

Supplementary Figure S3 contains a sample-level result. The bottom-right panel colours the expression PCA by `Duplication_pct_picard_dupradar`. Its printed colour-scale ticks are 0.2, 0.4, 0.6 and 0.8. The axes explain 29.81% and 11.01% of the expression variation. Notebook 1 loads `cartilage_info_counts_raw.RData`, selects that covariate, and constructs the figure. The public code share had 50 entries and 24 inspectable code files. Its inventory omitted that input object, original marking logs, per-gene duplication table and fitted expression-dependent curve. The published panel supplies neither individual values nor a QC decision threshold. [Supplementary Figure S3, page 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC11639091.1/mmc1.pdf#page=4) · [Authors’ code](https://hmgubox2.helmholtz-muenchen.de/index.php/s/Manuscript_code) · [Source checks](STUDY-PUBLICATION.json)

Supplementary Figure S1 panel A labels its measure `Duplication_pct_fastp`. Table S1 reports seven technical covariates across 498 post-QC cartilage samples and omits duplication. The paper directs users to EGA for sequencing batches 1–3. A study-specific replay requires authorized duplicate-marked alignments or the original marking workflow, the matching release-105 annotation and the authors’ analysis settings. [Figure S1, page 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11639091.1/mmc1.pdf#page=2) · [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11639091.1/mmc2.xlsx) · [EGA batch 1](https://ega-archive.org/datasets/EGAD00001005215) · [EGA batch 2](https://ega-archive.org/datasets/EGAD00001003355) · [EGA batch 3](https://ega-archive.org/datasets/EGAD00001001331)

## Independent human RNA-seq benchmark

Four public paired-end HeLa control lanes represent two biological replicates in E-MTAB-1147. The Bioconductor reference contains their original TopHat 2.0.8b alignments restricted to hg19 chromosome 14. We used 42,646 exon records covering 2,244 genes in matching GENCODE v19. All 3,329,858 input alignment records originally had the duplicate flag clear. To run Picard 3.2.0, we provided a read-group and library identifier for each lane. Picard marked 417,014 records. The public read names are accession-based and omit flow-cell coordinates, so optical clustering was disabled. The measured duplicates therefore support a test of flag-based RNA-seq QC. [Expression study](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-1147) · [Bioconductor BAM reference](https://doi.org/10.18129/B9.bioc.RNAseqData.HNRNPC.bam.chr14) · [Input preparation and measured marking](STUDY-INPUTS.json) · [Immutable reference recovery](STUDY-REFERENCES.json)

| Control lane | Biological replicate | Assigned unique-mapping fragments | Duplicate fragments among assigned | Expressed genes in fit |
| --- | ---: | ---: | ---: | ---: |
| ERR127306 | 1 | 337,298 | 45,633 | 698 |
| ERR127307 | 1 | 370,433 | 51,834 | 701 |
| ERR127308 | 2 | 368,550 | 51,652 | 699 |
| ERR127309 | 2 | 330,173 | 42,630 | 702 |

Each release was tested on seven BAM/strand combinations: all four Picard-marked, unstranded controls, two opposite strand settings on ERR127306, and its original unmarked BAM. In the latter control all per-gene duplicate counts were zero. For each release, the original R fit returned a last iterate after 25 iterations with convergence false. The original adapter returned `FAIL2` when a fit was explicitly requested. Rerunning without `--fit` or `--plot` returned the complete counts. Native `fit` retains the final iteration and flags the nonconvergence. For such a result, inspect duplicate flags, annotation and library strand choice before interpreting the coefficients. [Package behavior](ORIGINAL.md) · [Native behavior](NATIVE.md)

The original implementations were dupRadar 1.36.0 with Rsubread 2.20.0 and dupRadar 1.44.0 with Rsubread 2.28.0, both run in R 4.6.2. Their direct per-gene tables agreed on all seven cases. Each packaged implementation matched 31,416 gene rows across both releases, including 365,364 finite numeric cells and 43,044 expected missing cells. The maximum scaled native rate discrepancy was 4.95 × 10⁻¹⁵. Fitted probabilities for 9,796 observations, including the labelled last iterates, agreed to 2.23 × 10⁻¹⁵ absolute error. In the four marked, unstranded lanes, the fitted odds multiplier per tenfold increase in reads per kilobase ranged from 3.28 to 4.07. The sample-level cartilage covariate in Figure S3 and these gene-level control-library fits have different inputs and units. [Final package comparison](STUDY-FINAL-COMPARISON.json) · [Earlier package comparison](STUDY-COMPARISON.json)

## Reproduce

A fresh working directory needs Python 3.11+, curl, samtools, Java 17+ for Picard and Java 21 for OmicsMatic, R with both upstream library pairs, and a verified OmicsMatic JAR. `study_inputs.py` validates all downloaded sources and prepares the marked BAMs. Exact copies of the four original BAMs, chr14 GTF and lane design are also available in the GCS manifest. The `original-package` run verifies both the expected unmarked-fit failure and the counts-only recovery. [Restoration manifest](STUDY-REFERENCES.json) · [Original runtime setup](ORIGINAL.md)

```bash
set -euo pipefail
TOOLS=/absolute/path/to/checkout/tools/literature/dupradar
STAGE=/absolute/path/to/new-workspace
CURRENT_LIB=/absolute/path/to/dupradar-1.44.0-library
OLD_LIB=/absolute/path/to/dupradar-1.36.0-library
JAR=/absolute/path/to/omicsmatic-0.4.1.jar
JAR_SHA=1d9a973eb2a06ef2dbf4e388ef3ef011931d38b898d2711b2d548fa27041422e
mkdir "$STAGE"
python3 -B "$TOOLS/study_inputs.py" "$STAGE"
for mode in direct original-package native-package; do
  python3 -B "$TOOLS/study_runs.py" "$STAGE" "$mode" --current-lib "$CURRENT_LIB" \
    --historical-lib "$OLD_LIB" --jar "$JAR" --jar-sha "$JAR_SHA"
done
python3 -B "$TOOLS/study_compare.py" "$STAGE" --jar "$JAR"
```
