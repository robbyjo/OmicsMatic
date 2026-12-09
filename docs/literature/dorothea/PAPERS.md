# DoRothEA in the 250-paper review

P169, a human colorectal-cancer GWAS, is the sole paper in the fixed corpus that names DoRothEA. We verified all 250 full-text XML digests and searched the complete article text, including references. P025 matched an author’s given name. P169 also names the resource in its data-availability statement. The direct methods match is paragraph 51, **Methods / Gene evidence**. The authors used previously identified human transcription-factor (TF)–target interactions from DoRothEA and OmniPath to annotate genes in oncoEnrichR 1.4.2.1. They describe evidence from curated literature, ChIP–seq, binding motifs and expression-based inference, including tumor expression from TCGA and normal-tissue expression from GTEx. [Study](https://www.nature.com/articles/s41588-024-01900-w) · [Fixed-corpus screen and paragraph hash](SOURCE-ROLES.json)

Supplementary Fig. 7 shows pan-cancer interactions with both endpoints in the query in panel A, global interactions with both endpoints in panel B, and pan-cancer interactions with one endpoint in panel C. The exact DoRothEA release, confidence cutoff, plotting inputs and full plotted edge lists are unreported. The named Galaxy wrapper runs oncoEnrichR 1.4.2 and defaults to minimum confidence D, retaining A through D. We applied that default to the public inputs. The paper’s separate motif enrichment in open chromatin uses JASPAR 2022 and ATAC-seq with TOBIAS. The DoRothEA methods paragraph describes target annotation and supplies no TF activity statistic or enrichment test. [Supplementary Fig. 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525171.1/41588_2024_1900_MOESM1_ESM.pdf#page=11) · [Versioned Galaxy wrapper](https://toolshed.g2.bx.psu.edu/api/tools/sigven~oncoenrichr~oncoenrichr_wrapper/versions/1.4.2.1/tool_source) · [Historical R functions](https://github.com/sigven/oncoEnrichR/blob/3a42581a7fdf90ff33d955b0b8135f71217412ec/R/tf_targets.R)

## Which records support the study annotation?

We compared each directional TF–target pair in the archived 1.4.2 database with the corresponding human collection in Bioconductor DoRothEA 1.16.0. This April 2024 release provides a dated, independent comparator. Symbols were matched exactly. Every collection had one row per ordered pair. [Versioned R package](https://raw.githubusercontent.com/bioc/dorothea/2ec02fd85a92889706e8aba38a6d7c28f10aeac5/DESCRIPTION) · [Complete resource and grade comparison](P169-CROSSWALK.json)

| Collection | Historical pairs | DoRothEA 1.16.0 pairs | Shared pairs (all grades) | Shared with identical confidence | Shared with signs in both |
| --- | ---: | ---: | ---: | ---: | ---: |
| Pan-cancer | 213,230 | 213,230 | 213,230 | 213,230 | 213,230 |
| Global | 276,731 | 454,504 | 27,596 | 25,971 | 0 |

**Pan-cancer.** All archived rows name a single source, `DoRothEA_hs_pancancer`. Every ordered pair, grade, regulatory sign and row position agrees with the R package. The historical database has 5,283 A, 1,096 B, 5,210 C, 25,656 D and 175,985 E pairs. A cutoff of D retains 37,245. The database records stimulation and repression for all pairs.

**Global.** Every historical pair carries a DoRothEA or DoRothEA-derived source label. An exact `DoRothEA` token occurs on 276,509 pairs. The remaining 222 include source-specific tags such as `HOCOMOCO_DoRothEA`, `JASPAR_DoRothEA` or `DoRothEA-reviews_DoRothEA`. In total, 22,622 pairs also cite a source outside the DoRothEA family, including 11,726 with an exact `CollecTRI` token. The historical global collection has 6,080 A, 9,033 B, 17,162 C and 244,456 D pairs. All its regulatory signs are missing. Joining it to the standalone R resource by ordered gene symbols recovers 27,596 pairs, 1,625 with a different confidence grade. At cutoff D in both resources, 26,845 pairs overlap. The table preserves the original missing global signs. [Row counts, attribution and cross-tabulation](P169-CROSSWALK.json)

## Published figure check

Of the 15 signed arrows independently transcribed from panel A, all 15 matched the standalone pan-cancer data in direction, regulation sign and confidence grade (3 A, 5 B, 7 D). All 14 directed gray arrows checked in panel B occurred in the historical global collection (6 A, 3 B, 5 C). The standalone global collection contains seven of these pairs. Six have the same grade and meet the wrapper default. The seventh, `MZF1` → `TERT`, is A in the historical database and E in the standalone data. The 14 displayed global arrows give direction from TF to target. Their gray color supplies no stimulation or repression sign. [Per-arrow source, grade, sign and query membership](P169-FIGURE-ARROWS.tsv)

Of the 208 labels in the Figure 4 source data, 205 resolved under the historical identifier lookup. Eight of the 15 selected panel A arrows and three of the 14 panel B arrows had both endpoints among those 205 genes. Adding TF labels from Supplementary Table 6 produced 379 resolved symbols and included both endpoints of every selected arrow. These two queries were defined from independently released inputs. The exact query submitted by the authors remains unknown. The previous oncoEnrichR validation compares 16 full report tables from Java and the original R code. Its figure comparison covers selected readable arrows and does not reconstruct the complete published graphs. [Released gene list](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525171.1/41588_2024_1900_MOESM7_ESM.txt) · [Supplementary Table 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC11525171.1/41588_2024_1900_MOESM4_ESM.xlsx) · [Complete historical comparison](../omnipath/P169.md) · [Independent confidence and sign sensitivity](CONFIDENCE-SENSITIVITY.md)

## Reproduce the crosswalk

Set `ROOT` to the repository root, `WORK` to a fresh working directory and `RAW` to the directory containing the canonical R exports `human-global.tsv` and `human-pancancer.tsv`. The comparison uses R, data.table, jsonlite and GNU sha256sum. It validates all five input digests and refuses to overwrite the output directory. The four historical source payloads were independently read from their exact GCS generations and compared in full with the files used here. [Historical study reference checks and locations](P169-REFERENCE-CHECK.json) · [R package reference and export instructions](REFERENCES.md)

```bash
set -eu
mkdir -p "$WORK"
base=gs://fhs-data/joehanes/omicsmatic/references/omnipath/P169/oncoenrichr-1.4.2
gcloud storage cp "$base/tftargetdb_v1.4.2.rds#1796541101204227" "$WORK/tftargetdb_v1.4.2.rds"
python3 "$ROOT/tools/literature/dorothea/study_roles.py" figure-edges --out "$WORK/visible-arrows.tsv"
Rscript --vanilla "$ROOT/tools/literature/dorothea/study_crosswalk.R" \
  "$WORK/tftargetdb_v1.4.2.rds" "$RAW" "$WORK/visible-arrows.tsv" \
  "$ROOT/docs/literature/omnipath/P169-QUERY-RESOLUTION.tsv" "$WORK/report"
```
