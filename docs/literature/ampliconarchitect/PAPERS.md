# AmpliconArchitect in two human tumor studies

P011 used previously reconstructed tumor amplicons to ask whether their junctions overlap alternating TA repeats. P042 used AmpliconArchitect v1.2 and AmpliconClassifier to identify extrachromosomal DNA (ecDNA) in breast tumors. A search of all 250 frozen article bodies found these two applications. The source audit records the article paragraphs and their checksums. [Source audit](PAPERS-SOURCE-ROLES.json)

## P011 — tumor junctions at TA repeats

Billing and colleagues analyzed primary tumors from PCAWG, Hartwig, PedPanCan, GLASS and CUGA. They used existing AmpliconArchitect reconstructions and AmpliconClassifier categories, then used BEDTools 2.31.1 to intersect junctions with UCSC repeat annotations. The paper specifies hg19 for PCAWG and GLASS, and hg38 for PedPanCan and CUGA. The archived pediatric project records AmpliconClassifier 1.1.3. Neither its metadata nor the article specifies the AmpliconArchitect executable version. The authors used DeStruct for a separate cell-line analysis. [Paper, Fig. 5 and Extended Data Fig. 10](https://doi.org/10.1038/s41586-026-11048-8) · [Original pediatric project](https://ampliconrepository.org/project/6784325a381889591999656e)

The source counts below were read from the raster table in Extended Data Fig. 10e (PDF page 37). Pooling the three other classes yields 163/51,596. The paper reports the two-sided R proportion test in version 4.3.2. Running that continuity-corrected test in R 4.6.2 and running the Java command both give χ² = 11.038347 and P = 0.000892464, which rounds to the P = 0.000892 printed in Fig. 5g. [Paper](https://doi.org/10.1038/s41586-026-11048-8) · [Comparison](STUDY-COMPARISON.json)

| Amplicon class | Junctions overlapping TA | Total junctions |
| --- | ---: | ---: |
| Breakage–fusion–bridge | 23 | 5,134 |
| Complex non-cyclic | 84 | 28,422 |
| Linear | 56 | 18,040 |
| ecDNA | 134 | 28,682 |

Two deposited reconstructions could also be tied to the actual published plots. We compared 77 source images from the January 2025 pediatric archive to the two embedded plots in Fig. 5h/i and checked the printed genes, chromosome and axis limits. The best source images had 53 and 97 affine-registration inliers, versus 16 and 82 for the respective runners-up. Median residuals were 0.82 and 0.75 pixels after scaling each image's longest side to 1,100 pixels. The chromosome 8 panel labels MYC. The chromosome 2 source labels **MYCN**, although the figure caption refers to MYC. [Paper, Fig. 5](https://doi.org/10.1038/s41586-026-11048-8) · [Image comparison code](../../../tools/literature/ampliconarchitect/study_figures.py)

For both graphs the Java output recovered every source sequence, adjacency, interval, segment, oriented path step and path length. All 31 discordant graph junctions also appear in the separately released classifier summaries. Java and BEDTools agreed at both ends of every junction using one-base intervals starting at the printed graph position. Each plot had one junction with a repeat at either end and zero with a repeat at both ends. [Aggregate comparison](STUDY-COMPARISON.json)

| Published panel | Sequence edges | Adjacencies | Discordant junctions | Walks | Oriented steps |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fig. 5h | 25 | 42 | 8 | 9 | 38 |
| Fig. 5i | 60 | 99 | 23 | 12 | 97 |

The broader pediatric check includes **all 17,075 SV rows in 1,145 summaries**. Of these, 9,116 had one of the four unambiguous study classes. The remaining rows included 5,785 unassigned, 2,159 unknown and 15 jointly labeled BFB/ecDNA. BEDTools tested all 34,150 ends against 85,759 alternating TA/AT simple repeats from the archived hg38 UCSC track. Either-end overlaps were 47/6,446 ecDNA, 0/176 BFB, 13/2,130 complex non-cyclic and 1/364 linear. These four counts held for both tested one-base coordinate conventions. The receipt also preserves the differences among unknown and unassigned records. [Pediatric project download](https://ampliconrepository.org/api/v1/projects/6784325a381889591999656e/download/) · [Reference generation and checksums](STUDY-REFERENCES.json)

**Five-cohort reconstruction remains pending.** Recreating the paper-wide numerator from junction coordinates requires the authors' primary-tumor whitelist, source snapshots, junction deduplication rules and exact repeat-selection and coordinate conventions. The pediatric archive includes additional samples, and the 308-member source-data ZIP did not provide the Fig. 5g input ledger. Use the printed counts to verify the test and the pinned pediatric archive for the separate junction-level analysis. [Authors' data deposit](https://doi.org/10.17632/2vh4pg9y6n.1)

## P042 — ecDNA across breast tumors

The authors report 387/1,364 tumors with ecDNA (28.4%). Their Fig. 4 code selects ecDNA-positive AmpliconClassifier records and reads the associated amplicon edges. For each tile it counts distinct tumor IDs at the first endpoint and at the second endpoint separately, then adds the counts. Consequently, one tumor can contribute to both terms. The source applies inclusive starts and exclusive ends. [Paper](https://doi.org/10.1038/s41586-025-09812-3) · [Pinned Fig. 4 script](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_4/focal_amplifications.R)

The release supplies ten ecDNA edge records from ten tumors and ten focal-plot example tiles. The Java command reproduced all ten R rows, each zero. To exercise observed hits, we applied the same R expressions and Java command to 619 tiles spanning hg38 chromosomes 1–22 and X. All 619 rows agreed on both endpoint counts and their sum. Sixteen tiles had a positive count, and the total was 20 endpoints. These results validate the operation on every public example edge. [Released edges](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Example_data/df_ecdna.tsv) · [Comparison](STUDY-COMPARISON.json)

Figure 4c provides an independent check on aggregate gene counts. The printed ecDNA counts and denominators give the following fractions. Measuring the original PDF's ecDNA-colored wedges agreed within 0.14 percentage points across the four pies. [Original Fig. 4c](https://doi.org/10.1038/s41586-025-09812-3)

| Focally amplified gene | ecDNA-positive | Total | Printed fraction |
| --- | ---: | ---: | ---: |
| ERBB2 | 121 | 255 | 47.5% |
| FGFR1 | 52 | 107 | 48.6% |
| ZNF703 | 64 | 124 | 51.6% |
| CCND1 | 45 | 108 | 41.7% |

**Whole-cohort classification remains pending.** The 40-file analysis repository and 12 workbook sheets include ten example edges and clinical records for 1,364 tumors, but no complete per-tumor ecDNA call, graph or classifier ledger. The published 387/1,364 and the four gene-specific counts are reported aggregates. Recalculating them from tumor-level evidence requires the original classifier outputs or authorized sequencing access, appropriate reference assets and the historical pipeline settings. [Study repository](https://github.com/RyulKim-Inocras/breast_cancer/tree/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe) · [EGA data access](https://ega-archive.org/datasets/EGAD50000001994)

## Restore and repeat

Run from the project root on an authorized Linux host. Set `STUDY_DIR` to a private, writable directory and `JAR` to the package identified by the comparison receipt. R with dplyr and tibble, BEDTools 2.31.1, PyMuPDF 1.26.7, OpenCV 4.11 and NumPy are required. Four reusable reference objects have immutable GCS generations. The restore program fetches the other six unmodified inputs directly from their original sources, verifies every SHA-256 and refuses a changed source. Keep the archive, clinical workbook, tumor graphs and derived row-level files in private study storage. [Recovery manifest](STUDY-REFERENCES.json)

```sh
umask 077
scripts=tools/literature/ampliconarchitect
mkdir -p "$STUDY_DIR"
python3 "$scripts/study_references.py" --refs "$STUDY_DIR/refs" --restore docs/literature/ampliconarchitect/STUDY-REFERENCES.json
python3 "$scripts/study_prepare.py" --refs "$STUDY_DIR/refs" --out "$STUDY_DIR/prepared"
python3 "$scripts/study_figures.py" --refs "$STUDY_DIR/refs" --prepared "$STUDY_DIR/prepared" --out "$STUDY_DIR/figures.json"
python3 "$scripts/study_compare.py" --refs "$STUDY_DIR/refs" --prepared "$STUDY_DIR/prepared" --figure-results "$STUDY_DIR/figures.json" --jar "$JAR" --out "$STUDY_DIR/results"
```
