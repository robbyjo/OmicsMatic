# MosCoverY in P216

Valeriia Timonina, Astrid Marchal, Laurent Abel, Aurélie Cobat and Jacques Fellay. *MosCoverY: A method to estimate mosaic loss of Y chromosome from sequencing coverage data*. American Journal of Human Genetics 112, 2509–2519 (2025). P216 was the only direct use among the 250 frozen primary articles. The Results section introduces MosCoverY and its sample-level estimator. The Methods identify mosdepth for regional medians, MatchIt for autosomal controls, and REGENIE and GCTA-COJO for association analysis. The primary paper links the software repository. Its archived v1 release fixes the source for the comparisons below. [Article](https://doi.org/10.1016/j.ajhg.2025.08.016) · [Archived source](https://doi.org/10.5281/zenodo.14205915) · [Source audit](STUDY-SOURCE-ROLES.json)

## Matched coverage and the reported carrier counts

For each selected Y exon, the method divides its median sequencing depth by the median depth of autosomal exons in its matched group. The sample estimate is the median of those ratios. Across comparable samples the authors shifted the median to 0.5 and applied a lower outlier threshold of Q1 − 1.5 × IQR. In the UK Biobank xGen v1 series, the cutoff rounded to 0.44. The authors allowed single-sample use of UK Biobank scaling and cutoff parameters only for the same capture kit. Original individual-level UK Biobank, SHCS and TCGA alignments and phenotypes are outside this public verification. [Study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696490/) · [Release scripts](https://github.com/ValeraKus/mLOY_Exomes/tree/9244f6760b0a3200ad45389a65798217a05a49dc/scripts)

The released workbooks contain fewer than 100 autosomal controls in some groups. SureSelect v5 group 106 contains a single Y interval, chrY 12,912,726–12,912,846 in the released BED coordinates, and zero controls. The release script retains the Y row after joining group medians, then takes a median with missing-value propagation. A full SureSelect v5 sample therefore has a missing score even with complete interval coverage. This difference matters when using Table S3 as the input to the archived code. [Kit workbooks and exact counts](STUDY-TABLES.json) · [Earlier independent MatchIt comparison](../matchit/STUDY-PANELS.json) · [Original normalization script](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/scripts/4_NormalizeByGCcontentGroups.R)

| Released kit panel | Y exons | Autosomal rows | Total rows |
| --- | ---: | ---: | ---: |
| IDT xGen v1 | 173 | 17,031 | 17,204 |
| SureSelect v4 | 164 | 14,920 | 15,084 |
| SureSelect v5 | 215 | 19,952 | 20,167 |
| Agilent Custom v2 | 171 | 16,164 | 16,335 |

The seven mutually exclusive counts in Table S5 reconstruct the 27,372-person union shown in Figure 1C. Summing the relevant categories for each method gives 11,897 MosCoverY, 21,462 PAR-LOY and 11,510 mLRRY calls. The three-way intersection is 6,113. These are author-published aggregates from the 212,062-person UK Biobank comparison. [Supplementary Table S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC12696490.1/mmc6.xlsx) · [Recomputed counts](STUDY-TABLES.json)

The manuscript’s Equation 1 gives a fraction of one at scaled coverage at or below zero, a fraction of 1 − 2 × coverage between zero and 0.5, and zero at or above 0.5. In release v1, the final assignment in step 6 sets the output to the scaled coverage itself for every value below 0.5 and zero otherwise. The software reports the literal release result and the manuscript equation in separate columns. [Step 6 source](https://github.com/ValeraKus/mLOY_Exomes/blob/9244f6760b0a3200ad45389a65798217a05a49dc/scripts/6_mLOY_analysis.Rmd)

## Checking the associations in Tables S6–S11

| Trait | MosCoverY | PAR-LOY | mLRRY | Published three-way overlap |
| --- | ---: | ---: | ---: | ---: |
| Binary status, published and deposited | 36 | 50 | 23 | 22 |
| Quantitative fraction, deposited | 60 | 36 | 39 | |
| Quantitative fraction, published | 59 | 35 | 38 | 31 |

Removing one variant present in each quantitative workbook, rs6644615 on numeric chromosome 25, reconciles every quantitative count. The article gives no explicit reason for that omission. With this exclusion, matching same-chromosome lead variants within 1 Mb reproduces all eight published two- and three-method overlaps. A 500 kb window also reproduces all eight, whereas 250 kb changes three binary overlap counts. Exact marker IDs alone yield 11 shared binary leads and 25 shared quantitative leads across all three workbooks before exclusion. The agreement supports the published locus totals without identifying the authors’ exact cross-method grouping procedure or reconstructing UK Biobank LD. [GWAS table audit](STUDY-TABLES.json) · [Distance and identity checks](STUDY-LOCUS-OVERLAP.json)

For binary chr14 candidate rs56349439 at 101,168,739, Tables S6 and S7 reproduce the cited marginal *P* values of 6.84 × 10⁻²⁴ and 1.86 × 10⁻¹⁸. Those values rank eighth and seventeenth by marginal *P* in the two tables, respectively. S8 lists rs7141210, 13,731 bases away, with *P* = 1.49 × 10⁻¹⁴. The exact rs56349439 mLRRY value of 4.05 × 10⁻¹³ reported in the prose cannot be checked from that lead-SNP table. All six tables distinguish the marginal `p` and joint `pJ` statistics. [S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12696490.1/mmc7.xlsx) · [S7](https://pmc-oa-opendata.s3.amazonaws.com/PMC12696490.1/mmc8.xlsx) · [S8](https://pmc-oa-opendata.s3.amazonaws.com/PMC12696490.1/mmc9.xlsx)

## Open exome comparison

The public Genome in a Bottle HG002 reference exome was sequenced by Oslo University Hospital using the same Agilent SureSelect Human All Exon v5 design identified for three P216 SHCS batches. NIST's distributed alignments are on GRCh37. We took the first 4,000,000 paired spots of SRR2962669 and realigned them to the Broad GRCh38 assembly, including the alternate-contig index. The benchmark applies Table S3 to these measured reads in the source panel's coordinate system. The first four million spots form a bounded instrument-order subset of a single reference library. They cannot establish population prevalence, a cohort cutoff or individual mosaic status. [Public SRA accession](https://www.ncbi.nlm.nih.gov/sra/SRX1453593) · [Independent kit documentation](https://pmc.ncbi.nlm.nih.gov/articles/PMC8916674/) · [NIST data index](https://github.com/genome-in-a-bottle/giab_data_indexes/blob/fe5327b1deffe6ccdde8912fdf98ec26863594e3/AshkenazimTrio/alignment.index.AJtrio_OsloUniversityHospital_IlluminaExome_bwamem_GRCh37_11252015.HG002)

The assay uses SRA Toolkit 3.2.1, BWA-MEM 0.7.17, samtools 1.19.2 and original mosdepth 0.3.3 with `-n -m`. The primary panel uses all 20,167 original intervals. A declared sensitivity excludes only the Y row in group 106, retaining the 19,952 autosomal controls and 214 supported Y groups. The earlier mosdepth study used a different public HG002 whole-genome HiFi assay and one matched xGen group. [Earlier depth benchmark](../mosdepth/P216-PANEL-COMPARISON.json) · [Current immutable input references](STUDY-REFERENCES.json)

The final distribution reproduced original mosdepth across all 20,167 interval medians. The unmodified R script, its packaged adapter and the Java implementation agreed on the raw score in all three designs. Across 642 target comparisons, every Y depth, control median and normalized ratio matched the independent calculation, including missing values. [Measured qualification](STUDY-QUALIFICATION.json)

| Design | Y groups | Autosomal rows | Missing denominator | Zero denominator | Raw result |
| --- | ---: | ---: | ---: | ---: | --- |
| Complete published S3 | 215 | 19,952 | 1 | 1 | Missing |
| Exclude unmatched group 106 | 214 | 19,952 | 0 | 1 | Missing |
| Keep only positive matched-control medians | 213 | 19,950 | 0 | 0 | Finite |

The second missing ratio was 0/0 in the bounded measured reads. Removing the structural omission alone preserved this outcome. The third row is a **data-dependent sensitivity** that removes the whole group with a zero denominator in addition to the structurally unmatched group. The two cohort commands each rejected both missing inputs. For the finite sensitivity, both commands centered the sole sample on 0.5, as required by their definition. Neither the finite sensitivity nor singleton centering validates a published SHCS call. [Measured qualification](STUDY-QUALIFICATION.json)

## Reproducing the comparison

Use a fresh private working directory. Install BWA 0.7.17, samtools 1.19.2, SRA Toolkit 3.2.1, R and the original MosCoverY runtime. Set `DRIVERS` to the repository's absolute `tools/literature/moscovery` directory, `MANIFEST` to this feature's absolute `STUDY-REFERENCES.json`, and `SOURCE` to the installed original runtime/source directory. The recipe writes intermediate alignments and individual reference data to the private work directory. [Original release](https://doi.org/10.5281/zenodo.14205915) · [Exact generation and SHA-256 manifest](STUDY-REFERENCES.json)

```bash
set -eu
: "${DRIVERS:?}" "${MANIFEST:?}" "${SOURCE:?}" "${SRA_TOOL:?}" "${BWA:?}" "${JAR:?}" "${STAGE:?}"
mkdir "$STAGE"
cd "$STAGE"
python3 - "$MANIFEST" <<'PY'
import hashlib, json, pathlib, subprocess, sys
for r in json.loads(pathlib.Path(sys.argv[1]).read_text())["source_objects"]:
    p = pathlib.Path(r["file"])
    subprocess.run(r["restore"], check=True)
    with p.open("rb") as source:
        assert p.stat().st_size == r["bytes"] and hashlib.file_digest(source, "sha256").hexdigest() == r["sha256"]
PY
python3 "$DRIVERS/study_restore.py" --stage .
python3 "$DRIVERS/study_tables.py" --stage . --out STUDY-TABLES.json
python3 "$DRIVERS/study_locus_overlap.py" --stage . --out STUDY-LOCUS-OVERLAP.json
python3 "$DRIVERS/study_exome.py" --stage . --sratool "$SRA_TOOL" --bwa "$BWA" --mosdepth "$SOURCE/bin/mosdepth"
python3 "$DRIVERS/study_qualify.py" --stage . --jar "$JAR" --source "$SOURCE" --work qualification --out STUDY-QUALIFICATION.json
```
