# Broad GTEx pipeline in two human expression studies

Of the 250 archived papers, P157 used GTEx filtering and TMM normalization for whole-blood expression. P182 used the Broad RSEM aggregation script for cartilage gene counts. P183 described GTEx annotation conventions. The source audit records the DOI, article XML checksum, section and paragraph for each role. [Source audit](SOURCE-ROLES.json) · [Software commands](WORKFLOW.md)

## P157 · Whole-blood expression before cis-eQTL mapping

The 1,019-sample release contains both count and TPM matrices. The authors reported STAR 2.5.3a and RSEM 1.3.0, selection on mapping quality, low-expression filtering and TMM. They reported downstream association models using 60 PEER factors, sex and five genotype principal components. Their splicing workflow explicitly omitted the GTEx WASP and z-score filters. The author code reads an already normalized expression BED and applies a further inverse-normal transform to a 998-sample shared subset. The original 1,019-sample normalized BED, exact GTEx revision and numerical expression cutoffs were unavailable. The comparison here starts at the published count and TPM matrices. [Paper and Methods](https://doi.org/10.1038/s41588-024-01896-3) · [Data deposit](https://ddbj.nig.ac.jp/public/ddbj_database/gea/experiment/E-GEAD-000/E-GEAD-759/) · [Author analysis code](https://github.com/QingboWang/japan_covid_taskforce_multi_omics/tree/c954290d5f31faa92e37a8d15bda69cf7cdfabe3)

All 20,329 released feature rows pass the reference program’s default expression cutoffs. The replay requires TPM ≥ 0.1 in at least 204 samples and counts ≥ 6 in at least 204. It uses all 20,329 rows to compute library scales, then takes inverse-normal ranks across samples for each gene. These choices reproduce the supplied Broad implementation. The full author cohort had already passed its sequencing and sample QC. The study’s expression archive contains 20,304 distinct stable gene IDs. Twenty-five IDs each occur twice with identical counts and TPM in every sample. The primary preparation assigns the unversioned pairs to the corresponding GENCODE v30 X and Y models. By default, the Broad BED selects chromosomes 1–22 and X and therefore contains 20,304 genes. A sensitivity run retains the literal released labels. Its BED has 20,329 rows, including 25 repeated X-coordinate records. [GENCODE v30](https://www.gencodegenes.org/human/release_30.html) · [Original preparation script](https://github.com/broadinstitute/gtex-pipeline/blob/728ea22d24361cf659e10dd0ff71e2faecbeab03/qtl/src/eqtl_prepare_expression.py)

The independent public NHA000193 eQTL release permits a base-pair check. Subtracting the signed TSS distance from each GRCh38 variant position yields one consistent chromosome and position per gene across 22,415,485 associations. The Broad collapsed-exon model with `--collapse_only` recovered the exact coordinates of all 20,248 released genes. Another 56 genes passed preparation and had no row in this filtered association release. The authors’ scripts reference parsed GENCODE v30 annotation. The agreement identifies a reproducible way to recover the released coordinates. The precise historical annotation command was unavailable. [Aggregate data and dictionary](https://humandbs.dbcls.jp/en/hum0343-v3) · [Original gene-model script](https://github.com/broadinstitute/gtex-pipeline/blob/728ea22d24361cf659e10dd0ff71e2faecbeab03/gene_model/collapse_annotation.py)

| Model built from GENCODE v30 | Released genes present | Exact chromosome and TSS |
| --- | ---: | ---: |
| Whole gene bounds | 20,248 | 19,660 |
| Broad default unstranded overlap removal | 19,993 | 17,775 |
| Broad stranded overlap removal | 20,158 | 19,707 |
| Broad collapse only, preserving between-gene overlaps | 20,248 | 20,248 |

Across all 1,019 samples, the final native command matched all 20,689,776 primary values and all 20,715,251 literal-label values from the direct Broad program to 1e-10. The largest absolute difference was 1.33e-15. The packaged original reproduced every value and row in source order. Native output changed the order of genes at two tied genomic positions in the primary BED and five in the literal-label BED. Join using chromosome, start, end, gene ID and occurrence for duplicate identical keys. Both outputs retain all source records. Two superseded native builds changed 6,239 and 2,126 primary values, respectively. Use the final producer identified in the receipt for analyses sensitive to tied ranks. [Full study comparison](STUDY-COMPARISON.json)

Independent R analysis localized a numerical difference between TMM implementations. edgeR 4.10.0 estimated different factors from the pinned pyQTL 0.1.10 for all 1,019 libraries. The median absolute factor difference was 0.00000277 and the largest was 0.000415. Using edgeR's own factors, 185,537 of 20,689,776 inverse-normal values differed from the direct Broad results at a tolerance of 1e-10, with a maximum difference of 0.0955. Supplying the original pyQTL factors to the same R code brought all 20,689,776 values within tolerance, with a maximum difference of 1.33e-15. The direct Broad script is the reference for validating the native implementation. [Pinned pyQTL normalization](https://github.com/broadinstitute/pyqtl/blob/4f731a0514df6704ba44834e33b80a38edbb2d48/qtl/norm.py)

## P182 · Cartilage RSEM counts

The authors cited `rnaseq/src/aggregate_rsem_results.py` on the Broad repository’s moving master branch. They reported Ensembl release 105, STAR 2.7.9a and separate featureCounts 2.0.3 quantification. The methods give no RSEM or Broad script revision. The released notebooks describe 516 samples at the initial filter and 498 after 18 outliers were removed, comprising 226 high-grade and 272 low-grade samples. The notebooks name the two input RData objects. Neither appears among the code archive’s 46 files, which include 13 executed notebooks. Three batches identify EGA-controlled raw reads. Repeating the complete per-sample RSEM aggregation requires the original gene results or authorized inputs and matching quantification. [Paper and Methods](https://doi.org/10.1016/j.ajhg.2024.10.019) · [Author code](https://hmgubox2.helmholtz-munich.de/public.php/dav/files/Manuscript_code?accept=zip) · [EGA batch 1](https://ega-archive.org/datasets/EGAD00001005215) · [EGA batch 2](https://ega-archive.org/datasets/EGAD00001003355) · [EGA batch 3](https://ega-archive.org/datasets/EGAD00001001331)

A saved notebook output exposes six genes across 20 labeled sample columns, totaling 120 authentic expected counts. The reproduction splits those values into minimally populated RSEM gene tables and compares the merged matrix to the exact visible output. The transcript field is explicitly marked `not_deposited`. This validates reshaping and preservation of those published counts. Recovering all sample columns and sequencing-based quantification requires additional author inputs. A second check independently compares the publisher’s full Table S2 with the MSK Knowledge Portal export. All 256,275 cells agree in their original order across 17,085 rows and 15 fields. Deduplicating by the 16,993 gene IDs reproduces the published differential-expression totals of 3,304 higher and 3,485 lower in high-grade cartilage at TREAT FDR < 0.05. Those totals validate the identity and interpretation of the deposited downstream results. [Publisher Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11639091.1/mmc3.xlsx) · [Portal table](https://api.kpndataregistry.org/api/d/4oQxAy)

## Reproduce and restore

Use the generation-specific restore arrays and verify both the byte count and SHA-256. The ten study references include the aggregate eQTL ZIP, GENCODE v30, the authors’ P157 analysis scripts and both copies of the P182 cohort-level table. The original-program manifest pins the complete Broad source archive and its BSD three-clause license. Commit `728ea22d24361cf659e10dd0ff71e2faecbeab03` contains the exact sources tested. The SHA-256 of `gene_model/collapse_annotation.py` is `a543e9084d95e58d56813263484a01c9708253da998811069ccea9acd14d58b5`. The same file was present at historical commit `3218db7cba2980ffdf3bca2decddfcae0b2835fe`. [Study generation manifests](STUDY-REFERENCES.json) · [Broad source generation and license](REFERENCES.json) · [Gene-model history](https://github.com/broadinstitute/gtex-pipeline/blob/3218db7cba2980ffdf3bca2decddfcae0b2835fe/gene_model/collapse_annotation.py)

Obtain the original participant-level study inputs from their public providers into a caller-selected private study directory. `E-GEAD-759.processed.zip` is 93,809,016 bytes (SHA-256 `38b4bb48caa5c9dad4c0e885490bbe3cdd6484debc6e821284e7bf7fb9ad4d5c`). The captured P182 code ZIP was 21,614,929 bytes (SHA-256 `c01eb7671412f38db2a00337c83111d7bf7d826a4aaa2a452df4bce767a7713e`). The author's server generates ZIP containers on request, so also verify the two individual notebook hashes in the comparison receipt. Use the functioning Helmholtz hostname linked above if the manuscript's older box hostname fails certificate verification. Keep sample matrices and new expression outputs in the private analysis directory.

The following commands assume `$BROAD` is the restored Broad checkout, `$REFS` contains the restored reference files and `$STUDY` is the private output root. Set `$PYTHON` to the supported Broad environment. The annotation script additionally requires bx-python. The study-only reader for the cartilage notebooks and workbooks needs Beautiful Soup and openpyxl. The independent rank check requires edgeR and data.table. Create fresh output directories as directed by the helper commands.

```sh
HELPERS=tools/literature/gtex_pipeline
"$PYTHON" "$HELPERS/study_prepare.py" --archive "$STUDY/sources/P157-processed.zip" \
  --gtf "$REFS/gencode.v30.annotation.gtf.gz" --out "$STUDY/P157-preparation"
for model in collapse-only stranded unstranded; do
  case "$model" in collapse-only) option=--collapse_only ;; stranded) option=--stranded ;; unstranded) option= ;; esac
  "$PYTHON" "$BROAD/gene_model/collapse_annotation.py" $option "$REFS/gencode.v30.annotation.gtf.gz" \
    "$STUDY/P157-gencode-v30-$model.gtf"
done
"$PYTHON" "$HELPERS/study_literal.py" --source "$STUDY/P157-preparation" \
  --model "$STUDY/P157-gencode-v30-collapse-only.gtf" --out "$STUDY/P157-literal-collapsed"
"$PYTHON" "$HELPERS/study_coordinates.py" --archive "$REFS/P157-qtl.zip" \
  --out "$STUDY/P157-released-coordinates.json"
python "$HELPERS/study_cartilage.py" --archive "$STUDY/sources/P182-author-code.zip" \
  --publisher "$REFS/P182-tableS2.xlsx" --portal "$REFS/P182-portal-data" --out "$STUDY/P182-preparation"
Rscript --vanilla "$HELPERS/study_tmm.R" "$STUDY/P157-preparation" "$STUDY/P157-independent-edgeR"
"$PYTHON" "$HELPERS/study_factors.py" --counts "$STUDY/P157-preparation/count.gct.gz" \
  --independent-r "$STUDY/P157-independent-edgeR" --factors "$STUDY/original-factors.tsv" \
  --out "$STUDY/P157-factor-comparison.json"
Rscript --vanilla "$HELPERS/study_tmm.R" "$STUDY/P157-preparation" \
  "$STUDY/P157-source-factors-edgeR" "$STUDY/original-factors.tsv"
```

For the direct upstream BED controls, run `$BROAD/qtl/src/eqtl_prepare_expression.py` on the corresponding TPM, counts, model and sample map with prefix `blood`. Send the primary run to `$STUDY/P157-original-collapsed` and the literal-label run to `$STUDY/P157-original-literal-collapsed`. Use the full collapsed GTF for the primary run and `P157-literal-collapsed/model.gtf.gz` for the literal-label run. Create these directories first. Run `$BROAD/rnaseq/src/aggregate_rsem_results.py` with the P182 preparation’s `rsem-list.txt`, column `expected_count`, prefix `cartilage` and `-o "$STUDY/P182-original"`. Use a fresh directory for each production build. [Command options](WORKFLOW.md)

```sh
"$PYTHON" "$HELPERS/study_package.py" --study "$STUDY" --jar "$JAR" --sha256 "$JAR_SHA256" \
  --python "$PYTHON" --out "$STUDY/packaged"
"$PYTHON" "$HELPERS/study_verify.py" --study "$STUDY" --jar "$JAR" \
  --packaged-root "$STUDY/packaged" --out "$STUDY/study-comparison.json"
```
