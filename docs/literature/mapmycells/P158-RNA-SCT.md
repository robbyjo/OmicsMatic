# P158 non-targeting snRNA-seq controls from SCT-corrected counts

The P158 RNA processing script exports SCTransform-corrected UMI counts to MapMyCells. This control reconstructs those counts for the five named non-targeting biological samples in GSE299740 and tests Allen's original hierarchical mapper against the packaged command. The archived RNA release contains the combined Parse input matrix and metadata. The authors' exported H5AD, barcode-level RNA mapping CSV, fitted SCT objects and hosted mapper settings are unavailable in the inventoried release. The comparison therefore measures software agreement on the reconstructed expression matrix. [Authors' v1.1.1 processing script](https://github.com/allie-burns/2025_Coda_NatureGenetics/blob/3b37a39fe3568878302a5a6efc89c4cff9ac8173/code/2_singleNuclear-RNAseq/2_seurat_processing.R#L163-L205) · [GSE299740 RNA deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299740)

## Results

All five fits completed. Strict QC retained 28,076 cells. Their 20,339-gene corrected-count matrix contains 29,967,103 nonzero values. Combined-library screening retained 22,999 genes, 4,960 more than an initial control-only screen. Up to 2,660 globally eligible genes fall outside the merged control SCT gene set. Each fit recorded the upstream deprecation warning for `future::supportsMulticore()`; the recorded v2 fitting method was `glmGamPoi_offset`.

The packaged and direct original Allen executions agreed on every one of 112,304 cell-level assignments and all 108,039 ranked alternatives. Assignment identifiers, names, confidence values and inferred/direct flags were checked against the native tables; the complete Allen CSVs were byte-identical. [Aggregate comparison and original warnings](P158-RNA-SCT-COMPARISON.json)

## Source and sample scope

| Author source | Operation applied here |
| --- | --- |
| Lines 13–41 | Seurat 5.2.1, seed 775, `ReadParseBio` on the combined DGE table. This reader names features from gene-symbol column two and transposes the matrix. `CreateSeuratObject(min.features=100, min.cells=20)` and mitochondrial percentage from `^mt-` precede strict cell QC. |
| Lines 64–75 | Retain cells with strictly more than 300 and fewer than 10,000 detected features, more than 500 and fewer than 100,000 RNA counts, and mitochondrial percentage below 1. |
| Lines 98–120 | Split by the deposited sample ID. For the five non-targeting controls, run `SCTransform(method="glmGamPoi", vars.to.regress="percent.mt", variable.features.n=3000)`. Save warnings and failures per sample. |
| Lines 163–190 | The author copies SCT counts into the RNA counts layer, calls `NormalizeData`, then exports the transposed **counts** layer. The reproduction exports those same counts directly. It checks each sample's count block after merging and all sparse values after H5AD write/read. |
| Lines 194–205, 225–238 | The code imports a local CCN20230722 whole-mouse hierarchical result. Its strict subclass confidence and minimum subclass group size apply after mapping. This software comparison covers every mappable query cell before those downstream selections. |

The input libraries for modelling are `29382_nt`, `29385_nt`, `29419_nt`, `29533_nt` and `29548_nt`. All 82,954 incoming barcodes contribute solely to the source-defined global feature eligibility and cell QC. The technical pilot and other biological samples have no SCT fits in this comparison. The paper and GEO differ in their reported biological sample totals. Its exact historical sample membership and the original merged set of SCT features remain uncertain. [Author source](https://github.com/allie-burns/2025_Coda_NatureGenetics/blob/3b37a39fe3568878302a5a6efc89c4cff9ac8173/code/2_singleNuclear-RNAseq/2_seurat_processing.R#L21-L120) · [Downstream pilot exclusion](https://github.com/allie-burns/2025_Coda_NatureGenetics/blob/3b37a39fe3568878302a5a6efc89c4cff9ac8173/code/2_singleNuclear-RNAseq/3_DEanalysis.R#L16-L24)

The integrated expression assay, PCA and UMAP are outside the exported count calculation. In Seurat 5.2.1, `IntegrateData` starts from the merged original objects. The underlying assay merge uses `RowMergeSparseMatrices` on the count layers. That union preserves each fitted control's counts and fills absent rows with zero. Including other fitted samples can enlarge the full-cohort gene universe and change the markers eligible for mapping. The control preparation measures how many input genes are added by combined initial screening and how many globally retained genes lie outside the five corrected-count tables. The latter count bounds the additional features that could have entered an all-sample merge. [Seurat 5.2.1 integration source](https://github.com/satijalab/seurat/blob/v5.2.1/R/integration.R) · [SeuratObject 5.0.2 assay merge](https://github.com/satijalab/seurat-object/blob/v5.0.2/R/assay.R)

## Reproduction

Use a fresh source-data directory, a private analysis directory and the pinned Allen reference pair and mapper Python described in [WORKFLOW.md](WORKFLOW.md). Set `SCRIPTS` to the absolute repository `tools/literature/mapmycells` directory, `MAMBA` to the micromamba executable, `SCT_ENV` to a new environment path, `RUN` to a new analysis path, `ALLEN_PYTHON` to the pinned Allen Python executable, `REFS` to the marker and statistics directory and `JAR` to the qualified OmicsMatic JAR. The study input generations, byte sizes and SHA256 values are in [STUDY-REFERENCES.json](STUDY-REFERENCES.json).

```bash
set -euo pipefail
umask 077
mkdir "$RUN"
mkdir -p "$RUN/inputs" "$RUN/work/DGE_filtered" "$RUN/results"
base=gs://fhs-data/joehanes/omicsmatic/references/mapmycells/study-queries-v1
gcloud storage cp "$base/GSE299740_count_matrix.mtx.gz#1796535855588682" "$RUN/inputs/"
gcloud storage cp "$base/GSE299740_all_genes.csv.gz#1796535992680798" "$RUN/inputs/"
gcloud storage cp "$base/GSE299740_cell_metadata.csv.gz#1796536008606924" "$RUN/inputs/"
(
  cd "$RUN/inputs"
  sha256sum -c - <<'SUM'
f2661f42992979cf1e3b3d8c5536fa18c6858d2a9d44aabd4b07bf8adcae9d21  GSE299740_count_matrix.mtx.gz
7c708a8760fb32ee09addefc0c46ff9749c2e12492249f7d30382f196117d5b9  GSE299740_all_genes.csv.gz
d5748ee177ee5d592e7950212d40b7e563d85dd2c1a9e4d5ba2374fbd4cd7f8c  GSE299740_cell_metadata.csv.gz
SUM
)
for f in count_matrix.mtx all_genes.csv cell_metadata.csv; do
  gzip -cd "$RUN/inputs/GSE299740_${f}.gz" > "$RUN/work/DGE_filtered/$f"
done
"$MAMBA" create -y -p "$SCT_ENV" -f "$SCRIPTS/p158_rna_sct-linux-64-explicit.txt"
r="$SCT_ENV/bin/Rscript"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$r" "$SCRIPTS/p158_rna_sct.R" prepare "$RUN" > "$RUN/results/preparation.log" 2>&1
for sample in 29382_nt 29385_nt 29419_nt 29533_nt 29548_nt; do
  "$r" "$SCRIPTS/p158_rna_sct.R" fit "$RUN" "$sample" > "$RUN/results/${sample}-fit.log" 2>&1 ||
    test -s "$RUN/results/${sample}-fit.json"
done
"$r" "$SCRIPTS/p158_rna_sct.R" combine "$RUN"
"$ALLEN_PYTHON" "$SCRIPTS/p158_rna_sct.py" prepare "$RUN"
args=(--query "$RUN/results/query.h5ad" --refs "$REFS" --gene-ids symbol)
"$ALLEN_PYTHON" "$SCRIPTS/p158_atac_map.py" run "${args[@]}" --out "$RUN/results/direct"
"$ALLEN_PYTHON" "$SCRIPTS/p158_atac_map.py" run "${args[@]}" --out "$RUN/results/packaged" --jar "$JAR"
"$ALLEN_PYTHON" "$SCRIPTS/p158_rna_sct.py" compare "$RUN" --jar "$JAR"
```

The original and packaged commands use identical Allen v1.5.5 settings, the pinned CCN20230722 reference, gene-symbol conversion, raw-count normalization, 100 bootstrap iterations, seed 11235813 and four workers. The mapper infers the supertype from the hierarchy. The authors' dated filename identifies the atlas and hierarchical operation. Their hosted mapper version, gene conversion options, and bootstrap configuration were not deposited. Each computed label, confidence and ranked alternative stays in the private result directories.
