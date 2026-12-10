# ataqv in the 250-paper corpus

P187 used ataqv 1.0.0 to measure TSS enrichment and the percentage of reads overlapping peaks in human liver pseudobulk ATAC-seq libraries. TSS enrichment entered the downstream chromatin-accessibility QTL model as a covariate. This was the only direct ataqv use identified in the 250 frozen articles. [Study](https://doi.org/10.1016/j.ajhg.2025.11.009) · [Frozen source roles](SOURCE-ROLES.json)

**Historical results unavailable.** The inspected public releases provide multiplexed reads, indexed fragment files, a Seurat object, a consensus peak BED and cell-type annotations. They do not identify the original donor-by-cell-type BAMs, ataqv JSON, exact TSS BED, or complete ataqv command. Exact historical numerical replay requires those files from the study authors. For a software comparison on released data, the recipe below creates explicitly labeled replacement alignments. If original ataqv is unavailable, the adapter reports `SKIP3` and identifies the missing prerequisite. Install the pinned runtime in a permitted directory and pass its `bin` directory, or use `ataqv metrics` for the supported native calculations. Private QC measurements and per-library outputs stay on the authorized analysis host. [Release inventory](STUDY-SOURCES.json)

## Two distinct uses of ATAC quality metrics

The authors used Signac with EnsDb.Hsapiens.v86 to filter single nuclei. Supplementary Figure S2 uses single-nucleus TSS scores and fragment overlap with an earlier **bulk-liver** peak set. The paper reports 68,398 retained nuclei from 39 donors. The released Seurat object reproduces the donor counts and Harmony-derived cell-class totals in Table S1. It also supports the published rounding of the mean numbers of detected peaks and fragments in peaks. This verifies the provenance of the cell-class labels used for the software comparison. [Table S1 and other supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc2.xlsx) · [Figure S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc1.pdf) · [Source verification](STUDY-METADATA.json)

For **pseudobulk ataqv** the authors split the aligned read records by donor and cell type. They selected primary nuclear alignments with proper pairing, MAPQ ≥30 and the reported samtools flag exclusions. They called MACS2 peaks on reads merged across donors within each cell type, removed ENCODE exclusion regions and then formed a consensus peak set across cell types. Supplementary Data S2 and the GEO BED identify the same 306,706 genomic intervals, peak IDs and cell-type memberships when the worksheet’s one-based inclusive starts are converted to BED’s zero-based starts. The archived cell-type masks select intervals from that released consensus. Merging can change the original cell-type peak boundaries. [Supplementary Data S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/mmc3.xlsx) · [GEO deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296875)

## Measured-read comparison

The benchmark uses the first one million paired biological spots from a public ATAC lane in well 1. Both genomic mates are checked against the SRA run. The technical read supplies the ATAC barcode. An exact barcode match to the published Cell Ranger translation and the Seurat labels determines donor and cell type. PCR duplicate marking uses the nucleus barcode before the paper’s nuclear-chromosome, flag and MAPQ filters. A separate pooled lane comparison measures the effect of prefiltering and changing the peak mask. The re-alignment uses BWA 0.7.17 and a public Broad GRCh38 index. The independent TSS comparison uses the GENCODE v32 one-base gene TSS and ataqv’s default window. The authors did not identify their historical pseudobulk TSS file. [SRA run](https://www.ncbi.nlm.nih.gov/sra/SRR33538858) · [Reference manifest](STUDY-REFERENCES.json)

The comparison checks original ataqv scientific JSON against the packaged original adapter. It also checks the native counters, per-peak assignments and interval lengths, the normalized TSS profile and its enrichment score. The `frip` column in the native report is the original peak-assignment count divided by high-quality autosomal alignments. Source percentage fields retain their reported denominators. These definitions matter when comparing published fragment-based summaries with alignment-based pseudobulk output. [Public software-validation status](STUDY-COMPARISON.json)

## Re-run privately

Provide an empty private directory, a verified package JAR and a working original ataqv 1.0.0 installation. The full source-preparation recipe requires BWA 0.7.17, samtools with `markdup --barcode-tag`, SRA Toolkit `vdb-dump`, R, gcloud, and Python with pysam, NumPy, pandas, requests and openpyxl. `study_sources.py` additionally uses PyMuPDF for supplement inspection. The reconstruction downloads the public 8.53-GB Seurat object and the pinned whole-genome BWA index. Original ataqv 1.0.0 repeatedly sorts peaks while loading its input and may spend considerable time preparing a genome-wide consensus mask. [Study preparation](../../../tools/literature/ataqv/study_replay.sh) · [Original runtime guide](ORIGINAL.md)

```bash
set -euo pipefail
umask 077
: "${ROOT:?Set an empty private working directory}" "${REPO:?Set the checkout path}"
: "${JAR:?Set the verified package path}" "${BIN:?Set the original ataqv binary directory}"
export ROOT REPO
D="$REPO/tools/literature/ataqv"
bash "$D/study_replay.sh"
python3 "$D/study_publish.py" metadata --private-input "$ROOT/STUDY-METADATA.private.json" \
  --out "$ROOT/release/STUDY-METADATA.json"
for engine in direct native original; do
  case "$engine" in
    direct) pooled="$ROOT/direct"; donor="$ROOT/donor-direct" ;;
    *) pooled="$ROOT/final-$engine"; donor="$ROOT/donor-$engine" ;;
  esac
  python3 "$D/study_runs.py" --engine "$engine" --jar "$JAR" --bin-dir "$BIN" \
    --bam-dir "$ROOT/bam" --annotation-dir "$ROOT/annotations" --out "$pooled"
  python3 "$D/study_donor_runs.py" --engine "$engine" --jar "$JAR" --bin-dir "$BIN" \
    --root "$ROOT" --out "$donor"
done
python3 "$D/study_compare.py" --root "$ROOT" --jar "$JAR" --out "$ROOT/STUDY-COMPARISON.private.json"
python3 "$D/study_publish.py" comparison --private-input "$ROOT/STUDY-COMPARISON.private.json" \
  --out "$ROOT/release/STUDY-COMPARISON.json"
```

The annotation archive includes only public coordinates and feature definitions. The study’s input-source hashes, public GCS reference generations and full archive readback checks are in the reference manifest. The allowlisted public comparison receipt contains software status and provenance. Keep the raw numerical report, pseudobulk BAMs, barcode joins, plot profiles and score tables inside the authorized private environment.
