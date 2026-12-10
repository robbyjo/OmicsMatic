# Ballgown on the public P223 neuronal RNA-seq libraries

The public GEO series GSE272900 has 16 paired-end libraries, four each from days 0, 10, 20 and 26. P223 names HISAT2, StringTie and Ballgown in the short-read methods. GEO supplies Salmon gene estimates. The authors report using edgeR for differential expression. Ballgown's package version, options and original expression tables are unspecified. [Study](https://doi.org/10.1016/j.ajhg.2024.06.018) · [Public series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE272900) · [Paper and supplement audit](PAPERS.md)

## Inputs and interpretation

The software comparison selects SRA spots 1 through 250,000 from each library. It checks each mate's accession, spot number and sequence/quality lengths. HISAT2 2.2.1 aligns each pair against the complete GRCh38 genome index with `--dta`. StringTie 2.2.1 reads the chromosome 22 alignments with `-e -B` and the same GENCODE v31 annotation for every library. The annotation contains 1,384 genes and 4,910 transcripts on chromosome 22. The two tool versions, annotation release, read limit and chromosome are choices for this comparison.

The run uses the default unstranded alignment and quantification settings. P223 reported the Tecan Universal Plus kit and rRNA depletion for these libraries. The manufacturer describes strand-specific libraries with the forward read on the sense strand; the historical software settings and orientation after MGI conversion are unspecified. Unstranded assignment can affect overlapping genes on opposite strands. The resulting FPKM uses a chromosome-specific alignment input. [Tecan kit guide](https://www.tecan.com/hubfs/HubDB/Te-DocDB/pdf/UG_Universal_Plus_Total_RNA-Seq_with_NuQuant_M01523.pdf#page=37) A zero can arise because the read subset has no coverage for that feature. Use the deposited Salmon values and the study design when investigating published expression changes. Inferring a time-course effect from the spot prefixes would require additional analysis. The comparisons here preserve the GEO sample order and each feature identifier.

## Run the comparison

Use the checked project JAR, Python 3.11 or newer, `samtools`, `Rscript`, the SRA Toolkit 3.2.1 `fastq-dump` executable and both qualified R package libraries. The reference preparation script extracts Ubuntu 24.04 amd64 packages into the analysis directory. The host used the eight-file HISAT2 small index. The source archive is 4,210,306,865 bytes. Its publisher multipart ETag, SHA-256, independently verified GCS generation and the GENCODE restore path are recorded in the [reference manifest](P223-INDEX.json). [R installation and recovery](ORIGINAL.md)

```bash
set -eu
mkdir -p "$STAGE/refs"
gcloud storage cp \
  'gs://fhs-data/joehanes/omicsmatic/references/ballgown/p223-grch38-v1/grch38_genome.tar.gz#1796925081587283' \
  "$STAGE/refs/grch38_genome.tar.gz"
python3 -B "$SCRIPTS/p223_reference.py" --directory "$STAGE/refs"
python3 -B "$SCRIPTS/p223_reads.py" reads --stage "$STAGE" --fastq-dump "$FASTQ_DUMP"
python3 -B "$SCRIPTS/p223_reads.py" quantify --stage "$STAGE"
python3 -B "$SCRIPTS/p223_compare.py" --stage "$STAGE" --jar "$JAR" \
  --r236 "$R_LIBRARY_236" --r246 "$R_LIBRARY_246" --out "$STAGE/comparison"
```

Set `SCRIPTS` to the checked-out `tools/literature/ballgown` directory. Set `STAGE` to a private study directory. The two read-preparation steps verify per-library receipts on retry. Current quantification cache entries must bind the source mates, chromosome annotation, eight index members, program identities and recipe. Use a fresh stage after a mismatch or for older receipts. The final audit independently verifies the original run's BAM and GTF headers, ordered sample-to-accession directories, and all eight million primary BAM mates against the original paired FASTQ records, restoring original orientation for sequence and quality comparisons. The regional count includes all BAM records returned by the chromosome query; primary mapped mate counts are reported separately. The audit compares the retained chromosome 22 BAM records to the same region in the whole-genome BAM. Use a fresh output directory and unoptimized Python for each matrix comparison.

**Warnings and recovery.** Verify the accession, exact spot range, byte hashes and paired identifiers before retrying a failed input. If the system lacks the Ubuntu packages, use an authorized host with the documented platform. The Python 3.12 executable wrapper for `hisat2-inspect` in this Ubuntu release imports the removed `imp` module. The reference script uses the package's compiled `hisat2-inspect-s` after verifying the index format. Preserve the `.ctab` files and both R package libraries until the comparison finishes. A Ballgown SKIP3 or FAIL2 includes recovery instructions in its output directory.

## Results

All 16 libraries completed. The two independently loaded Ballgown editions and Java agreed on all feature and sample identifiers. Across the 13 feature and measurement combinations, each R release was compared with 2,089,488 Java matrix values. The largest absolute difference was 4.91e-11 and the largest difference scaled by `max(1, |R value|)` was 4.79e-15. The original-package adapter also reproduced the gene and transcript FPKM matrices with both R releases. [Measured comparisons](P223-READS.json)

The whole-genome BAM files contained all 8,000,000 original primary mate sequences and qualities exactly once. Re-extracting chromosome 22 reproduced every one of the 120,738 regional alignment records, including any secondary or placed records. The public spot prefixes, measured expression tables and original sample assignments are retained on the authorized study host. [Retained study data and verification](P223-RETAINED.json)
