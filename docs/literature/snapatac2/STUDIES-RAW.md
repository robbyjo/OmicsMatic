# P043 raw mouse-brain reanalysis

The 9L hypothalamus library contains 128,730,767 demultiplexed read pairs from 73,648 observed barcodes. We selected each barcode whose SHA-256 digest starts with a zero byte, before consulting the published atlas labels or QC. The resulting 308 barcodes contributed 531,774 complete pairs. These reads provide a direct test of fragment calling and QC, including cells absent from the processed atlas. [NeMO release](https://assets.nemoarchive.org/dat-bej4ymm) · [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7876880) · [Public source generations](STUDIES-RAW-REFERENCES.json)

We aligned the selected pairs with BWA-MEM 0.7.18 and an independent public UCSC mm10 index, then sorted the alignments with samtools 1.19.2. The authors used SnapTools’ BWA interface and a lab-local index. Their exact BWA build and reference payload remain unidentified. We retained all reads for selected barcodes, including those with low coverage. [Author alignment configuration](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/4605d86a83fe45a38e656ba87df85fe99762f358/00.data.preprocess/src/main/resource/config.json) · [SnapTools alignment code](https://github.com/r3fang/SnapTools/blob/master/snaptools/alignment.py)

Original SnapATAC2 2.4.0 and the packaged `fragments` command returned identical sets of **262,641** genomic fragment records, including barcode and multiplicity. Their summed multiplicity was 418,384. All records appeared in the same barcode order. Within barcodes, 38 positions differed in the two output streams. Comparisons of files from independent runs should sort complete records or compare their multisets.

## Quality control

For every barcode, the direct upstream run, packaged upstream run and native Java run agreed exactly on fragment count, TSSe, duplicate fraction, mitochondrial fraction and the QC decision for each case below. The published sample file contains 45 survivors from the prespecified partition. The two additional barcodes passing QC were absent from the published post-doublet file. Their historical reason for exclusion cannot be determined from that file. [Per-case numerical checks](STUDIES-RAW-COMPARISON.json) · [Published atlas comparison](STUDIES.md)

| Source edition and annotation | Thresholds | Barcodes passing QC | Published survivors passing |
|---|---|---:|---:|
| 2.4.0, GENCODE M16 comprehensive | ≥1,000 fragments and TSSe ≥10 | 45 of 308 | 43 of 45 |
| 2.4.0, GENCODE M25 BASIC | ≥1,000 fragments and TSSe ≥10 | 47 of 308 | 45 of 45 |
| 1.99.99.3, GENCODE M16 comprehensive | ≥1,500 fragments and TSSe ≥2 | 45 of 308 | Independent test of the P099 thresholds on P043 mouse reads |

The published P043 methods specify v16 for TSS positions. The deposited final code uses the SnapATAC2 mouse genome helper, whose 2.4.0 distribution pins the M25 BASIC GFF3. For the 45 matching published barcodes, the median absolute fragment-count difference in the independent alignment was 26. Median absolute TSSe differences were 1.282 for M16 and 0.612 for M25. The corresponding Pearson correlations with deposited TSSe were 0.948 and 0.985. The authors’ chromosome list contains 21 nuclear chromosomes. The alignment also produced 1,764 mitochondrial fragment rows. Adding chrM to a copy of that list provided an explicit axis for all records. In the original 2.4.0 M25 import, using either chromosome list yielded identical QC measurements and decisions for all 308 barcodes. [Numerical differences](STUDIES-RAW-COMPARISON.json) · [Authors’ QC workflow](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/4605d86a83fe45a38e656ba87df85fe99762f358/01.clustering/script/sa2.qc.dlt.py)

**Subset-dependent doublets.** Before applying a doublet filter, we scored all 47 cells that passed M25 QC using the author tile workflow. Upstream and packaged results matched on all 47 observed scores and probabilities, 94 simulated scores and two positive calls. Of the 45 newly retained cells, 44 appear in the published survivors and one is absent. This comparison uses 47 cells from one raw barcode partition. The historical study scored each complete QC-passing library and supplied no independent doublet truth labels. [Raw result checks](STUDIES-RAW-COMPARISON.json)

## Reproduce

Restore the eight processed-study references and the eight raw-analysis references by their recorded generations. The NeMO bag also gives the original MD5 for the raw tar archive. Set `src` to the absolute directory holding the study scripts, `jar` to the final CLI JAR, and `py24` and `py199` to the pinned SnapATAC2 interpreters. Prepare the released `prepared/P043.h5ad` as described in the processed study guide. Run in a private study directory with `originals/` holding restored files. Use new output directories. [Raw restoration commands](STUDIES-RAW-REFERENCES.json) · [Processed originals](STUDIES-REFERENCES.json) · [Processed study guide](STUDIES.md)

```bash
python3 "$src/study_raw.py" originals raw --bwa /path/to/bwa --samtools /path/to/samtools
"$py24" "$src/study_raw_qc.py" fragments raw/aligned.bam raw/direct-fragments
java -jar "$jar" snapatac2 fragments --bam raw/aligned.bam --out raw/packaged-fragments
python3 "$src/study_raw_qc.py" prepare .

for name in v24-m16 v24-m25 legacy-m16; do
  version=2.4.0
  python_bin="$py24"
  annotation=originals/gencode.vM16.annotation.gtf.gz
  if [ "$name" = v24-m25 ]; then annotation=originals/gencode.vM25.basic.annotation.gff3.gz; fi
  if [ "$name" = legacy-m16 ]; then version=1.99.99.3; python_bin="$py199"; fi
  "$python_bin" "$src/study_raw_qc.py" qc "$version" raw raw/mm10.with-mito.sizes "$annotation" "raw/direct-$name"
  for engine in qc qc-native; do
    java -jar "$jar" snapatac2 "$engine" --version "$version" --fragments raw/fragments.tsv \
      --chrom-sizes raw/mm10.with-mito.sizes --annotation "$annotation" --out "raw/$engine-$name"
  done
done

"$py24" "$src/study_raw_qc.py" qc 2.4.0 raw originals/mm10.chrom.sizes.lite \
  originals/gencode.vM25.basic.annotation.gff3.gz raw/direct-original-axis
"$py24" "$src/study_raw_qc.py" doublets raw/qc-v24-m25/results/qc.h5ad \
  originals/mm10.blacklist.bed raw/doublets-direct
java -jar "$jar" snapatac2 doublets --input raw/qc-v24-m25/results/qc.h5ad \
  --blacklist originals/mm10.blacklist.bed --seed 0 --out raw/doublets-packaged
"$py24" "$src/study_raw_compare.py" . "$jar" raw-comparison.json
```
