# Mouse brain chromatin accessibility in P043 and P099

## P043 adult mouse atlas

The authors processed 234 libraries from 117 dissections. They used SnapATAC2 for fragment import, cell quality control, modified Scrublet, 500-bp genomic tiles, feature selection, spectral embedding, nearest neighbours, Leiden clustering and gene activity. Their deposit warns of file-format changes in 2.5.0. We used the compatible 2.4.0 release for these comparisons. The precise version used for each historical analysis is unknown. [Article](https://www.nature.com/articles/s41586-023-06824-9) · [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246791)

The first listed sample, GSM7876880, is the HY-4 hypothalamic dissection from a pool of six mice. Its released H5AD contains 11,316 nuclei that passed QC and doublet removal. It stores base-resolution insertion counts, a 500-bp tile matrix, QC measurements, raw doublet scores and posterior probabilities. Paired fragment endpoints cannot be recovered from that insertion matrix. Supplementary Table 2 contains 2,355,842 atlas nuclei. All 11,316 matching sample barcodes were found in both releases. Fragment counts agreed exactly and the largest absolute TSSe difference was 4.98 × 10⁻¹⁴. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7876880) · [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC10719105.1/41586_2023_6824_MOESM3_ESM.zip)

The final author workflow constructs 500-bp tile features, masks the blacklist, removes both 0.5% coverage tails and runs Scrublet with expected doublet rate 0.08. An earlier script used gene activity. The final helper explicitly records the change to tiles. The paper describes a cutoff on “scores.” The removal script actually keeps `doublet_probability <= 0.5`. In the deposited sample, every retained nucleus has at least 1,000 fragments, TSSe ≥10 and probability ≤0.5. [Final tile workflow](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/4605d86a83fe45a38e656ba87df85fe99762f358/01.clustering/script/sa2.qc.dlt.py) · [Removal criterion](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/4605d86a83fe45a38e656ba87df85fe99762f358/01.clustering/script/sa2.rm.dlt.py) · [Earlier gene-matrix script](https://github.com/beyondpie/CEMBA_wmb_snATAC/blob/4605d86a83fe45a38e656ba87df85fe99762f358/00.data.preprocess/src/main/python/sa2.01.preprocess.py)

| Direct SnapATAC2 2.4.0 versus the packaged command | Result |
|---|---|
| Full-sample gene activity | All 11,316 cell IDs, 55,291 gene names and 36,166,069 nonzero integer counts matched. |
| Tiles and 50-neighbour graph on 1,024 cells | Rebuilding the tile matrix from insertions reproduced every original deposited tile count for these cells. The two engines matched on all selected features, 51,200 neighbour assignments and their distances. |
| Leiden partitions | At resolutions 0.2 and 0.8, the two engines matched all 1,024 labels and both silhouettes. The new single-library partitions contained five and seven clusters, respectively. Their adjusted Rand indices against the published full-atlas L1 labels were 0.799 and 0.451. |
| Post-filter doublet rerun | The final package matched the first direct run on 1,024 observed scores, 2,048 simulated scores, 1,024 probabilities and all calls. Seven previously retained cells exceeded the probability threshold in this subset rerun. |

The subset uses the 1,024 lowest SHA-256 hashes of exact barcodes and preserves the deposited row order. It is a new single-library analysis of cells that survived the authors’ original filtering. Estimating the sensitivity or specificity of the original doublet calls requires the cells they removed and independent truth labels. The gene-activity run uses the original 2.4.0 `genome.mm10` companion file, GENCODE M25 BASIC. P043 names GENCODE v16 for its TSS analysis. [Technical comparison](STUDIES-COMPARISON.json) · [SnapATAC2 2.4.0 reference source](https://github.com/kaizhang/SnapATAC2/blob/0263317b046da2b90198fb86158573a41c7fb5e0/snapatac2-python/snapatac2/datasets.py)

**Spectral and doublet warnings.** SnapATAC2 returned 18 of the 50 requested weighted spectral components. All graph comparisons use those 18. Three independently launched upstream doublet runs used seed 0. All observed scores and threshold calls matched across runs, while the largest simulated-score difference was 0.003316 and the largest probability difference was 0.000148. An earlier candidate failed the prespecified strict numerical check on those two vectors, with discrepancies equal to the largest original-repeat differences. Review continuous scores and probabilities when evaluating observations near a threshold. [All comparisons and original-repeat errors](STUDIES-COMPARISON.json)

## P099 EasySci mouse atlas

The authors name SnapATAC2 1.99.99.3 for EasySci-ATAC preprocessing. They describe cutoffs of 1,500 fragments and TSS enrichment 2, followed by separate iterative removal of potential doublets and doublet-derived subclusters. scJoint supplied cross-modality annotation. The released mouse peak counts are attributed to an HTSeq-based counting script. The human component is RNA sequencing. [Article](https://www.nature.com/articles/s41588-023-01572-y) · [Mouse ATAC sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6538357) · [Authors’ processing-code release](https://zenodo.org/records/8395492)

We read every one of the 756,374,708 deposited peak-matrix entries. There are 339,951 peaks and 376,309 annotated nuclei across 20 condition labels and 31 main clusters. Every cell’s column sum equals its independently released reads-in-peaks measurement exactly. Counting nonzero peaks instead of reads disagrees for every cell. The published annotation contains total reads, reads in peaks, peak ratio, main cluster, two UMAP coordinates and condition. It does not provide fragment pairs, per-cell TSS enrichment or rejected cell barcodes for an exact historical QC replay. The underlying mouse sequencing reads are separately available as 104 paired archives under SRX17414910. [Processed file descriptions](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212606/suppl/GSE212606_processed_data_file_descriptions.txt.gz) · [Raw experiment](https://www.ebi.ac.uk/ena/browser/view/SRX17414910) · [Atlas comparison](STUDIES-COMPARISON.json)

## Reproducing the processed-data comparisons

Restore the eight source files using the generation-specific commands and verify their checksums. Decompress the GEO `.h5ad.gz` into `prepared/P043.h5ad`. Use `study_inputs.py P043 originals prepared P043.json` and the corresponding `P099` command to rebuild the study comparisons and fixed barcode list. The direct runner calls the unchanged 2.4.0 Python functions. Keep all sample-level analyses in a private working directory. [Public input generations and SHA-256](STUDIES-REFERENCES.json) · [Original study runner](../../../tools/literature/snapatac2/study_direct.py) · [Comparison source](../../../tools/literature/snapatac2/study_compare.py)

```bash
for op in gene-activity cluster doublets subset; do
  "$snap_python" "$src/study_direct.py" "$op" originals prepared "direct-$op"
done
for rep in 2 3; do
  "$snap_python" "$src/study_direct.py" doublets originals prepared "direct-doublets-rep$rep"
done
java -jar "$jar" snapatac2 gene-activity --input prepared/P043.h5ad \
  --annotation originals/gencode.vM25.basic.annotation.gff3.gz --out final-gene
java -jar "$jar" snapatac2 cluster --input prepared/P043.h5ad --blacklist originals/mm10.blacklist.bed \
  --level 1 --resolutions 0.2,0.8 --barcodes prepared/P043-barcodes.tsv --seed 0 --out final-cluster
java -jar "$jar" snapatac2 doublets --input direct-subset/subset.h5ad \
  --blacklist originals/mm10.blacklist.bed --seed 0 --out final-doublets
"$snap_python" "$src/study_compare.py" . final "$jar" comparison.json
```
