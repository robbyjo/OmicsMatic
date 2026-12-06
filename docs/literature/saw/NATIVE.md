# Native square-bin expression

`saw bin-expression` computes gene-level and spatial expression from a tissue GEM or the bin1 layer of a square-bin GEF. It reports the stored counts that SAW 7.0.1 writes with `cellCut bgef`. The runtime identifies its writer as geftools 0.8.14. The official kidney download also includes older precomputed grids tagged geftools 0.8.6.

```shell
java -Xmx2g -jar omicsmatic.jar saw bin-expression --gem section.tissue.gem.gz --bin-size 40 --out tissue-bin40
java -Xmx2g -jar omicsmatic.jar saw bin-expression --gef section.tissue.gef --bin-size 100 --out tissue-bin100
```

Use a fresh output directory. The spill sort uses temporary space on the output filesystem. A complete slide can yield tens of millions of gene/bin records, so reserve space there for sorting and the uncompressed results.

## Inputs and coordinates

Released GEMv0.1 tables use `geneID, x, y, MIDCount` and optional `ExonCount` as tab-separated fields. Plain and gzip input are accepted. Supply integer molecule counts. The reader retains a separately named `geneName` column if provided. The original 0.8.14 GEM comparison uses its four- and five-field layouts.

For GEF, the reader fetches the `offset` and `count` range of each gene from `/geneExp/bin1/gene`, then reads every associated `/geneExp/bin1/expression` row and optional same-length `exon` vector. Bin1 data are required to reconstruct another resolution. Spot-level normalized expression and cell lists do not supply these bin1 molecule observations.

An input coordinate `x` maps to `floor(x / bin_size) * bin_size`, and likewise for `y`. Output coordinates are the local lower edges of the squares. GEM offsets or the GEF bin1 origin are carried into the manifest separately. An input whose first observed molecule is far from zero still uses the original grid. With an already-coarsened GEM, those reported source coordinates are all that are available. A finer requested width cannot recover the positions inside the source bins.

## Products

| File | Contents |
| --- | --- |
| `gene-expression.tsv` | `geneID, geneName, x, y, MIDCount, ExonCount`. Bin1 preserves multiplicity at repeated gene coordinates. Larger bins sum counts per gene and coordinate. |
| `whole-expression.tsv` | `x, y, MIDCount, geneCount, ExonCount` for nonempty stored spatial bins. At bin1, `geneCount` counts input rows, including repeated gene/coordinate rows. At larger widths it counts gene/bin records. Empty exon fields indicate an absent input exon dataset. |
| `gene-stats.tsv` | At width 100, `geneID, MIDCount, E10`. E10 is the percentage of a gene’s source MIDs in its largest `floor(number_of_gene_bins / 10)` binned counts. Zero total yields `NaN`. The stored unsigned total orders the rows descending, with identifier as tie-breaker. |
| `manifest.yaml` | Input digest and operator metadata including width, source rows, source offsets, occupied bins, chosen maximum MID and availability of exon counts. |

The whole-expression writer uses fixed-width storage. Bin1 sums use 16 bits. For larger bins the original chooses the unsigned MID field width from the sorted occupied counts at zero-based index `floor(n * 0.999)`. A high outlier can exceed that field and be stored at its upper limit even though the gene table preserves the uncapped count. The native sparse result mirrors those stored values. It emits the gene records in first-seen gene order with sorted coordinates. Compare those records using gene, coordinate, count, exon and multiplicity because the original parallel writer can emit a different physical row order. [Original bin aggregation](https://github.com/STOmics/geftools/blob/9be6b56ecf31c057248e43636f6b0f4e39faafac/bin_task.cpp) · [Whole-grid summary](https://github.com/STOmics/geftools/blob/9be6b56ecf31c057248e43636f6b0f4e39faafac/main_bgef.cpp) · [GEF storage](https://github.com/STOmics/geftools/blob/9be6b56ecf31c057248e43636f6b0f4e39faafac/bgef_writer.cpp)

## Original comparison

The verifier uses all bin1 records from a prespecified 512 × 512 square of the public mouse-kidney tissue GEF. It also exercises separated duplicate gene rows, zeros, absent exons, field saturation and bin100 integer rollover. It invokes the original on both the GEM and the resulting bin1 GEF and checks complete keyed multisets, occupied grids, exon values, and ordered E10 statistics. The native output starts with molecule counts. Alignment, spatial-barcode correction, tissue detection and cell segmentation have separate inputs and validation requirements. [Preparation](../../../tools/literature/saw/native_prepare.py) · [Comparator](../../../tools/literature/saw/native_compare.py)


On the official kidney tissue GEF, the 512 × 512 selection contained 255,716 bin1 records from 12,950 genes, totaling 352,644 MIDs and 339,339 exons. All 16 direct SAW 7.0.1 comparisons passed. A second prespecified 400 × 400 region came from the independently released raw kidney GEF. It contained 157,358 bin1 records. At bin50 and bin100, native values matched all 151,770 deposited gene/bin records and all 80 occupied spatial bins. The two rectangles and their source files differ. [Direct comparisons](NATIVE-COMPARISON.json) · [Published-grid comparison](NATIVE-PUBLISHED.json) · [Published-grid verifier](../../../tools/literature/saw/native_published.py)
