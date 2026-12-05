# Plotting genomic tracks with Gviz

`gviz render` draws a locus using the original Bioconductor Gviz package. Supply an ordered track manifest, assembly, chromosome and genomic interval. The command writes a PDF or PNG, the underlying R track objects, a track inventory and a run record. [Study source evidence](STUDIES.md) · [Original runtime setup](RUNTIME.md)

```sh
java -jar "$JAR" gviz render --tracks tracks.tsv --genome hg38 \
  --chrom chr11 --from 61437743 --to 62237742 --version 1.46.1 \
  --gene-labels true --collapse-transcripts meta --format pdf --out region-plot
```

The manifest is tab-delimited with the header `name<TAB>kind<TAB>file`. Each line becomes one track, in file order. File paths may be relative to the manifest. An `axis` row has an empty file field, including its trailing tab. For example, the P175 preparation produces these tracks with two numeric point tables and one gene model.

```sh
printf 'name\tkind\tfile\nCoordinates\taxis\t\nTable S7 LD\tpoints\tr2.tsv\nTable S7 CADD\tpoints\tcadd.tsv\nRefSeq curated\tgene\tgenes.tsv\n' > tracks.tsv
```

## Choosing track inputs

| Kind | Required input |
| --- | --- |
| `axis` | Empty file field. Gviz draws genomic coordinates. |
| `gene` | TSV columns `chrom start end strand gene transcript exon symbol feature`. Use one row per exon or feature, preserving transcript membership and strand. Leave a missing exon identifier empty. A nonempty `NA` identifier remains literal text. |
| `gene-gtf` | A local GTF annotation. |
| `annotation` | TSV columns `chrom start end id strand`. |
| `points`, `signal` | TSV columns `chrom start end value` for a scatter or histogram track. |
| `heatmap` | `chrom start end` followed by numeric sample columns in the intended display order. |
| `bigwig` | Local bigWig with chromosome names and assembly matching the plot. |
| `alignments` | An indexed local BAM, with its adjacent BAI. |
| `links`, `p153-links` | TSV columns `chrom start end chrom2 start2 end2 score`. Both anchors must be on the same chromosome. Optional trailing columns `strand strand2` retain anchor orientation. |

`results/tracks.tsv` records both supplied rows and ranges recovered from the actual R objects. A positive exon input that collapses to an empty track fails validation. Table coordinates are **one-based and closed**. Convert zero-based BED starts by adding one. For gene labels, choose `--gene-labels true`. Use `--collapse-transcripts meta` for a gene-level view. Original GTF and bigWig files are read in their standard coordinate conventions.

P153's scored arcs use Gviz 1.46.1 and GenomicInteractions 1.36.0. The `p153-links` track applies the authors' score ordering, width transformation and color scale. `--link-threshold` sets the transformation parameter. Supply the predictions selected for the plot. For the P227 fusion-contig layout, use Gviz 1.38.4, `--profile p227-fusion`, gene and alignment tracks, and a highlights TSV with `chrom start end`. All tracks must use the same coordinate system as the fusion reference. [Source comparisons](ORIGINAL.md)

## Warnings and recovery

- **SKIP3** means a required local input, R executable or package is unavailable. Restore the named file and install the matching runtime, or select it with `--rscript` and `--r-library`. Retry with a fresh output directory.
- **FAIL2** means the command rejected an input or failed to verify the render. Inspect the console, `WARNINGS.md` and `original.log`. Check file headers, one-based coordinates, assembly, chromosome spelling and the alignment index.
- **Historical figure limits.** P175 does not identify the Gviz version or gene annotation used to draw its maps. P227's fusion figure requires the authors' individual alignment and fusion-contig inputs. The public study inputs support specific layers and panels. [P175 regional examples and table discrepancy](P175.md) · [Three-study availability](STUDIES.md)
