# Published peak annotations in the colorectal cancer study

Law and colleagues used nf-core/chipseq and nf-core/atacseq 1.2.1 to process ChIPmentation and Omni-ATAC data. They assigned a score of 2 when a tested variant fell in an ATAC peak or a CTCF peak. Those two indicators appear in Supplementary Table 2 and in the source data for the three example regions in Figure 3. [Paper](https://doi.org/10.1038/s41588-024-01900-w) · [Supplementary Table 2](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-024-01900-w/MediaObjects/41588_2024_1900_MOESM4_ESM.xlsx) · [Figure 3 source data](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-024-01900-w/MediaObjects/41588_2024_1900_MOESM6_ESM.txt)

| Published peak indicator | Positive among 8,880 variants in Table 2 | Positive among 128 variants in Figure 3 | Figure 3 values matched to Table 2 |
| --- | ---: | ---: | ---: |
| ATAC | 412 | 10 | 128 of 128 |
| CTCF | 244 | 6 | 128 of 128 |

The comparison joins on the authors’ exact rsIDs. A score of zero is retained, as is the published value 2. Both releases agree on every comparison. The two release files originate from the same study. To compare the underlying genomic intervals, obtain the original BED files and their build and cell-line assignments through the EGA data access process. [Comparison receipt](PUBLISHED-ANNOTATIONS.json) · [ChIP dataset](https://ega-archive.org/datasets/EGAD50000000295) · [ATAC dataset](https://ega-archive.org/datasets/EGAD50000000296)

Supplementary Figure 9 on PDF pages 14–17 uses the **Intervene** program to plot intersections among the cell-line peak sets. The seven panels cover ATAC, CTCF and five histone marks. These are set-intersection summaries. Individual peak coordinates are available through the EGA deposit. This supplementary software use is recorded here for follow-up. [Supplementary Figure 9](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-024-01900-w/MediaObjects/41588_2024_1900_MOESM1_ESM.pdf)

To repeat the annotation comparison, download the linked workbook and Figure 3 text file into the same directory with their publisher filenames. Use Python with `openpyxl` and a fresh output path. The script verifies both source checksums before reading the tables and lists any missing variants or differing scores. [Comparison script](../../../tools/literature/nfcore_p169/publisher_source.py)

```sh
python tools/literature/nfcore_p169/publisher_source.py --sources public-supplements --out annotation-comparison.json
```
