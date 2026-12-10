# Ballgown expression matrices from existing RNA measurements

`ballgown expression` reads sample-level `.ctab` files and writes one expression matrix for the selected feature type and measurement. P223 names Ballgown alongside HISAT2 and StringTie in its short-read RNA workflow. The authors report using Salmon for counts and edgeR for differential gene expression. They give no Ballgown release or function. [P223 methods](https://doi.org/10.1016/j.ajhg.2024.06.018)

## Extract a matrix

Give the command a tab-separated manifest. Each sample name and directory must occur once. Relative directories resolve from the manifest's directory. All samples must use the same feature annotation.

```text
sample	directory
library_B	quantification/library_B
library_A	quantification/library_A
```

```shell
omicsmatic ballgown expression --samples samples.tsv --feature transcript --measure FPKM --out transcript-fpkm
omicsmatic ballgown expression --samples samples.tsv --feature gene --measure FPKM --out gene-fpkm
omicsmatic ballgown expression --samples samples.tsv --feature exon --measure cov_sd --out exon-coverage-sd
```

| Feature | Measurements | Required files in each sample |
| --- | --- | --- |
| Transcript (default) | `FPKM` (default), `cov` | `t_data.ctab` |
| Gene | `FPKM` | `t_data.ctab`, `e_data.ctab`, `e2t.ctab` |
| Exon | `rcount` (default), `ucount`, `mrcount`, `cov`, `cov_sd`, `mcov`, `mcov_sd` | `e_data.ctab` |
| Intron | `rcount` (default), `ucount`, `mrcount` | `i_data.ctab` |

Use the tab-separated columns and headers written by StringTie or tablemaker. For transcript, exon and intron modes, the matrix holds the requested source column. The R accessors for these measurements are `texpr`, `eexpr` and `iexpr`. [Bioconductor Ballgown package and reference manual](https://bioconductor.org/packages/3.19/bioc/html/ballgown.html)

## How Ballgown computes gene FPKM

For each gene and sample, multiply each transcript's FPKM by the summed widths of its linked exons. Add these products across transcripts and divide by the number of bases covered by the gene's exon union. Widths use one-based inclusive coordinates. The union merges overlapping exons separately by chromosome and strand, including a separate unknown-strand group. Shared exon bases contribute to each transcript that contains them and count once in the same-strand denominator. This is Ballgown's `gexpr` calculation. [Ballgown expression accessors](https://github.com/alyssafrazee/ballgown/blob/master/R/ballgown-expr-methods.R)

For example, two transcripts with exon totals of 100 and 150 bases and FPKMs of 2 and 4 contribute 800 FPKM-bases. If their combined exon union spans 200 bases, the gene FPKM is 4. A missing transcript FPKM propagates to its gene in that sample.

## Read the outputs

- `expression.tsv` has one `feature_id` column followed by sample labels in manifest order. Transcript, exon and intron rows use the numeric `t_id`, `e_id` and `i_id` sorted numerically. Gene rows use `gene_id` sorted with UTF-8 C-locale collation. A missing value is written as `NA`.
- `features.tsv` links numeric feature IDs to chromosome, strand and coordinates. Transcript rows also carry `t_name`, `gene_id` and `gene_name`. Gene rows report transcript count and exon-union bases.
- In gene mode, `transcript-lengths.tsv` reports both the length printed in the first sample's transcript table and the summed linked exon widths used in the calculation. `WARNINGS.md` identifies discrepancies and missing measurements. The manifest records the measurement, row counts, sample manifest hash and the SHA-256 of each input file read.
- The command aligns measurements by ID even when file row orders differ. It checks shared feature coordinates and transcript assignments in every sample. In gene mode, it also checks each transcript's linked exon IDs and coordinates. Exit 2 identifies a malformed table, inconsistent assembly or unsupported measurement. Exit 3 identifies a missing required input. Correct the reported path or quantify against one shared assembly and rerun into a new output directory.

All 13 feature/measurement combinations were compared with the unmodified Ballgown 2.36.0 and 2.46.0 accessors on two datasets. The first contained the package's 20 simulated libraries. The second used two libraries with overlapping and opposite-strand transcripts, a missing FPKM and a zero. Each R release agreed on feature and sample order, two missing values and 126,758 finite measurements. The largest absolute difference was 1.14 × 10⁻¹². [Native qualification](NATIVE-QUALIFICATION.json)
