# Native CELLECT gene-to-SNP annotation

`cellect annotate --backend native` implements the annotation used by CELLECT v.1.3.0 for a single human autosome. The reference and gene specificity file must use the same genome assembly and gene identifiers. The original workflow uses Ensembl release 91 GRCh37 gene coordinates and the supplied 1000 Genomes EUR Phase 3 BIM. Its default extends each gene by 100 kb at both ends and clips both ends to the chromosome bounds. [Pinned workflow](https://github.com/perslab/CELLECT/blob/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/cellect-ldsc.snakefile) · [Coordinate rule](https://github.com/perslab/CELLECT/blob/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/scripts/format_and_map_snake.py)

```sh
java -jar omicsmatic.jar cellect annotate --backend native --specificity human-esmu.csv.gz \
  --reference CELLECT-reference --chrom 22 --window-kb 100 --out new-chr22-annotations
```

The native operation accepts the CELLECT specificity CSV with a `gene` column and finite numerical cell-type scores. Reference files can also be supplied using `--gene-coordinates`, `--chrom-sizes` and `--bim`. The 6-column BIM determines row identity and order. Identifiers are matched literally, including any Ensembl version suffix. A repeated specificity gene takes its last row, as in the original pandas dictionary conversion, and produces a warning. Cell-type names follow CELLECT’s restrictions on whitespace, slashes and double underscores.

| File under `results/` | Meaning |
|---|---|
| `annotation.tsv.gz` | Thin SNP-by-cell-type annotation. Columns follow the original sorted label order. Each value is the maximum specificity across genes in the selected coordinate segment. An absent gene contributes zero. A SNP outside all segments receives zero for every annotation. |
| `control.tsv.gz` | One `all_genes_in_dataset` column. The value is one if the selected segment contains any input gene, including a gene with zero scores. |
| `variants.tsv.gz` | Ordered `CHR SNP CM BP GENES` columns. The last column lists all distinct gene IDs from the selected reference segment in BEDOPS order, including reference genes absent from the specificity matrix. |
| `run.json` | Source version, input dimensions, overlap counts and warnings. `matched_genes` counts distinct specificity IDs with coordinates on the chromosome. `overlaps` counts BIM rows hitting a gene-coordinate segment. |

CELLECT partitions the gene windows at all interval boundaries and uses BEDTools on zero-length BIM positions. A SNP can match two segments at their common endpoint. The original keeps the first hit by base position. BEDTools 2.27.1 checks finer index bins first and visits equally fine bins in genomic order. Consequently, a boundary SNP can take the annotation to its right. Duplicate positions retain all their original BIM rows. [Original annotation rule](https://github.com/perslab/CELLECT/blob/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/scripts/make_annot_from_geneset_all_chr_snake.py) · [Original control rule](https://github.com/perslab/CELLECT/blob/01fbc33df0be0ea2d2a7ca04f5ce470a6de33931/scripts/make_all_genes_snake.py)

If no specificity IDs match or all scores are zero, inspect the reported warnings and check genome build, chromosome numbering, window and literal gene IDs before LD-score analysis. Annotation generation alone provides no GWAS enrichment estimate.

The native and original implementations produced identical SNP identities, gene lists and all-genes controls for every one of the 141,123 chromosome 22 BIM rows in both the public release example and the P192 KOBS reanalysis. The maximum specificity difference was 1.12 × 10⁻¹⁶ or less. All nine independently generated original tables were byte-identical to their packaged original counterparts after decompression. [Comparison record](NATIVE-COMPARISON.json)

Across all 22 KOBS autosomes, the project compared 109,969,541 native SNP-by-cell-type specificity values against the authors’ Snakemake workflow on the same reanalysis inputs. The maximum absolute difference was 2.22 × 10⁻¹⁶. All 9,997,231 binary control values agreed exactly, and all native SNP identifiers, positions and ordering matched the reference BIMs. The final JAR also reproduced the earlier build’s chromosome 22 tables byte for byte after decompression. [Whole-genome comparison](NATIVE-GENOME.json)
