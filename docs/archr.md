# ArchR single-cell chromatin QC and doublet filtering

OmicsMatic runs ArchR 1.0.3 on a human hg38 single-cell ATAC fragment library to create a scored Arrow file with the tile and gene-score matrices. It checks retained cell identifiers and order against an independent Java implementation of the study QC and ArchR's per-sample doublet filter. The Java filter can also read an existing scored-cell table. [ArchR documentation](https://www.archrproject.com/reference/filterDoublets.html)

## Choose the study profile

| Profile | Minimum fragments | Minimum TSS enrichment | ArchR filter ratio |
| --- | ---: | ---: | ---: |
| `reproductive-paper` | 3,500 | 10 | 1 |
| `reproductive-notebook` | 1,779 | 8 | 1 |
| `intestinal` | 5,000 | 6 | 2 |
| `doublets-only` (cell table) | Already QC-filtered | Already QC-filtered | 1 |

Both reproductive profiles score cells after the original Arrow cutoffs of 1,000 fragments and TSS 4. They then apply the chosen QC profile. The notebook uses `log10(nFrags) >= 3.25`. Its table of 226,668 released cells includes 7,999 with TSS below 10 and none below 8. Fragment counts and doublet scores are absent from those metadata. [Reproductive-tract study](https://doi.org/10.1038/s41586-025-09875-2) · [Authors’ preprocessing](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187/preprocessing/scatacseq)

The intestinal study used ArchR 1.0.3 and scored doublets with 10 trials and dimensions 2 through 50. Its public script applies `filterRatio=2`. Its supplement describes a maximum of 10 percent predicted doublets. The software computes a sample-size-dependent quota, which reaches 10 percent at 5,000 post-QC cells and increases above that size. The command follows the script. All 178,030 final deposited cells meet both QC thresholds. They had already undergone subsequent cluster and lineage selection. [Intestinal study](https://doi.org/10.1038/s41588-026-02755-z) · [Supplementary Note](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41588-026-02755-z/MediaObjects/41588_2026_2755_MOESM1_ESM.pdf) · [Authors’ preprocessing](https://github.com/EthanZhaoChem/Crohns-Disease-scATAC-seq-Analysis/tree/ec3570ab3f112b29905a7f744d640f1f3434c173/03single%20cell%20atac%20preprocess)

The enhancer–gene benchmark used ArchR 1.0.2 to correlate peak accessibility with gene expression across aggregated cells. It used paired chromatin and RNA data, and its uniform benchmark considered peak–gene distances up to 1 Mb. This operation remains pending in OmicsMatic. [Benchmark study](https://doi.org/10.1038/s41588-026-02695-8) · [Authors’ prediction notebooks](https://github.com/anderssonlab/scE2G_analysis/tree/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction)

## Run from fragments

Use a BGZF-compressed, position-sorted standard fragments TSV (chromosome, start, end, barcode, count). A sibling Tabix index is supported. Use one original library per call and select the matching genome build. For comparisons, retain the complete library's barcode population and use the same software versions.

```sh
micromamba create -p "$HOME/.local/opt/omicsmatic/archr/1.0.3" \
  -c conda-forge -c bioconda r-base=4.4 r-archr=1.0.3 \
  bioconductor-bsgenome.hsapiens.ucsc.hg38=1.4.5 r-seurat
p="$HOME/.local/opt/omicsmatic/archr/1.0.3"
PATH="$p/bin:$PATH" java -jar omicsmatic.jar archr --method fragments \
  --fragments library.fragments.tsv.gz --sample my-library --profile intestinal \
  --rscript "$p/bin/Rscript" --out intestinal-qc
```

The command preserves input files. The `results` directory contains the scored Arrow, pre-doublet `cells.tsv`, original retained identifiers, native decisions, per-sample totals and R session versions. The Arrow contains all scored cells before the downstream doublet filter. Use `retained.txt` when reconstructing the filtered project. The output parent needs scratch space for a private copy of the fragments, temporary Arrow files and the output Arrow. The program sets the R seed to 1. The reproductive study’s ArchR release is unreported. Check both published profiles when comparing results.

## Run the Java filter on scored cells

```sh
java -jar omicsmatic.jar archr --method filter --cells cells.tsv \
  --profile reproductive-notebook --out notebook-qc
```

Supply a UTF-8 tab-separated table with unique column names, including `cell`, `Sample`, `nFrags`, `TSSEnrichment`, `DoubletEnrichment` and `DoubletScore`. Cell IDs must be unique across libraries. The rows must be in original cell order and must precede doublet filtering. Missing score or enrichment accepts `NA`, `NaN` or an empty field. A row with missing doublet metrics still contributes to its sample size after passing QC.

Within each sample of size *n* after QC, the filter ranks cells with enrichment at least 1 by decreasing enrichment, resolving ties in input order. It removes up to the integer part of `filterRatio * n * (n / 100000)`. Inspect `decisions.tsv` for every input cell and `samples.tsv` for the denominator and number eligible in each sample.

## Warnings and required actions

- **The reproductive panel did not yield usable doublet scores.** ArchR reported a UMAP projection R² of 0.68814, below its 0.9 cutoff, and assigned negative fallback scores. The two retained sets therefore compare QC thresholds only. Use the full original library to reassess doublets. In the intestinal panel, all 768 computed fragment counts and TSS values matched the deposited values, and ArchR removed 11 predicted doublets.
- **Missing scores or negative enrichment in another run.** Inspect the upstream log, score distribution and sample size before interpreting retained cells. Reapplying the filter to already filtered rows changes the denominator.
- **Exit 3** skips external execution when R, ArchR 1.0.3 or the human genome dependency is unavailable. Install the dependencies in an eligible environment and select its Rscript. An existing scored table can be filtered in Java.
- **Exit 2** indicates an input, upstream or verification failure. Inspect stderr, `WARNINGS.md` and any ArchR logs. Retry in a new directory after correcting the issue.
- **Study scope.** Cell-type assignment, integration, peak calling, lineage-specific reanalysis and quantitative trait mapping require additional inputs and analyses. The fragment panels validate the preprocessing operations on deposited study data. Package-generated doublet estimates depend on which cells enter scoring. [Paper roles](literature/archr/SOURCE-ROLES.json) · [Qualification](literature/archr/QUALIFICATION.json)
