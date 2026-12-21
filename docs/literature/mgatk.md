# P144 single-cell mitochondrial heteroplasmy

Use `mitohpc mgatk` for four human mitochondrial sites in [Boscenco et al., Nature Genetics](https://doi.org/10.1038/s41588-025-02374-0).
The Java implementation accepts filtered mitochondrial alignments, strand counts or previously measured focal frequencies. It can relate these measurements to normalized expression. No Python, R or mgatk installation is required to run the analysis.

**Choose the analysis profile first.** The [article Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/) and the authors' [143B](https://github.com/reznik-lab/rrna-hotspots/blob/8c5d6d7d572bf1c37e2976f691568b1698ab9015/src/143b/rnaseq_lm_correlatehetgenexpression.R) and [HEK293](https://github.com/reznik-lab/rrna-hotspots/blob/8c5d6d7d572bf1c37e2976f691568b1698ab9015/src/hek293/process_seurat_hek.R) scripts use different filters. Always report the selected profile. Use separate runs for different libraries.

| Rule | Default `methods` | `143b` | `hek293` |
| --- | --- | --- | --- |
| RNA feature count | 1,000 through 7,000 inclusive | 1,001 through 6,999 | 1,001 through 6,999 |
| Mitochondrial percent | ≤ 5 | < 5 | < 15 |
| m.1227 depth | 26–249 | 25–249 | 25–249 |
| Denominator from counts | alternate + reference | total coverage | total coverage |
| Focal fraction for rank tests | all passing | > 0.05 | > 0.05 |
| Sides of each threshold | below and above | below and at least | below and at least |

The additional script rules follow the authors' [coverage calculation](https://github.com/reznik-lab/rrna-hotspots/blob/8c5d6d7d572bf1c37e2976f691568b1698ab9015/src/143b/variant_calling.R), [HEK expression analysis](https://github.com/reznik-lab/rrna-hotspots/blob/8c5d6d7d572bf1c37e2976f691568b1698ab9015/src/hek293/rnaseq.R) and [threshold analysis](https://github.com/reznik-lab/rrna-hotspots/blob/8c5d6d7d572bf1c37e2976f691568b1698ab9015/src/143b/geneexpression_het_delta_boxplots_143b.R). Supplied fractions are always used as recorded. Check their rounding and denominator before combining results.

## Run the examples

Replace `omicsmatic.jar` with the installed JAR. The [comparison program](../../tools/literature/mgatk/verify.py) creates the example inputs with `--examples data`. Choose a new output directory for each run.

```sh
java -jar omicsmatic.jar mitohpc mgatk --cells data/qc.tsv --input data/input.bam --out reads
java -jar omicsmatic.jar mitohpc mgatk --cells data/qc.tsv --input data/input.bam --overlap true --base-quality 20 --map-quality 10 --out paired-filtered
java -jar omicsmatic.jar mitohpc mgatk --cells data/cells.tsv --counts data/counts.tsv --expression data/expression.tsv --adjust true --out model
```

**Inputs must be anonymous.** Keep alignments, cell identifiers and output files private. Use tab-separated text with headers, optionally gzip compressed. Supply `--cells` with unique `barcode`, nonnegative integer `features` and `mitochondrial_percent` on a 0–100 scale. Use matching barcodes containing letters, numbers or `._:+-` and reserve `NA` for missing data.

Choose one source of measurements.

* **SAM or BAM** (`--input`). Start after alignment to the appropriate masked reference, upstream filtering, barcode selection and duplicate removal. Use mapped mitochondrial reads only, one rCRS-coordinate contig (`chrM`, `MT` or `NC_012920.1`, 16,569 bases), with base qualities. An absent `CB` tag skips the read. Change the barcode tag with `--tag`. An unknown barcode stops the analysis. No realignment, duplicate removal or reference-mask verification takes place here.
* **Counts** (`--counts`). Supply `barcode position A_forward A_reverse C_forward C_reverse G_forward G_reverse T_forward T_reverse` as tab-separated columns. Use one row per barcode and position, nonnegative integer counts and the sites m.1227G>A, m.9369T>C, m.1230C>T and m.1233C>T. Absent site rows mean zero coverage. Reuse `counts.tsv` from an alignment run. The first site is focal.
* **Processed measurements** (`--frequencies`). Supply one row per cell with `barcode depth h1227`. Enter a fraction from 0 to 1, or `NA` when unavailable. Depth zero requires `NA`. This option preserves reported precision and does not infer strand counts or support adjustment.

The [mgatk 0.7.0](https://pypi.org/project/mgatk/0.7.0/) tenx counters use strict mapping and base quality thresholds, both zero by default. Depth includes all passing A/C/G/T observations. The default counts both mates. With `--overlap true` sort lexically by query name. Only groups of two reads on opposite strands for the same barcode qualify. A single mate passing the mapping filter contributes its full aligned bases. When both pass, the upstream rule uses the aligned forward overlap length, compares the forward suffix to the reverse prefix and assigns higher quality first. The first half of tied indices go to the forward strand, rounded down. Check clipped or gapped alignments carefully. The study does not specify the overlap setting.

## Expression and interpretation

For `--expression` supply `gene` followed by unique barcode columns, one unique gene per row, and finite nonnegative normalized RNA values including zeros. Include all passing cells. Extra columns are excluded with a warning. Use simple unquoted fields. For every gene with more than 50 expressing cells, `associations.tsv` ranks the Spearman coefficient by decreasing Fisher z. Each threshold in `thresholds.tsv` needs 100 expressing cells on each side for the absolute difference in Fisher z. The nine internal cutoffs are 0.1 through 0.9. Script profiles follow the floating-point steps of the authors' R sequence. Zero expression is excluded from rank tests. Perfect correlations retain infinite z. Unavailable estimates use `NA` and a status.

With `--adjust true`, `adjusted.tsv` fits a separate linear model for each gene using an intercept, focal heteroplasmy and the three additional sites. This model includes zero expression and all complete cases after cell QC. The `143b` profile also needs more than ten reads at each covariate. Check retained sample sizes, rank, standard errors and nominal two-sided P values. Pathway enrichment and multiple-testing correction are separate steps.

**Inspect `cells.tsv`, `analysis-status.json`, stderr and any `WARNINGS.md` before interpretation.** A run can finish with no passing cells. Review the first failed filter per cell and check coverage, barcode matching and units. On **SKIP3** restore the missing input or skip that analysis. On **FAIL2** correct the file, alignment order or options and use a new directory. Failed runs discard partial measurements.

## Verification

The original tenx kernels were checked against SAM and BAM in both overlap modes at two quality settings. All 512 strand entries matched. Base R independently checked 367 numeric values for rank correlations, threshold differences and covariate adjustment. The [released summaries](https://github.com/reznik-lab/rrna-hotspots/tree/8c5d6d7d572bf1c37e2976f691568b1698ab9015/results) cover 32,836 depth records and 47,506 reported gene correlations across three libraries.

For HEK293, the [processed matrix](https://zenodo.org/records/15367353) contains 8,122 cells. Applying Methods QC again would retain 7,994. The script profile keeps 8,122 and its fraction filter leaves 7,132 before each gene's expression filter. Of 36,601 genes, all 16,566 passing genes match the published list. The largest absolute differences for rho and Fisher z were below 7 × 10⁻¹⁶. This check starts from processed RNA and recorded frequencies. Original read processing, the 143B expression matrix and pathway results remain outside this comparison.

To replay, use a private scratch directory with Python 3.11+, R and Matrix. For the first command use Linux with pysam 0.23.3 and NumPy 2.2.6. Set `refs` to an existing directory. The second command downloads pinned public study inputs, including the compressed HEK293 member of the Zenodo archive. Allow several GB for temporary files. Standard analysis needs none of these downloads.

```sh
python3 tools/literature/mgatk/upstream.py > refs/upstream.json
python3 tools/literature/mgatk/verify.py --jar omicsmatic.jar --refs refs --examples data --out comparison.json
```
