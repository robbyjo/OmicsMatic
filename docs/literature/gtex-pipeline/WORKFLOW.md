# Broad GTEx RNA-seq aggregation and eQTL expression preparation

Four commands implement two stages used in the paper catalog. `aggregate-rsem` combines per-sample RSEM quantifications. `prepare-expression` produces normalized phenotypes and transcription-start positions for cis-eQTL mapping. Both run locally from Java. The corresponding `-original` commands run the bundled Broad scripts with the supplied Python environment. [Pinned RNA-seq source](https://github.com/broadinstitute/gtex-pipeline/blob/728ea22d24361cf659e10dd0ff71e2faecbeab03/rnaseq/src/aggregate_rsem_results.py) · [Pinned QTL source](https://github.com/broadinstitute/gtex-pipeline/blob/728ea22d24361cf659e10dd0ff71e2faecbeab03/qtl/src/eqtl_prepare_expression.py)

## Aggregate RSEM output

```sh
java -jar omicsmatic.jar gtex-pipeline aggregate-rsem \
  --rsem-list genes.list --columns expected_count,TPM,FPKM --prefix cartilage --out gene-matrices
java -jar omicsmatic.jar gtex-pipeline aggregate-rsem \
  --rsem-list isoforms.list --columns expected_count,TPM,FPKM,IsoPct --prefix cartilage --out transcript-matrices
```

Each list contains one input path per line, in sample order. Relative paths resolve from the directory where the command was invoked. All input filenames must contain `gene` for gene products or `isoform` for transcript products. Use distinct sample identifiers before the first dot in each basename. For example, `S107.rsem.genes.results.gz` produces the column `S107`.

Each requested metric produces a separate table. Gene results begin with `gene_id` and `transcript_id(s)`. Transcript results begin with `transcript_id` and `gene_id`. Feature IDs form an outer join, with the first sample’s order followed by newly observed features. Annotations come from the first sample. Missing values remain empty. Within each chunk, the original HDF implementation requires unique sample labels. Duplicated feature IDs require identical index order across files.

The default `.txt.gz` files print float32 values at five significant digits. Use `--parquet true` for the unrounded float32 data and pandas feature index. `--chunk-size` defaults to 500 samples. Java spools aligned sample columns to temporary disk and writes row blocks, so provide scratch space on the output volume. Native Parquet uses the bundled DuckDB driver. For columns whose names differ only in case, select `aggregate-rsem-original` with `--parquet true`.

## Prepare expression for cis-eQTL mapping

```sh
java -jar omicsmatic.jar gtex-pipeline prepare-expression \
  --tpm tissue_tpm.gct.gz --counts tissue_counts.gct.gz --gtf genes.gtf.gz \
  --sample-to-participant samples.tsv --normalization-method tmm --prefix blood --out phenotypes
```

Supply matching count and normalized-abundance matrices with gene rows and sample columns. A GCT has two metadata lines and a header beginning with `Name` and `Description`. A Parquet input should carry the corresponding pandas gene index. RSEM aggregation tables include their own annotation column. When converting them to GCT, use the feature as `Name` and its annotation as `Description`. The sample-to-participant file has two tab-separated columns and no header. Preserve leading zeroes in identifiers. `--sample-ids` and `--chrs` take one identifier per line.

A gene passes if at least 20% of selected samples have TPM ≥ 0.1 and at least 20% have counts ≥ 6. The two sets of passing samples can differ. Change these cutoffs with `--tpm-threshold`, `--count-threshold` and `--sample-frac-threshold`. With `--convert-tpm true`, the program first rescales each abundance column to sum to one million.

- **TMM** computes effective library sizes from the complete count matrix before applying the expression mask. It then inverse-normalizes each retained gene across participants.
- **Quantile normalization** (`--normalization-method qn`) uses the filtered abundance matrix. It applies pyQTL’s tie rule and then the same per-gene inverse-normal transformation.

Use matrices with the same ordered gene and sample identifiers. The original program aligns the gene labels while combining the two filtering masks, then applies the Boolean values positionally. Reordered input genes can therefore yield unexpected selections. Filtering precedes chromosome and annotation selection. The default chromosome set is chr1–chr22 and chrX. A qualifying gene needs a matching transcript feature and gene identifier in the GTF. The output uses a one-base BED interval at the strand-dependent TSS, then one column per selected participant. The default product is `blood.expression.bed.gz` with a tabix index. `--parquet true` produces `blood.expression.bed.parquet`.

The native TMM calculation follows the float32 or float64 logarithm and reduction order of the qualified NumPy 1.26.4 AVX512_SKX build. Java applies those operations on each supported CPU. Other NumPy builds can round a value at a trimming cutoff differently. For exact reproduction of a particular original environment, use the original adapter with that Python installation. [Numerical comparison](ORIGINAL-NUMERICS.json)

## Reproducing row order at shared transcription start sites

When two genes share a chromosome and TSS, the native BED keeps their annotation order. Broad pyQTL 0.1.10 first sorts the full transcript annotation within each chromosome using NumPy’s default unstable sort. Its later coordinate sort preserves that earlier order within each tie. In P157’s primary 20,304-row output, four positions differ within two pairs of genes sharing a TSS. Preserving the public expression files’ literal, repeated feature names gives ten positions in five such pairs across 20,329 rows. Each affected position has the same chromosome, start and end in both products. Compare phenotypes by chromosome, start, end, gene ID and occurrence for duplicate rows. The paper comparison checks all 1,019 samples by these keys. [Study comparison](STUDY-COMPARISON.json)

For the tested Python ordering, rerun the same inputs and options with `gtex-pipeline prepare-expression-original`. On the authorized Linux host, pass `--python /home/joehanesr/.local/opt/omicsmatic/gtex-pipeline/728ea22/bin/python`. On another host, restore the pinned Python environment and pass its interpreter path. The recorded Linux environment uses pyQTL 0.1.10, pandas 2.2.3 and NumPy 1.26.4. [Package and runtime versions](RUNTIME.json) · [Restore instructions](ORIGINAL.md)

## Original programs

Substitute `aggregate-rsem-original` or `prepare-expression-original` and append `--python /path/to/environment/bin/python`. The CLI also reads `GTEX_PIPELINE_PYTHON` and searches PATH for `python`. Use NumPy, pandas and PyTables for aggregation. Expression preparation uses pyQTL 0.1.10 and SciPy. Install bgzip and tabix for BED output, and pyarrow for Parquet input or output. The validated Linux package versions are listed in [the runtime record](RUNTIME.json). The original aggregation script reopens a named temporary HDF file; a Linux runtime supports that access pattern. Each run records its inputs, program identity, checksums, exit status and diagnostic logs.

## Warnings and recovery

| Status | Action |
| --- | --- |
| **SKIP3** | Restore the named file or supply a Python environment with the dependencies shown in `WARNINGS.md`. Native Java operations can run without that Python environment. Retry in a new output directory. |
| **FAIL2** | Check feature and sample identifiers, file type and chromosome names, plus the sample-to-participant mapping. Inspect `python-stderr.log` on original runs. Correct the input or option and select a fresh output directory. |
| **Completed with warnings** | Missing first-sample annotations, an empty result, or undefined normalization may reflect the data. Check sample filenames, annotation versions, positive library sizes, expression thresholds and the selected samples. Preserve and inspect any missing phenotype values. |

The blood study also performed sample QC, covariate adjustment and FastQTL mapping. The cartilage study separately applied downstream filtering and differential-expression models. The numerical comparisons and available inputs for these stages are described in the [paper evidence](PAPERS.md).
