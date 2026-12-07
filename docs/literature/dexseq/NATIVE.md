# DEXSeq count preparation and transcript-usage statistics

These Java commands implement DEXSeq 1.58.0 count construction, size-factor normalization and the package’s default exact gene-level q values. They also implement the transcript-fraction calculations and strict effect-size screen used in P201. To fit the negative-binomial differential-usage models to replicate counts, use `dexseq original`. [Original package and vignette](https://bioconductor.org/packages/DEXSeq) · [Model-fitting commands](ADAPTER.md) · [P201](https://doi.org/10.1016/j.ajhg.2024.09.004)

## Prepare counts from bins or transcripts

```sh
java -jar omicsmatic.jar dexseq prepare-counts \
  --count-files sample-files.tsv --flattened-gff exonic-bins.gff \
  --normalize true --out prepared
```

The manifest is a tab-delimited table with `sample_id` and `path`. Relative paths resolve from the manifest directory. Each count file contains a bin identifier and count. DEXSeq requires the same bin order across libraries. The reader discards HTSeq rows beginning with an underscore and maps a bin such as `gene:001` to group `gene`, feature `E001`. An optional flattened GFF supplies 1-based inclusive exon-bin coordinates and transcript membership. Supply the same annotation used to generate the counts.

For an existing count matrix, use `--counts counts.tsv` in place of `--count-files`. Header fields are `gene_id`, `feature_id`, then one column per sample. Input TSVs can be gzip-compressed using a `.gz` filename. The default requires nonnegative integer counts. The P201 workflow first rounded Salmon estimated counts using R’s ties-to-even rule; use `--round-counts true` for that operation.

- `counts.tsv` contains the counts of each focal feature. `other-counts.tsv` sums its other features within the same gene and sample. A single-feature gene has zero other-feature counts. Supply `--alternative-counts TSV` if an analysis defines the comparison counts independently. Its feature and sample order must match the primary matrix.
- `feature-summary.tsv` records original and cleaned IDs, mean focal count and sample variance. DEXSeq removes literal spaces and colons from identifiers. A resulting collision produces a diagnostic identifying the conflicting IDs.
- With `--normalize true`, `size-factors.tsv` and `normalized-counts.tsv` use DEXSeq’s median-ratio size factors fitted on the focal counts, as in the R method. If each feature has a zero somewhere, the default ratio estimator cannot fit these factors. Examine the data and the diagnostic before deciding how to normalize an analysis. [Count constructor](https://github.com/bioc/DEXSeq/blob/847ca9b8fec10d109175501051311f6cca1453d7/R/classes.R) · [Size-factor method](https://github.com/bioc/DEXSeq/blob/847ca9b8fec10d109175501051311f6cca1453d7/R/methods.R)

## Recover exact gene-level q values

```sh
java -jar omicsmatic.jar dexseq per-gene-qvalue \
  --results fitted/results.tsv --out gene-test
```

Supply the complete fitted table with `groupID`, `featureID`, `pvalue` and `padj`. The parser also accepts `gene_id` and `feature_id`. Rows with missing `padj` are excluded. `--p-column NAME` selects a different input P-value field; `padj` still determines which rows enter the calculation.

For each gene, let *m* be its number of retained features and let *t* be its smallest feature P value. At each observed *t*, the numerator sums *1 − (1 − t)ᵐ* across all tested genes. The denominator counts genes whose observed minimum is at most *t*, including ties. The ratio capped at one is the gene’s reported q value. `gene-qvalues.tsv` gives the minimum, tested-feature count and q value; `thresholds.tsv` exposes both sides of each ratio. DEXSeq 1.58.0’s exact routine cannot produce a table with fewer than two distinct gene minima. [Original gene-level calculation](https://github.com/bioc/DEXSeq/blob/847ca9b8fec10d109175501051311f6cca1453d7/R/perGeneQValue.R)

## Measure transcript usage

```sh
java -jar omicsmatic.jar dexseq usage --abundance abundance.tsv \
  --samples samples.tsv --reference first --test second --out usage
```

The abundance matrix uses the same feature layout as counts. Supply nonnegative expression on a linear scale such as TPM. In the paper-specific analysis, supply corrected abundances when adjustment for covariates is required. The upstream adapter supports the published robust correction. The metadata columns are `sample_id` and `condition`. Sample identities are matched by name. The command retains all samples for the overall mean.

For each sample, divide a transcript’s abundance by its gene’s total. The source fraction helper rounds to four decimal places, then P201’s IST_DEX rounds to three before averaging each condition. Inputs supplied with `--fractions` instead retain their original precision. A zero gene total produces a missing fraction. `usage.tsv` gives the number of valid samples in each group, both means, their signed difference (test minus reference), and the overall mean. The constituent values are in `fractions.tsv`. [P201 source helper](https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/blob/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/ISA/IsoformSwitchingAnalysis.R)

## Review published switch estimates

```sh
java -jar omicsmatic.jar dexseq switches --results published.tsv \
  --alpha 0.05 --min-dif 0.1 --out switch-review
```

Supply `gene_id`, `feature_id`, `condition_1`, `condition_2`, `IF1`, `IF2`, and `isoform_switch_q_value` or `padj`. P201 Table S9’s published column names are also accepted. If `dIF` is supplied, screening uses that value and reports the difference of the printed means separately. The screen requires both *q* below alpha and absolute dIF above the cutoff. Missing inputs give a missing decision. Each row carries the minimum supplied q for its gene and contrast. This minimum depends on which isoforms the input contains. Provide stable gene identifiers when symbols are unavailable. [Published estimate comparison and rounding limits](PAPERS.md)

**If an analysis is skipped or fails**, read `WARNINGS.md` and the terminal message. Exit 3 names a missing file or runtime. Exit 2 identifies an invalid input or model. Restore or correct the named item and rerun with a new output directory. A completed analysis may also report source-defined missing values and threshold ties. [Numerical comparison](NATIVE-COMPARISON.json)
