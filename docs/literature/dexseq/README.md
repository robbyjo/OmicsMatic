# Differential exon and transcript usage with DEXSeq

Use DEXSeq to test whether an exon or transcript changes its share of a gene’s expression between conditions. The original Bioconductor adapter fits the negative-binomial count model across biological replicates. Native Java commands prepare feature counts, calculate the default gene-level q values and summarize isoform fractions. [Original model and vignette](https://bioconductor.org/packages/DEXSeq) · [Local build and tests](BUILD.json)

| Input | Command | Result |
| --- | --- | --- |
| Counts, sample conditions and optional covariates | `dexseq original` | Original DEXSeq feature tests, fitted R objects, size factors and gene-level q values |
| HTSeq exon-bin files or a count matrix | `dexseq prepare-counts` | Focal and other-feature counts, means, variances, optional normalized counts and annotated ranges |
| Complete DEXSeq feature results | `dexseq per-gene-qvalue` | The package’s exact gene-level q values |
| Per-sample transcript abundance or isoform fractions | `dexseq usage` | Condition means, signed change in usage and contributing sample counts |
| Published transcript estimates | `dexseq switches` | Row-level decisions at explicit q and absolute-dIF cutoffs |

[Original adapter setup and examples](ADAPTER.md) · [Native input schemas and examples](NATIVE.md)

## What the public study data establish

The Indonesian population study P201 rounded Salmon estimated transcript counts and tested condition-by-feature interactions using DEXSeq. The article’s selected-switch table supplies isoform fractions, signed differences and adjusted P values for 509 contrast–transcript rows. The native command recovers all row-level threshold decisions from the printed values. At the article’s stated strict cutoffs, 506 of 509 printed rows pass. Three reported effects equal 0.100 in absolute value after rounding. With the authors’ Ensembl release, the public analysis reproduced 110, 158 and 66 selected genes in the three comparisons. Fresh participant-level model fits require access to the original cohort counts and covariates. [Study audit](PAPERS.md) · [Published row checks](STUDY-NATIVE.json)

Full count preparation was independently checked on all 70,463 public Pasilla exon bins and seven libraries against the original DEXSeq R functions. A separate human airway check covered all 205,870 measured transcript IDs, mapped by exact versioned identifier to GENCODE v29, across two observed samples from a single donor. Across these data and two direct DEXSeq gene-q tables, Java passed 2,996,888 numerical comparisons and 211,389 annotation field comparisons. The airway calculation checks fraction arithmetic; group-level inference uses biological replicates. [Native validation](NATIVE-COMPARISON.json) · [GENCODE reference recovery](NATIVE-REFERENCE.json)

**If a run cannot proceed**, the terminal and `WARNINGS.md` identify missing files or software (exit 3) or an input or modeling error (exit 2). Supply the named dependency or correct the input and choose a new output directory. Warnings on successful fits identify source-defined missing P values, nonconvergence or other relevant upstream diagnostics. [Original runtime recovery instructions](ADAPTER.md)
