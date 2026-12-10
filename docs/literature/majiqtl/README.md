# MAJIQTL splicing-QTL analysis

MAJIQTL estimates variant effects on splice junctions and tests genes across correlated SNP–junction pairs. P190 used it on five GTEx tissues. OmicsMatic provides the original Python association and sGene programs, native Java weighted testing on matched null statistics, across-gene FDR and an effect-threshold calculation. [P190](https://pmc.ncbi.nlm.nih.gov/articles/PMC12626415/) · [Authors’ source](https://bitbucket.org/majiqtl/majiqtl/src/624e75ac6f8a7796b4891bca5e79ae95709314c0/) · [Study results](PAPERS.md)

## Run the original association and sGene programs

Use an indexed VCF and matching indexed splicing BED files. For weighted discovery, first fit the original PSI model. Supply the same (normalized) PSI input, window and shard count to the original sGene program. For beta-binomial effects, supply junction read counts and total LSV counts in matching BED files. Use your own authorized source installation and compatible interpreter. [Runtime setup, tested versions and source hashes](ORIGINAL.md)

```sh
omicsmatic majiqtl associate-original --mode psi --vcf dosage.vcf.gz --bed normalized.bed.gz \
  --window 100000 --threads 1 --source-dir "$MAJIQTL_SOURCE" --python "$MAJIQTL_PYTHON" --out psi
omicsmatic majiqtl sgene-original --association-dir psi --vcf dosage.vcf.gz --bed normalized.bed.gz \
  --window 100000 --threads 1 --source-dir "$MAJIQTL_SOURCE" --python "$MAJIQTL_PYTHON" --out sgenes
omicsmatic majiqtl associate-original --mode count --vcf dosage.vcf.gz --bed junction-counts.bed.gz \
  --total-bed lsv-totals.bed.gz --source-dir "$MAJIQTL_SOURCE" --python "$MAJIQTL_PYTHON" --out counts
```

## Test for an effect larger than a specified size

```sh
omicsmatic majiqtl effect-threshold --format count --input counts/associations.tsv \
  --threshold 0.5 --out threshold
```

Enter the threshold on the fitted coefficient scale (log odds for the beta-binomial model). For existing estimates, use `--format table` with a tab-separated header `junction variant beta se`. Each source row is retained. Unsuccessful original fits, missing estimates and unusable standard errors have an explicit status and missing test values.

**The printed AJHG composite-test equation always returns at least one.** The paper also says that a zero threshold recovers the ordinary Wald test. These statements disagree. `effects.tsv` reports the zero-null normal Wald P value, the historical Love et al. two-sided thresholded Wald P value (`love2014_p`), and the literal AJHG expression as a diagnostic. Only the first two are usable probabilities for significance testing. The original count program supplies its own zero-null Wald result; the authors’ positive-threshold implementation was unavailable in the pinned release. [AJHG Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12626415/) · [Historical DESeq2 implementation](https://github.com/bioc/DESeq2/blob/RELEASE_3_18/R/results.R)

## Calculate gene-level FDR

```sh
omicsmatic majiqtl sgene-fdr --input sgenes/genes.tsv --fdr 0.05 --out discovery
```

With multiple workers, pool **all** gene shards intended for the same testing family before adjustment. The original adapter combines its workers in genes.tsv. The FDR command also reads original headerless, whitespace-delimited 24-column files, including gzip. It adjusts each of the sixteen gene P-value columns separately with Benjamini–Hochberg. The first column is the unweighted comparator. The following fifteen are weighted-test results, starting at λ = 0. All equally optimal weighted settings appear in `summary.tsv`. The threshold uses BH q ≤ the requested FDR. A missing P value retains an NA result and reduces the tested denominator for that column.

**Repeated gene IDs require a decision.** For gene-level FDR, supply one prespecified row per gene. To examine the authors’ deposited chromosome 22 file as released, add `--duplicate-genes rows`. This tests every row and reports both significant rows and distinct significant gene labels. The deposited file has 385 rows and 353 distinct gene IDs.

## Use native weighted testing

```sh
omicsmatic majiqtl weighted-test --tests observed.tsv --null matched-draws.tsv --out weighted
omicsmatic majiqtl sgene-fdr --format weighted-test --input weighted/genes.tsv --out weighted-fdr
```

The native calibration accepts the observed SNP–junction statistics, matched null draws and Gaussian-process predictions. The FDR command retains the supplied lambda values. Missing gene/lambda combinations remain NA. [Input schema, boundary behavior and numerical comparisons](NATIVE.md)

On six public BLUEPRINT genes, all 90 native gene/lambda results and their BH adjustments agreed with the original conditional calculation followed by R. The comparison used fixed null correlations and the original GP on a single positional anchor. The chromosome 22 FDR and original beta-binomial comparisons are recorded separately. [Six-gene adjusted values](BLUEPRINT-CONDITIONAL-FDR.tsv) · [Numerical qualification](DOWNSTREAM-QUALIFICATION.json)

**If a command skips or fails**, read its `WARNINGS.md` and, for the original commands, `original.log`. Exit 3 identifies an unavailable prerequisite such as a private runtime or input. Restore the named prerequisite and select its path. Exit 2 identifies an invalid option, an incompatible input, or an execution error. Check the reported row, file and interpreter, then retry with a new output directory.
