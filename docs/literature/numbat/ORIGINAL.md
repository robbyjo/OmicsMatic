# Running the original Numbat model

`numbat original` runs the MIT-licensed Numbat 1.4.2 R package on human single-cell RNA measurements. It combines expression changes and phased allele counts, infers copy-number segments, assigns cells to clones and builds a phylogeny. P117 reports “Numbat (2.6)”. Its released notebook reads a previously fitted R object. The original package's public release history does not identify that version, so 1.4.2 is an independently verified implementation of the documented workflow. [Tagged Numbat source](https://github.com/kharchenkolab/numbat/tree/fcb2bbcba74ce96e0c8a0ab7efc24996846ee700) · [Original method](https://doi.org/10.1038/s41587-022-01468-y)

```sh
java -jar omicsmatic.jar numbat original \
  --counts counts.rds --reference normal-expression.rds --alleles phased.tsv.gz \
  --genome hg38 --max-iter 2 --cores 1 --nni-cores 1 --seed 117 --plot true \
  --rscript /path/to/numbat-1.4.2/bin/Rscript --out tumor-fit
```

**Supply three inputs for one individual.** Prepare aligned allele counts and phase upstream. Both matrices accept RDS, TSV or compressed TSV. Matrix rows must use unique gene identifiers compatible with Numbat's human gene annotation.

| Input | Contents |
| --- | --- |
| `--counts` | Gene-by-cell raw integer UMI counts. R matrices may be dense or sparse. For a TSV, use a gene identifier in the first column and one named column per cell. |
| `--reference` | Gene-by-cell-type matrix of normalized expression magnitudes from diploid reference cell populations. Numbat's `ref_hca` is an example. Use `aggregate_counts()` to prepare a reference from raw counts. |
| `--alleles` | A TSV, compressed TSV or RDS data frame with `cell, snp_id, CHROM, POS, cM, REF, ALT, AD, DP, GT`. Use one-based SNP positions and the same assembly as the count annotation. AD is the alternate depth and DP is the total depth. Heterozygous phased GTs are `0|1` and `1|0`. Plain cell barcodes and any sample suffix must agree with the counts. |

Choose `--genome hg19` or `hg38`. The original defaults include two iterations, a minimum of 50 cells per group for HMM fitting, minimum pseudobulk LLR of 5, maximum single-cell entropy of 0.5, transition probability of 0.00001 and beta-binomial allele dispersion parameter `gamma` of 20. They are available as `--max-iter`, `--min-cells`, `--min-llr`, `--max-entropy`, `--transition-prob` and `--gamma`. `--cores` controls general analyses and `--nni-cores` controls tree search. This adapter records an explicit random seed (default 0). It also accepts `--plot`, `--check-convergence`, `--r-library` and `--timeout-seconds`. The timer defaults to 86,400 seconds. [Upstream parameter documentation](https://github.com/kharchenkolab/numbat/blob/fcb2bbcba74ce96e0c8a0ab7efc24996846ee700/man/run_numbat.Rd)

### What the output means

Read `fit-status.tsv` first. A `complete` fit has original per-cell clone assignments, segment calls, joint and modality-specific posteriors, a phylogeny, and a final pseudobulk profile. The summary records the last completed clone iteration. For example, at iteration 2 those outputs include `original/clone_post_2.tsv`, `original/segs_consensus_2.tsv`, `original/joint_post_2.tsv`, `original/tree_final_2.rds`, and `original/bulk_clones_final.tsv.gz`. Requested original figures are under `original/` alongside the numerical results. `runtime-versions.tsv` identifies the loaded R dependencies.

**A successful process exit can accompany `no_final_fit`.** Numbat can return a message when filtering removes all CNVs or all clones. Check `WARNINGS.md` for the stopping rule. Earlier products remain available for inspection under `original/`. Report the stopping result and evaluate whether a prespecified sensitivity with different thresholds is appropriate. The final cell and segment counts in the summary are zero for this outcome.

Exit 3 identifies an unavailable executable, package, library or input. Install or restore the indicated requirement and rerun in a fresh output directory. Exit 2 identifies an invalid or failed analysis. Check `WARNINGS.md`, `caller.log`, and, when available, `failed-upstream.log`. Common corrections include selecting the matching assembly, restoring raw integer counts, matching cell barcodes and supplying usable heterozygous observations with genetic-map positions. Keep the logs and the per-cell tables in the appropriate private research workspace.

### Original human data and numerical verification

The authors originally published the entire ATC2 anaplastic thyroid tumor count matrix (33,538 genes, 173 cells) and 600,845 allele observations in their source history. Applying their phased heterozygote selection yielded 130,115 observations from 54,899 SNPs. The modern package expects genetic map positions, so the validation used the historical GRCh38 map and the current original inclusive-interval convention. All 10,595 overlapping observations from the independently distributed chromosome 5 example agreed in alternate depth, total depth, phase and map position. Fifty whole-genome observations had missing cM and the original software handled them. [Historical data commit](https://github.com/kharchenkolab/numbat/tree/e666e2db90f3f9b9b977e2ba12c029cb9353b9d2/data) · [Tagged original preprocessing](https://github.com/kharchenkolab/numbat/blob/fcb2bbcba74ce96e0c8a0ab7efc24996846ee700/R/genotyping.R)

In the whole-genome original run, two iterations yielded five clones, 31 final consensus intervals and 3,979 cell–segment posteriors. Numbat classified 124 cells as tumor and 49 as normal. These are model assignments from a public example. P117's previously fitted case and biological conclusions have separate provenance.

The four-worker packaged run and the single-worker original run each used one worker for tree optimization. All 20 result tables and eight PNG figures matched byte-for-byte. The four attributed graphs and 14 other serialized R objects also agreed. All 143 members of the private scientific archive were read back and checked, including the inputs and the independent first-iteration analysis. [Whole-genome comparison](ORIGINAL-COMPARISON.json) · [Scientific archive verification](ORIGINAL-RETENTION.json)

The chromosome 5 package example includes 30,572 uncalled or homozygous observations. The adapter reports them and preserves the supplied table. Original `get_allele_bulk` selects heterozygous observations for its allele model. The two inferred clone groups contained 88 cells called tumor and 85 called normal. The reported segments included one LOH and one neutral interval. The deliberately high threshold returned the original no-CNV message.

**Check for baseline fallback warnings.** In both the RDS and TSV runs, Numbat twice used all segments as its baseline because it found no balanced segments. The adapter reports the count and directs the user to the original log. It also surfaces upstream notices about coverage, failed calculations or high SNP contamination without copying individual identifiers into the warning summary. The published JAR reran the RDS, TSV and no-final-fit cases. [Logger qualification](ORIGINAL-PUBLICATION.json) · [Published artifact and numerical controls](ORIGINAL-NUMERICAL-RELEASE.json)

**Raw posterior sums can fall outside the unit interval by floating-point roundoff.** Forty original clone probabilities exceeded 1 in the final ATC2 fit, with a maximum excess of `1.79e-12`. All 3,979 cell–segment posteriors were within the interval. An earlier adapter rejected the whole fit because three clone sums exceeded its `1e-12` guard. The released adapter reports excursions up to R's standard `sqrt(.Machine$double.eps)` comparison scale (about `1.49e-8`) and retains the input values in the original tables. Larger errors, infinity and wholly missing posterior columns yield a failed analysis. Review `WARNINGS.md` before imposing a strict probability cutoff. [Diagnostic controls](ORIGINAL-QUALIFIED-DIAGNOSTICS.json)

The authentic runtime is R 4.4.3 with Numbat 1.4.2. Eleven tagged R source files match the corresponding CRAN package files byte-for-byte. The 233-package Linux dependency lock, original sources, compiled package and historical GRCh38 map have generation-specific restore commands and content hashes. Restore the explicit lock, then run `micromamba create -p /path/to/numbat-1.4.2 --file linux-64.explicit`. Supply that prefix's `bin/Rscript` to the packaged command. [Runtime and source verification](ORIGINAL-RUNTIME.json) · [Reference restoration](ORIGINAL-REFERENCES.json)
