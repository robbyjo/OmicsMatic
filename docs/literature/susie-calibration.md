# Compare observed and shuffled SuSiE credible sets

Use `susie-tools calibrate` to fit individual-level gene and principal-component (PC) phenotypes, summarize membership tables, or check a published 2 × 2 table. Java performs the permutations, membership counts and two-sided Fisher tests. The fitting path uses original susieR 0.12.35.

**Choose the null procedure before comparing results.** The [P234 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087463/) describe permuting genotype rows separately for each phenotype while holding the phenotype fixed. The [Figure S3 notebook](https://github.com/kal26/pcqtls/blob/58ba1a9e3cfdfcd60dd127896622faa65af10dea/workflow/supplemental_figures/figure_s3.ipynb) independently shuffles gene expression, recomputes PCs and uses tensorQTL with covariates. The fitted command follows the article. For existing notebook outputs, declare `shuffled-expression`. That label records the source of the supplied results. It does not run tensorQTL.

## Verify Figure S3 in Java

Save this tab-separated input as `counts.tsv`. The order is original genes, original PCs, shuffled genes, shuffled PCs.

```text
original_eqtl	original_pcqtl	shuffled_eqtl	shuffled_pcqtl
1809	1673	20	18
```

```sh
java -jar omicsmatic.jar susie-tools calibrate --counts counts.tsv --out figure
```

The four [supplemental figure](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087463.1/mmc1.pdf#page=4) counts reproduce the notebook's two-sided Fisher p-value of 1. The sample odds ratio is the cross-product ratio. A zero denominator gives Inf, or NaN for 0/0. A zero margin gives p = 1. This comparison concerns the relative number of sets by phenotype type. It cannot establish a false discovery rate or recover the fraction of phenotypes with a signal.

**The public release gives different totals.** Independently counting [Zenodo 18320563](https://zenodo.org/records/18320563) gives 3,123 original sets across 62,593 membership rows in cultured fibroblasts. Figure S3 gives 3,482. The reason for the 359-set difference remains unresolved. Do not mix the release with the figure's shuffled counts.

| Source | Gene sets | PC sets | Gene phenotypes with sets | PC phenotypes with sets |
|---|---:|---:|---:|---:|
| Figure S3 original | 1,809 | 1,673 | Unknown | Unknown |
| Figure S3 shuffled | 20 | 18 | Unknown | Unknown |
| Combined public membership table | 1,629 | 1,494 | 1,170 | 1,058 |

## Summarize existing memberships

Use a complete `ids.tsv` roster with header `type` and `phenotype_id`, separated by a tab. Include every tested phenotype, even if it has no credible sets. IDs must be unique within each type. The two types must have equal numbers of phenotypes, as in the notebook denominator. P234 used 1,872 per type across 861 gene clusters.

Supply a tab-separated `sets.tsv` beginning with the following columns. Extra columns, such as variant ID and PIP, are permitted.

```text
arm	type	phenotype_id	cs_id
original	eqtl	g1	L1
original	eqtl	g1	L1
original	pcqtl	pc1	L1
shuffled	eqtl	g1	L2
```

```sh
java -jar omicsmatic.jar susie-tools calibrate --phenotypes ids.tsv --sets sets.tsv --null-method shuffled-expression --out summaries
```

Each arm and type counts distinct (phenotype_id, cs_id) pairs. Repeated members of a set count once. `summary.tsv` reports the full denominator, number of phenotypes with a signal, number of sets and fraction of phenotypes with at least one set. `fisher.tsv` compares set counts. For a completed genotype permutation use `--null-method genotype-rows`. For original-only results use `--null-method original-only`, which rejects shuffled rows and omits Fisher's test. **An absent membership counts as no set.** Confirm all intended fits succeeded before summarizing. A missing null experiment must never be encoded as zero discoveries.

## Fit original and shuffled data

Start with prepared, finite individual-level designs and phenotypes. Keep all participant data, row permutations and paths private. Supply matched genotypes for the union of gene windows in each cluster, along with the intended covariate-adjusted phenotypes. For P234 review the 1 Mb flanks, MAF ≥ 0.05 and the original sample and cluster definitions. The command does not apply those filters, residualize inputs, calculate PCs or preselect significant phenotypes.

Use an unquoted UTF-8 tab-separated roster with one row per phenotype. All phenotypes for a cluster use the same design and equal numbers of gene and PC phenotypes. File names are relative to the roster.

```text
type	phenotype_id	cluster_id	design	phenotype
eqtl	g1	A	A.tsv	g1.tsv
eqtl	g2	A	A.tsv	g2.tsv
pcqtl	pc1	A	A.tsv	pc1.tsv
pcqtl	pc2	A	A.tsv	pc2.tsv
```

A design starts with `sample_id` followed by distinct variant IDs. Each row contains a unique sample ID and the numeric columns of the model matrix. A phenotype file has the header `sample_id` and `value` with the very same IDs and order. Neither input accepts missing values. Use plain UTF-8 TSV files. If the worker detects an embedded NUL byte, restore a clean export before rerunning.

Use R 4.6.1 and the [pinned packages](../../src/main/resources/org/jlinalg/omics/susie-workflow/SOURCE-PROFILE.json) for SuSiE-0.12.35-R4.6.1. The project contains the [original source](../../src/main/resources/org/jlinalg/omics/susie-workflow/0.12.35). Install it with `R CMD INSTALL -l PRIVATE_LIB src/main/resources/org/jlinalg/omics/susie-workflow/0.12.35` after preparing its dependencies in the R library search path. Provide absolute library paths in lookup order, separated by semicolons on Windows and colons on Unix. The worker checks all package versions and the original function bodies and formals.

```sh
java -jar omicsmatic.jar susie-tools calibrate --phenotypes roster.tsv --seed 234 --rscript /path/to/Rscript --r-libraries "/private/library:/dependencies" --out calibration
```

* The fit uses a uniform prior, L = 10, coverage 0.95 and minimum absolute correlation 0.5. Both arms receive the same susieR settings.
* A seeded Java Fisher–Yates shuffle assigns a complete genotype row to each fixed phenotype observation. This preserves genotype correlations. The seed and roster order determine the draws. `permutations.tsv` lists one-based source row indices in target order. No historical permutation is assumed.
* Check `inputs.tsv` for sample counts and hashes, `fits.tsv` for convergence iterations and counts, `pip.tsv` for every variant probability, and `sets.tsv` for set memberships. The command also writes the summary and Fisher files. Inspect `runtime.json`, warnings and worker logs before interpretation.

## Warnings and recovery

**Exit 3** means a required input, executable or compatible runtime is unavailable. Restore the specified resource if allowed, or skip fitting. Only the two summary modes can run without R. **Exit 2** means invalid data, failed fitting, nonconvergence or a process error. Check WARNINGS.md and analysis-status.json, correct the cause and use a new output directory. Partial model tables are withheld if any fit fails.

## Reproduce the checks

The [verification results](susie-calibration/RESULTS.json) distinguish public table checks from synthetic fit validation. The public check needs both original archives from Zenodo 18320563. It verifies each archive and table hash before use. The second check builds two synthetic clusters and compares the fitted probabilities, memberships, counts and Fisher results with direct R calls and a seeded rerun.

```sh
python -B tools/literature/susie_calibration/check_public.py --java JAVA --jar JAR --clusters clusters.tar.gz --susie susie.tar.gz --work NEW --out public.json
python -B tools/literature/susie_calibration/compare.py --java JAVA --jar JAR --rscript RSCRIPT --r-libraries LIBRARIES --work OTHER_NEW --out fits.json
```
