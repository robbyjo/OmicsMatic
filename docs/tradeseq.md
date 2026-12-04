# tradeSeq expression trajectories

OmicsMatic fits gene-level negative binomial generalized additive models with the original tradeSeq package. It tests expression along supplied Slingshot lineages, anatomical axes or incoming COMMOT pathway scores. The reproductive-tract atlas notebooks specify their filters and knot counts. The facial-development study used a modified COMMOT helper that names tradeSeq 1.0.1 and R 3.6.3 as its tested environment. [Reproductive-tract paper](https://doi.org/10.1038/s41586-025-09875-2) · [Facial-development paper](https://doi.org/10.1038/s41588-026-02748-y) · [Original tradeSeq methods](https://statomics.github.io/tradeSeq/articles/tradeSeq.html)

## Run from counts

Supply a genes-by-cells Matrix Market file plus one gene and barcode per line in matrix order. The two trajectory TSVs begin with `cell` and contain one column per lineage in the same order. The command aligns rows to barcodes by name. For Slingshot, export finite times using `slingPseudotime(..., na=FALSE)` and the original `slingCurveWeights(...)`. For a spatial axis or COMMOT receiver, supply the measured or imputed coordinate or receiver score and a matching column of ones.

```sh
java -jar omicsmatic.jar tradeseq --profile emergence \
  --matrix counts.mtx --features genes.txt --barcodes cells.txt \
  --pseudotime times.tsv --weights weights.tsv \
  --rscript "$HOME/.local/opt/omicsmatic/tradeseq/1.16.0/bin/Rscript" --out emergence-run
```

Use the gene set selected for the fit. The atlas authors used scran biological-variance selection. The facial helper used Scanpy variable genes and received a COMMOT pathway score for every spot. The input count matrix determines the normalization factors. Record how you selected its genes and cells. The default seed is 7. `--seed` changes it, and `--timeout-minutes` changes the default eight-hour limit per R stage.

| Profile | Knots | Association and selection |
| --- | ---: | --- |
| `trajectory` | 6 | Global and lineage-specific tests. Lists all genes with finite global statistics. |
| `emergence` | 8 | Three lineages in male mesenchymal, epithelial, female mesenchymal order. Requires global P < 0.001 and Wald > 100. In each target lineage, requires Wald ≥ 150 and P < 0.0001. Both other Wald statistics must be < 150 for the epithelial lineage or < 300 for each mesenchymal lineage. A gene can occur in two lists. |
| `mullerian-axis` | 10 | Global P < 0.001 and Wald > 500, followed by 100-point predictions. |
| `wolffian-axis` | 6 | Global P < 0.001 and meanLogFC > 0.5, followed by 100-point predictions. |
| `fallopian-axis`, `epididymal-axis` | 5 | Global P < 0.001, meanLogFC > 0.5 and Wald > 80, followed by 100-point predictions. The fallopian notebook orders by descending Wald. The epididymal notebook retains input order. |
| `commot-receiver` | 6 | Lineage-specific tests in tradeSeq 1.0.1. The historical helper selects P ≤ 0.05 and orders by descending Wald. Uses original scaled expression smoothers for eligible genes. |

The results directory contains all association statistics, the selected genes, runtime versions and convergence status when supplied by the package. Spatial axis runs produce fitted values. Receiver runs retain the original association results and the modified helper's numeric handling in separate tables. The helper resets literal NaN Wald statistics and degrees of freedom to zero and literal NaN P values to one before selecting genes. When three or more genes pass, it uses up to 50 prediction points. The receiver direction table follows the authors’ case-sensitive prefix exclusions (`MT`, `RPL`, `HB`, `RPS`) and compares the last and first scaled values. A tie falls into their positive group. Check the missing-endpoint flag before interpretation. Across-sample top-gene ranking and CellChat receptor/cofactor exclusions happen downstream. [Pinned paper source files](literature/tradeseq-studies/paper-sources.json)

## Run selection on an existing association table

```sh
java -jar omicsmatic.jar tradeseq --profile wolffian-axis \
  --statistics associations.tsv --out selected-axis
```

This Java operation accepts a gene column named `gene` and the original numeric column names such as `waldStat`, `pvalue`, `meanLogFC` and `waldStat_1`. For receiver selection use the helper's `receiver-statistics.tsv`. The selection file records each gene, its assigned list and the Wald statistic. Input statistics stay available even when no genes qualify.

## Warnings and required actions

- **The deposit and notebook disagree.** For the epididymal axis, 2,672 genes satisfy the P threshold in both sources. The released supplementary table yields 777 after the meanLogFC filter and 338 after the Wald filter. The saved notebook reports 1,266 and 485. The primary three-lineage table also fails to recover the exact two separately deposited gene lists. Use the specific table or archived fitted object appropriate to the result you cite.
- **Review unavailable tests and convergence.** The original package returns missing entries for some genes. Inspect `associations.tsv`, `convergence.tsv` when available and `R.log`. The historical COMMOT method omits smoothing with at most two eligible genes. Use its association statistics in that case.
- **Exit 3 means the required runtime is unavailable.** Restore the matching Linux environment and supply its Rscript and, for 1.0.1, its extra library. **Exit 2 means input validation or model execution failed.** Read `WARNINGS.md` and `R.log`, correct the problem, and retry in a new output directory.
- The atlas did not report its installed tradeSeq version. The tested modern edition is 1.16.0. The adapter runs serial fits with a recorded seed. The input axes, Slingshot fits, variable-gene sets and original R session influence the results.

## Installation and verification

On the authorized Linux host, the two tested prefixes are under `$HOME/.local/opt/omicsmatic/tradeseq`. To restore them elsewhere, use micromamba with the explicit Linux package manifests. The 1.0.1 environment starts from the dependency-compatible 1.0.0 build, and the original 1.0.1 sources are installed separately. [Modern package manifest](../tools/literature/tradeseq/1.16.0-linux-64.lock) · [Historical package manifest](../tools/literature/tradeseq/1.0.1-linux-64.lock)

```sh
base="$HOME/.local/opt/omicsmatic/tradeseq"
micromamba create -y -p "$base/1.16.0" -f tools/literature/tradeseq/1.16.0-linux-64.lock
micromamba create -y -p "$base/1.0.1" -f tools/literature/tradeseq/1.0.1-linux-64.lock
curl -fLsS https://codeload.github.com/bioc/tradeSeq/tar.gz/eb046aad682c1708221dccd49f1bf8314f8ecec4 -o tradeSeq-1.0.1.tar.gz
echo '429e6d73279a324d009ba3174c74a57ce0bc684a517a0a10afa86718aaadb123  tradeSeq-1.0.1.tar.gz' | sha256sum -c -
mkdir -p "$base/1.0.1/patched-library"
"$base/1.0.1/bin/R" CMD INSTALL -l "$base/1.0.1/patched-library" tradeSeq-1.0.1.tar.gz
```

For a receiver fit add `--rscript "$base/1.0.1/bin/Rscript" --r-library "$base/1.0.1/patched-library"`. The release contains the original code unchanged.

The qualification compares all returned statistics and missing values in three independent package runs, including a 671-spot mouse-brain PSAP example. It checks 3,600 axis predictions and 5,800 receiver smoother values. Ten published human study sheets contributed 55,049 rows for independent Java selection checks. These sheets contain overlapping analyses. [Qualification results](literature/tradeseq-studies/QUALIFICATION.json) · [Public references and restoration](literature/tradeseq-studies/REFERENCE-GCS.json) · [Study source roles](literature/tradeseq-studies/SOURCE-ROLES.json)

To replay the comparisons, restore `qualification-inputs.tar.gz` from the generation and SHA-256 in the reference record. Verify its digest, then extract it in a new directory. Place the executable JAR in the extracted directory as `omicsmatic-0.4.1.jar`. Set `TRADESEQ_MODERN` and `TRADESEQ_LEGACY` to the installed prefixes and invoke the qualification script with Bash. It runs both original editions, the standalone Java filters, the small-gene case and the failure checks. Reference fits are computed when no independent fit directory exists. [Qualification driver](../tools/literature/tradeseq/qualify.sh) · [Data preparation and comparisons](../tools/literature/tradeseq)

```sh
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/tradeseq/c6eee6bbc05f976e/qualification-inputs.tar.gz#1796373754879833' qualification-inputs.tar.gz
echo 'c6eee6bbc05f976ea9b177c67fed48ab00edfe84f22d01a9ed70e7b6f1cb6229  qualification-inputs.tar.gz' | sha256sum -c -
mkdir tradeseq-comparison
tar -xzf qualification-inputs.tar.gz -C tradeseq-comparison
```
