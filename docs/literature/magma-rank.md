# Rank MAGMA results for scDRS

`magma-tools rank` converts a MAGMA gene result or a matrix of gene statistics into weighted scDRS gene sets. The Java command requires no MAGMA or Python installation. Use it after gene association and before scoring cells. It preserves a ledger of every input gene for every requested trait.

**Check the input analysis first.** A gene interval exclusion cannot undo the influence of GWAS variants used in a gene statistic. Confirm the reference build, variant exclusions, MAGMA windows, gene identifiers and scoring policy before interpreting a set.

## Prepare a gene set

With a MAGMA `.genes.out` table, specify a single trait. The following example preserves signed Z statistics and translates the original identifiers using a supplied one-to-one mapping.

```sh
java -jar omicsmatic.jar magma-tools rank --format magma --input results.genes.out --trait CRC --weights raw --sizes 1000 --mapping symbols.tsv --expressed expressed.tsv --out crc-ranking
```

To compare five maximum sizes after excluding a region, provide a build and use the chromosome spelling in the input.

```sh
java -jar omicsmatic.jar magma-tools rank --format magma --input ms.genes.out --trait MS --weights scdrs --sizes 500,750,1000,1250,1500 --build GRCh38 --exclude-region 6:25000000-34000000 --out ms-ranking
```

For a matrix, choose individual columns with a one-column `TRAIT` file or omit it for all traits. Each trait has its own missing rows and multiple-testing family.

```sh
java -jar omicsmatic.jar magma-tools rank --format zscore --input gene-z.tsv.gz --traits chosen.tsv --weights scdrs --out trait-ranking
java -jar omicsmatic.jar magma-tools rank --format pvalue --input p.tsv --fdr 0.05 --minimum 100 --sizes 1000 --out bh-ranking
```

### Input rules

| Option | Contract |
|---|---|
| `--input` | Plain or gzipped. For `magma`, supply whitespace-separated `GENE CHR START STOP ZSTAT` with any extra columns. For `zscore` or `pvalue`, supply a tab-separated matrix starting with `GENE` and one or more trait names. Use `--header implicit` only when the header contains just trait names and has one fewer field than the data rows. |
| `--mapping` | Tab-separated `GENE SYMBOL`. Identity if omitted. Repeated input IDs or conflicting eligible output symbols fail. Unmapped genes fail unless you explicitly request `--unmapped drop`. No implicit version stripping, orthology or alias inference. |
| `--exclude-region` | One interval, one-based, both ends included, applied to the supplied spans before ranking. The build is a declaration. No assembly conversion or chromosome aliasing occurs. Matrix input also requires `--positions` with `GENE CHR START STOP` for every original identifier. MAGMA coordinates can include expanded windows. |
| `--expressed` | One `GENE` column in the output namespace. Intersection follows selection. A missing member leaves a smaller set. The command never refills from lower-ranked genes. |
| `--sizes` | Distinct positive integer maxima, comma-separated. Default 1,000. |
| `--ties` | Default `input` preserves input order at equal scores. `gene` sorts tied output IDs lexically. `error` stops if any cutoff splits a tied group. Source sorting algorithms may order identical values differently. |

For each selected matrix column, empty statistics, `NA`, `NaN` and `.` are treated as missing. Infinite values and out-of-range probabilities fail. Supply one-sided gene P values. Sort descending by the original Z or ascending by P. Sorting on the supplied statistic avoids losing distinctions in extreme tails. The optional `--fdr` uses Benjamini–Hochberg step-up. Alternatively `--fwer` uses Bonferroni. Thresholds use the full eligible trait family before truncation. With a threshold, the minimum defaults to 100, bounded by the requested maximum and available genes. Review `discoveries` separately from `selected`.

The default `--weights scdrs` follows the [scDRS 1.0.2 munging function](https://github.com/martinjzhang/scDRS/blob/7f8f8d5754e1e3057916cd3fbe720b96f90c1c1b/bin/scdrs). Compute one-sided P from Z when needed, floor P at 10⁻¹⁰⁰, transform back to upper-tail Z, cap at 10 and write five significant digits. A selected probability of one yields a nonfinite transformed weight and fails. Select `raw` to preserve supplied Z scores or `uniform` for unit weights. These are input gene weights. Expression-dependent weighting is a later scDRS option.

### Use the results

- `top-N.gs` is a two-column [scDRS gene set](https://github.com/martinjzhang/scDRS/blob/master/docs/file_format.rst) with `TRAIT` and comma-separated `gene:weight` entries in `GENESET`. Pass the file to the [existing scoring workflow](SCDRS_INTEGRATION.md) as `inputs.gene_sets`. If you provided an expression list, `top-N.expressed.gs` contains the retained subset.
- `summary.tsv` gives per-trait counts, split ties and cutoff statistics for each size. `ranking.tsv` preserves original IDs and scores, mapped symbols, one-sided probabilities, ranks, expression membership and dispositions. Missing or excluded rows have no rank.
- **Check stderr and WARNINGS.md.** With exit 0, review short lists, tied cutoffs, missing rows and empty intersections. A trait without scores or an intersection without genes has no corresponding gene-set entry. Exit 3 means restore the missing file. Exit 2 means correct invalid data or settings. Retry in a fresh directory. If the original scoring runtime is unavailable or installation is forbidden, retain the sets and skip cell scoring.

## Study-specific decisions

| Study | What to supply |
|---|---|
| [P024, brain disorders](https://doi.org/10.1038/s41586-025-09573-z) | Rank 1,000 genes by Z. The AD analysis excluded the APOE locus in the GWAS. MAGMA used 35 kb upstream and 10 kb downstream. The [authors' code](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/8_genetics/scDRS_psychAD.py#L50-L79) intersects the prepared set with expression genes and uses 200 matched controls. |
| [P123, multiple sclerosis](https://doi.org/10.1038/s41588-026-02741-5) | Use the matching cross-population results and exclude the chromosome 6 MHC region from 25 to 34 Mb. The primary size is 1,000. The five sizes above cover the reported sensitivity analysis. The example's build and closed-overlap convention must be checked against your input. |
| [P169, colorectal cancer](https://doi.org/10.1038/s41588-024-01900-w) | Rank 1,000 genes from MAGMA 1.10 for use with scDRS 1.0.1. Keep Tabula Sapiens and Gut Cell Atlas expression inputs separate. The scoring step requires its own control sets and preprocessing. |

The articles do not fully specify tie handling or identifier reconciliation. The two weight policies illustrate explicit choices. The validation below checks gene preparation. It does not reproduce the papers' cell-level results.

## Independent checks

[Results, including all differing genes](magma-rank/RESULTS.json) distinguish these checks.

- The [authors' independent scDRS data release](https://doi.org/10.6084/m9.figshare.19312583) provides 74 matched traits and 19,427 gene rows. Stable input order reproduces membership for 68 complete sets and 73,878 of 74,000 entries. The 122 substitutions in six traits all have identical cutoff scores. Ten cutoffs split ties. All strictly higher genes are retained and all reference weights follow the capped five-digit rule. Twenty selected weights were capped. The verifier compares the membership of each trait independently of ordering within ties.
- The separate P024 trajectory table contains APOE and 18,870 other gene IDs. Its top 1,000 test the P-value workflow. The authors' specific APOE-excluded scDRS input was unavailable.
- Controlled region exclusions, expression intersections, FDR, FWER and five panel sizes are compared with statistical functions from both official distributions. Four frozen MAGMA outputs supply 201 genes each for exact raw-Z checks.

Run `tools/literature/magma_rank/verify.py --help` with Python 3.11, NumPy 1.24.4, pandas 2.0.3, SciPy 1.10.1 and statsmodels 0.14.1. Place the following files in a separate input folder. The verifier checks their digests before loading the reviewed functions. It uses a blank banner instead of the upstream CLI header.

| File | Source |
|---|---|
| `gene_annotation.zip`, `gs_file.zip` | [Figshare gene statistics](https://ndownloader.figshare.com/files/34300892) and [matched sets](https://ndownloader.figshare.com/files/34300898) |
| `gwas_data.zip` | [P024 trajectory archive](https://media.githubusercontent.com/media/DiseaseNeuroGenomics/PsychADxD/168c2435f9ed026b2fd38ad34681bca41853d884/7_trajectory/processed_data/gwas_data.zip) |
| `scdrs-1.0.1.whl`, `scdrs-1.0.2.whl` | PyPI wheels for [1.0.1](https://pypi.org/project/scdrs/1.0.1/#files) and [1.0.2](https://pypi.org/project/scdrs/1.0.2/#files), renamed as shown |

```sh
python tools/literature/magma_rank/verify.py --jar omicsmatic.jar --inputs inputs --out new-check
```

For optional original MAGMA runs, [the official distribution](https://github.com/cadeleeuw/MAGMA/tree/dbaa4ff9e17853a1a82131666e5a1549b28a9baf) now hosts the same Windows 1.10 archive as the project's earlier download. The private installer checks the unchanged archive and member hashes. No MAGMA binary or source is included.
