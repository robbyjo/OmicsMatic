# RRHO for ranked PTSD and MDD expression signatures

[Hwang et al., Nature, R045](https://www.nature.com/articles/s41586-025-09083-y) compared differential expression in PTSD and major depressive disorder across human brain cell types. The Methods name RRHO 1.46.0. The [authors’ released R script](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/RNA/RRHO.R#L98-L139) calls RRHO2 twice. `rrho compare` implements the forward enrichment grid from the named version and the two directional maps from the script. The analysis runs in Java with no R installation.

## Warnings and required actions

- **SKIP3** means a required input file is missing. Restore the indicated table and rerun with a new output directory.
- **FAIL2** means invalid input, options, an unusable rank grid or a computation error. Check stderr and the run’s `WARNINGS.md` when available. Correct the indicated rows, check the cell type and effect directions, or reduce `--step` for a small table. Retry with a new directory.
- **On success**, check `analysis-status.json`, `WARNINGS.md`, `excluded.tsv` and both FDR columns in `ranks.tsv`. A successful analysis always warns about the version discrepancy. The displayed probabilities have no multiple-testing correction. A quadrant maximum does not establish significance for individual genes.

## Compare one cell type

```sh
java -jar omicsmatic-0.4.1.jar rrho compare --ptsd PTSD.tsv --mdd MDD.tsv --celltype MG --step 20 --out mg-overlap --no-config --no-log
```

Use complete differential expression summaries with the same contrast orientation and matching gene identifiers. Avoid filtering to significant hits. Each UTF-8 TSV needs the following columns, in any order.

| Column | Meaning |
| --- | --- |
| `Celltype` | Cell label to select, for example `MG` |
| `Genename` | Unique, nonmissing gene identifier within the selected cell type |
| `FDR` | Adjusted probability from 0 through 1 |
| `log2FC` | Finite signed log2 fold change |

For each selected signature separately, replace zeros with its smallest positive FDR **before** intersecting identifiers. If all FDRs are zero, supply measurements with a valid positive floor. Rank shared genes by decreasing `DDE = −log10(effective FDR) × log2FC`. Exact ties retain input order. The sampled ranks are 1, 21, 41 and so on by default. Each signature must have sampled ranks on both sides of the positive versus nonpositive split. With N shared genes, the command writes `ceil(N / step)²` rows. Halving the step approximately quadruples output size.

## Read the results

- `manifest.yaml` records the input hashes, cell type, shared count, step and quadrant boundaries.
- `grid.tsv` keeps one row per rank pair. The two `forward_` columns report RRHO overlap count and raw enrichment. Both packages calculate the upper hypergeometric tail for at least the observed overlap, with **N + 1** items in the source population, first prefix size as successes and second prefix size as draws. Scores are −log10 probabilities.
- The remaining score columns follow [RRHO2 1.0](https://github.com/RRHO2/RRHO2/blob/9d8de398c01a9ae965c53c92c3f416360c6193ef/R/RRHO2_initialize.R). Concordant quadrants use the forward calculation. Discordant quadrants reverse the PTSD order and mirror the grid index. `test_ptsd_size` and `test_overlap` record the actual test. The [fisher calculation](https://github.com/RRHO2/RRHO2/blob/9d8de398c01a9ae965c53c92c3f416360c6193ef/R/numericListOverlap.R) adds one to all four cells and returns log10 odds ratio. Positive values indicate enrichment. The study’s plot legend places a minus sign before this quantity. Here the label follows the computation.
- `maps.svg` shows both RRHO2 maps. Grid coordinates include a blank strip of 5% of the grid width rounded to the nearest integer, ties to even. Larger displays retain the strongest absolute value per pixel up to 900 by 900 pixels per panel. The TSV preserves every numeric value.
- `maxima.tsv` and `genes.tsv` give the first maximum in column-major order per metric and quadrant, and its gene list. In `uu`, `dd`, `ud` and `du`, the first letter describes PTSD and the second MDD. The reported genes intersect the two **inclusive original rank tails** at the peak. This count can differ from the tested prefix overlap. The study exports the hypergeometric lists. The command also exports the odds-ratio lists.

## Reproduce the numerical checks

The verifier uses Python 3.11+, base R and a packaged CLI. It checks SHA-256 digests before using upstream code from [Bioconductor 3.20](https://bioconductor.org/packages/3.20/bioc/src/contrib/RRHO_1.46.0.tar.gz), the pinned RRHO2 commit and the study script. It evaluates the original preprocessing and numeric calls with literal display labels. No package installation or plot generation in R is required.

```sh
python docs/literature/rrho/verify.py --java /path/to/java --jar omicsmatic-0.4.1.jar --rscript /path/to/Rscript --work new-check --receipt rrho-check.json
```

The default checks use two synthetic pairs with 497 and 620 shared genes, including ties, unmatched rows, a second cell type and zero FDRs. They compare all 2,234 ranks, all 1,586 grid cells and 16 ordered overlap lists. The verifier checks both maps are present and exercises exits 0, 3 and 2. To work offline, supply `--provider DIR` with the four pinned files named in [verify.py](rrho/verify.py).

### Public study data check

Add `--study-table /path/to/Supp_Data_Table_3_RNA_MAST.txt` from the [public Supplementary Data Tables archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC12267058.1/41586_2025_9083_MOESM3_ESM.zip). The verifier uses all 5,335 MG rows. It omits the 45 missing PTSD measurement pairs and four missing MDD pairs from the respective signatures, then compares results on all 5,286 shared genes. The analysis uses the published MAST columns alone. The authors’ script points to separate `MAST_WILCOX_intersect_all.csv` files. Neither their exact inputs nor the clinical findings are reproduced here. The command does not fit differential expression models, generate the original PDFs or perform the full RRHO package’s optional adjustments and permutations.
