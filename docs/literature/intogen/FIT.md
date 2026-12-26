# Fit IntOGen method weights

Use `intogen fit` when you have seven gene-level result tables for a single cohort and want to estimate how much each method contributes to a consensus. The native Java path computes method quality, searches the v2023 grid and ranks genes. Optional refinement uses the original Python and Cython implementation.

**Read `WARNINGS.md` before interpreting the output.** A grid-only run omits the release's stochastic refinement. To request it, add `--refine-python PATH_TO_PYTHON --rng-seed 1` using the [v2023 combination environment](ORIGINAL.md). Keep the runtime, input files, census version and seed with the results. If a required input or executable is unavailable, the command reports **SKIP3**. Supply it and retry in a fresh directory. **FAIL2** means the invocation or analysis failed. Inspect stderr and any diagnostics before retrying. A failed refinement does not silently publish a native grid run.

## Test spatial mutation clusters

[Run HotMAPS](HOTMAPS.md) with the same cohort and signature. Check coverage, the omitted final group and repeated genes before passing the gene-level .out.gz table with --hotmaps. Keep .clusters.gz for downstream annotation.

## Filter MutPanning calls

[Prepare input and filter the original raw significance](MUTPANNING.md) with matched BLAT evidence. Review the audit before passing the standard model table as `mutpanning.tsv` to `--mutpanning`.

## Prepare the positive selection table

[Calculate CBaSE](CBASE.md) with matching cohort substitutions and auxiliary files. Inspect the selected model, retained simulations and any optimizer warnings before using `cbase.tsv.gz` with `--cbase`.

## Prepare the clustering table

[Calculate OncodriveCLUSTL](ONCODRIVECLUSTL.md) with the matching mutation set, coding intervals, hg38 reference and cohort signature. Inspect `eligibility.tsv` and supply `elements_results.txt` to `--oncodriveclustl`. Only genes with analytical probabilities contribute.

## Prepare the functional impact table

[Calculate OncodriveFML](ONCODRIVEFML.md) with the matching mutation set, impact scores and cohort signature. Supply the resulting `oncodrivefml.tsv.gz` to `--oncodrivefml`. Check the number of scored samples and both multiple-testing columns before combining results.

## Prepare the domain table

[Calculate SMRegions](SMREGIONS.md) on the same cohort as the six other inputs. Pass the resulting `smregions.tsv.gz` directly to `--smregions`. Inspect its warnings and any undefined tests first.

## Run the command

Supply tab-delimited files, plain or gzip compressed. The census must have a `Gene Symbol` column and must be authorized for your use. Match the symbol conventions across all files. No census data are distributed here.

```sh
java -jar omicsmatic-0.4.1.jar intogen fit \
  --cgc census.tsv --oncodriveclustl clustl.tsv.gz --dndscv dnds.tsv.gz \
  --oncodrivefml fml.tsv.gz --hotmaps hotmaps.tsv.gz --smregions regions.tsv.gz \
  --cbase cbase.tsv.gz --mutpanning mutpanning.tsv.gz --stouffer yes --out fit
```

| Argument | Gene | P | Q |
|---|---|---|---|
| `--oncodriveclustl` | SYMBOL | P_ANALYTICAL | Q_ANALYTICAL |
| `--dndscv` | gene_name | pallsubs_cv | qallsubs_cv |
| `--oncodrivefml` | SYMBOL | P_VALUE | Q_VALUE |
| `--hotmaps` | GENE | Min p-value | q-value |
| `--smregions` | HUGO_SYMBOL | P_VALUE | Q_VALUE |
| `--cbase` | gene | p_pos | q_pos |
| `--mutpanning` | Name | Significance | FDR |

For optional `--stouffer yes`, provide the full OncodriveFML table including `SAMPLES`, `MUTS` and `MUTS_RECURRENCE`. Omit the flag if only ranks and weights are needed. The weighted Stouffer step uses the [native combination rules](NATIVE.md).

## Interpret the files

1. Inspect `method-qc.tsv` for row counts, finite P values, nominations, enrichment and exclusions. The quality calculation ranks up to 40 finite P values per method. Its relative denominator follows the release's inclusive extra position. A method fails if both scores are at or below their respective lower fences, each bounded below by zero. At least four methods must survive and the best candidate must have positive census enrichment.
2. Check `ballots.tsv` and `pvalues.tsv`. Ballots use distinct gene, P and Q triples with Q below 1. The top cutoff is applied before repeated symbols collapse to their last selected rank. The matrix replaces a previous observation only for a strictly smaller P, so an initial NaN can persist. Review duplicates. Ambiguous ties that can change membership at the cutoff or census scoring in quality control are refused. Check such cases against the original files and release.
3. Compare `grid.tsv` with `weights.tsv`. The objective is negative enrichment, so a lower value wins. The grid follows [the released traversal](https://github.com/bbglab/intogen-plus/blob/ac28bb1326985aa49103914ef3c6b8474e063d89/combination/intogen_combination/grid_optimizer.py), including floating-point bounds, the last weight as the residual and the first optimum on ties. The manifest gives candidate and optimum counts. Refinement checks the grid objective on the supplied ballots, runs basin hopping with SLSQP and applies the release acceptance conditions. Inspect `refinement.json` for the candidate, constraints and selection. A candidate with a better score can still fail these conditions.
4. Review `ranking.tsv` for weighted Schulze ranks and Borda statistics. The optimizer omits rejected ballots. The final election includes the original nominations, even from zero-weight methods. Optional `stouffer.tsv` reports weighted significance with correction before and after applying the OncodriveFML eligibility rule. Inspect `excluded.tsv` where present. These are intermediate statistics. Follow the [workflow guide](WORKFLOW.md) for other operations.

## What was checked

[Kim et al., Nature, P042](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) describe 100 nominations per method and a tier 1 and 2 cancer gene census. The shipped default here is 40. To examine the reported depth, supply a matching census and use `--top 100` in a separate directory. The supported ballot range is 1 through 100. The quality and optimization scores still use at most 40 positions. Fitting requires the seven input tables. It does not run the seven component callers or reconstruct the historical breast-cancer analysis.

[The comparison record](FIT.json) covers four synthetic controls in grid-only and refined modes with 4, 5 and 7 surviving methods. The seven-method control evaluates 7,465 candidates. The five-method control tests 22 tied optima. Both 40 and 100 nominations were tested on the same 100 artificial symbols. The refinement was selected on the small seven-method control with an equal objective. Three other candidates failed release constraints. The checks cover parser output, quality scores, exclusions, candidate counts, selected weights, ranks, Borda statistics and weighted Stouffer columns. They do not establish equivalence for every input or the other combined tests.

To repeat the checks from the project root, put the unmodified v2023 combination module and compiled extension on the reference interpreter's import path. Use the versions listed in [FIT.json](FIT.json). Use fresh output directories and the same interpreter for both commands.

```sh
python -B tools/literature/intogen/verify_fit.py reference --reference controls
python -B tools/literature/intogen/verify_fit.py check --reference controls --jar build/cli/omicsmatic-0.4.1.jar --work check-fit --out checks.json
```
