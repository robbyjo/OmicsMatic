# Native fineSTRUCTURE result analysis

Four Java commands read existing fineSTRUCTURE outputs or a published cluster tree. They run on Windows and Linux using the OmicsMatic JAR. Use a new output directory for each command. [Source example](ORIGINAL.md) · [Native numerical checks](NATIVE-COMPARISON.json) · [Paper results](PAPERS.md)

## Regional calibration factor

```sh
java -jar omicsmatic.jar finestructure calibration-factor --paintings chromosomes.txt --out calibration
```

List one raw ChromoPainter output prefix per line. Relative prefixes resolve against the list file. For each prefix, supply its `.regionchunkcounts.out` and `.regionsquaredchunkcounts.out` tables in their original donor order. The program pools first and second moments per recipient and donor before calculating the variance across painting regions. For matched all-against-all panels, it combines each pair of reciprocal variances before taking their ratio. For rectangular donor panels, it computes directional ratios. Eligible ratios use the original positive theoretical-variance threshold of 0.00001.

`results.tsv` gives the correction factor, number of eligible cells and whether reciprocal pairs were used. `summary.json` also gives recipient, donor and painting counts. If no positive factor is estimable, inspect the number of independent regions per recipient and the region size from the original painting. Use the raw painter regional files. The historical 0.0.4 combiner has a writing error in both exported regional tables. [Original source and numerical check](CHROMOCOMBINE.md)

## Posterior co-clustering probabilities

```sh
java -jar omicsmatic.jar finestructure coincidence \
    --counts sample.chunkcounts.out --mcmc chain.xml --out posterior
```

For each pair of individuals, `results.tsv` gives the fraction of saved partitions in which they belong to the same population. The denominator is the number of `Iteration` records in the file. A chain’s burn-in and thinning have already been applied at the time of saving. Each partition must contain every individual exactly once. Swapping cluster numbers between draws leaves the probabilities unchanged.

The default row and column order comes from the labeled square copying-count matrix. To use an existing tree’s display order, add `--order-state tree.xml`. To order by the 500th saved draw in a chain, use `--order-state chain.xml --order-record 500`. Record ordinals start at one. The reader accepts plain or gzip-compressed inputs. The published 140-person East Asian example contains 1,000 saved partitions. All 19,600 probabilities matched the released matrix exactly, including after reindexing the two axes. [Original published example](https://people.maths.bris.ac.uk/~madjl/finestructure/finestructureR.html) · [Independent ordering and record-selection checks](../../../tools/literature/finestructure/native_posterior_checks.py)

## Relative copying between populations

```sh
java -jar omicsmatic.jar finestructure copying-matrix \
    --counts sample.chunkcounts.out --state fitted-tree.xml --out relative
```

A matrix cell starts with the total chunks copied by recipients in group *i* from donors in group *j*. The command divides by the total copies received by group *i* and by the number of available donors in group *j*. Within the same group this donor count is one less than its membership. A zero denominator gives zero, including a singleton group’s diagonal. Uniform scaling of the input counts cancels. Group numbers follow the saved state’s population order; `groups.tsv` records their members. For a chain containing multiple states, select the desired one explicitly with `--record N`.

**Published example discrepancy.** With the deposited counts and tree, all 289 relative-copying cells matched the original 0.0.2 executable at its print precision. The archived `mapstate.csv` agrees in one cell, its singleton diagonal. The maximum discrepancy from that archive is about 0.01767. The comparison retains the program output and published CSV as separate targets. [Original comparisons](ORIGINAL.md) · [Public data and restoration](ORIGINAL-REFERENCES.json)

## Population counts in reported clades

```sh
java -jar omicsmatic.jar finestructure clade-counts \
    --tree clusters.nwk --counts terminal-counts.tsv --focus populations.txt --out clades
```

Provide a rooted Newick tree and a tab-separated table with `leaf`, `population` and `count` columns. A terminal cluster may contain several populations. Counts must be nonnegative integers, and each terminal must have an observed count. The optional focus file has one population label per line.

`results.tsv` gives population counts at every node. `clades.tsv` gives the parent, first and last terminal in tree order, number of terminals and total observed individuals. `focus.tsv` gives the full composition of the smallest clade containing every terminal with a requested population. This includes other populations in that clade.

For Armenian Figure S10, the three terminals containing Armenian observations cover 41 individuals: 13 Central Armenian, 11 Western Armenian, seven Eastern Armenian, five Sasun, three Assyrian, one Syrian and one Turkish. The figure accounts for 915 people; the methods describe a 926-person analysis panel. For Australian Extended Data Figure 4a, the 23 displayed terminals account for 78 people. These are aggregate figure counts. Re-running the original sampling would require the individual-level inputs and analysis settings. [Published-figure comparisons](STUDY-COMPARISON.json)

**If the run cannot produce results**, check `WARNINGS.md` and `analysis-status.json`. Exit 3 identifies an unavailable input file. Restore that file and choose a new output path. Exit 2 identifies an invalid input or failed check, such as an unmatched sample, a truncated chain, a missing terminal population, a duplicate observation or an unsupported record selection. Correct the reported condition and rerun. [Original-runtime diagnostics](ADAPTER.md)
