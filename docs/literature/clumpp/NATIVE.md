# Align replicate ancestry estimates with CLUMPP

Population clustering can return the same memberships under different column labels in different runs. Align the columns at a single K before averaging the coefficients. The native Java command accepts individual ADMIXTURE Q files and population-level Q files with optional sample sizes. [CLUMPP methods](https://doi.org/10.1093/bioinformatics/btm233) · [Original program and manual](https://rosenberglab.stanford.edu/clumpp.html)

```sh
java -jar omicsmatic.jar clumpp align --runs replicates.tsv --out aligned-k4 --method large-k-greedy --metric g-prime --orders 100 --seed 17
```

Give the manifest tab-delimited columns `run` and `q`. An optional third column `samples` names a file of sample IDs for each run. File paths are relative to the manifest. Each Q matrix uses whitespace-separated coefficients, one row per individual or population and one column per cluster. Supply sample IDs to match individuals whose row order changes between runs. Without IDs, every run must use the same row order. For population-level input, `--weights FILE` supplies one positive integer sample size per input row in first-run order. It gives each population the same influence as repeating its Q row for that many individuals.

Read `consensus.Q` for the arithmetic mean of the aligned runs, `aligned/run-N.Q` for each reordered matrix, `permutations.tsv` for the original one-based column of each aligned cluster, and `pairwise.tsv` for every pairwise similarity. Consensus columns use the first input run’s labels, even when a different run starts the winning search order. These labels have meaning only within the aligned collection. Inspect pairwise similarities before interpreting a consensus from divergent runs.

## Objectives and search

For `g`, CLUMPP divides the Frobenius distance between two aligned Q matrices by the geometric mean of their Frobenius distances from uniform membership, then subtracts that ratio from one. A weakly structured matrix can give a negative score. For `g-prime`, the denominator is the square root of twice the number of individuals, including population multiplicities when supplied. The objective H or H′ is the mean of the corresponding similarity over all distinct run pairs. Each method uses that objective to select its final answer. [Equations and algorithms](https://rosenberglab.stanford.edu/software/CLUMPP_Manual.1.1.1.pdf)

| Method | Alignment behavior |
| --- | --- |
| `full-search` | Fixes run one and tests every combination of the other runs’ column permutations. This yields the exact optimum. With R runs and K clusters the search space is `(K!)^(R−1)`. |
| `greedy` | Adds one run at a time. For each new run it tests all K! column permutations against every previously aligned run. |
| `large-k-greedy` | Uses the original 1.1.2 program’s sequential column matching. For each incoming run it visits aligned columns in order and picks the best available target column before advancing to the next aligned column. |

For large-K matching, the target-column cost is the sum of the weighted Euclidean distances to that aligned column in all prior runs, divided by the square root of the target column’s weighted Euclidean distance from the constant 1/K. Lower cost wins. Both G and G′ use this ranking when constructing candidate permutations. The methods paper describes choosing the highest-scoring remaining pair across all columns. On 215 synthetic sets containing three, four or five runs, both objectives reproduced every original permutation across 430 comparisons. [Native versus original results](COLUMN-VALIDATION.json) · [Reproducible executable comparison](../../../tools/literature/clumpp_column_validation.py)

One original report differs from its own weighted objective. In the published population-size-weighted example, the original H′ uses the sum of population sizes for its normalization, while its four-decimal pairwise G′ table uses the number of population rows. The native pairwise table uses the same population-size weighting as H′, so its pairwise mean recovers the objective.

Greedy results can depend on the input order. `--orders all` tests all R! run orders. A positive count starts with the listed order and then tests seeded shuffled orders. Exact ties retain the first candidate. Identical order lists aid direct cross-implementation comparison. A numeric seed describes the Java generator and does not synchronize another program’s random generator.

## Warnings and recovery

The program normalizes each row to a sum of one before scoring. If row totals differ from one by more than 0.02, inspect the warning and verify the input is a membership matrix. Correct zero-sum rows, nonfinite numbers, values outside [0,1] or inconsistent sample and cluster dimensions before rerunning. G is undefined when a whole run has uniform membership. LargeKGreedy can also encounter an undefined cost for target columns that equal 1/K in every row. Use a whole-matrix method with G′ when that matches the intended analysis.

FullSearch can be computationally prohibitive even for moderate K and R. For five runs at K=10, there are over 10²⁶ complete alignments. Select a greedy method for this scale. The implementation reports a search-count overflow and asks for a tractable search if the count cannot fit in a signed 64-bit integer. `WARNINGS.md` identifies missing files (exit 3) and invalid inputs or settings (exit 2). Correct the specified issue and use a fresh output directory.
