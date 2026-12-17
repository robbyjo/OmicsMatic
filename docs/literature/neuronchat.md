# NeuronChat networks from human expression data

**Read WARNINGS.md and analysis-status.json before interpreting a run.** Exit 3 (SKIP3) means an input, Rscript or package is missing. Supply the required files and install packages in an approved R library if permitted. Otherwise skip inference. Exit 2 (FAIL2) means the request or analysis failed. Correct the reported problem and retry in a new output directory. Review runtime.log when R reports warnings. A failed run publishes no result tables.

[R045](https://pmc.ncbi.nlm.nih.gov/articles/PMC12267058/) estimated neural communication from normalized human brain expression and cell group labels. The [authors’ notebook](https://github.com/mjgirgenti/PTSDsnDLPFC/blob/147df49c4551eee49bd2535b056d4efbbabd29ff/notebooks/cell-to-cell-communications.ipynb) uses the normalized RNA data slot and subclass_final. Run one condition at a time. These estimates describe expression patterns. They do not demonstrate synaptic activity or test clinical effects.

## Reproduce the inference settings

[NeuronChat v1.1.0](https://github.com/Wei-BioMath/NeuronChat/tree/66f5d6e93f4cc406a57101c1c1a8fbc87d0739a3) still reports version 1.0.0 in [DESCRIPTION](https://github.com/Wei-BioMath/NeuronChat/blob/66f5d6e93f4cc406a57101c1c1a8fbc87d0739a3/DESCRIPTION). The adapter checks SHA-256 on the tagged files and sources the original inference functions in an isolated R process. Download the exact files below with line endings preserved. Both are required.

| File | SHA-256 |
| --- | --- |
| [NeuronChat_source_file.R](https://raw.githubusercontent.com/Wei-BioMath/NeuronChat/66f5d6e93f4cc406a57101c1c1a8fbc87d0739a3/R/NeuronChat_source_file.R) | `92032463b3224708f63f49fb0f4af83c0de3aa3cb0a22335f5a43bd40cd2103e` |
| [interactionDB_human.rda](https://raw.githubusercontent.com/Wei-BioMath/NeuronChat/66f5d6e93f4cc406a57101c1c1a8fbc87d0739a3/data/interactionDB_human.rda) | `95224e1e8dcec3d4e93c80f14ecb9ebbb8bb8658b1156a7238fe82cca4d233c3` |

Rscript requires Matrix and data.table. If allowed, use `install.packages(c("Matrix","data.table"))` in R. Supply `--library PATH` for a private R library. The tested Windows environment used R 4.6.1, Matrix 1.7.5 and data.table 1.18.6.1. The binary data.table package reported a build under R 4.6.2. The reference checks completed with that warning.

Supply an unquoted tab-separated table. The first two column names must be `cell` and `group`, followed by unique human gene symbols. Use one row per cell, unique cell IDs and at least two groups. Keep expression finite, nonnegative and normalized. Do not supply unnormalized read counts. For large matrices, keep just the signaling genes in the pinned database to reduce memory use. Preserve every available signaling gene because the package rescales all of them by their joint maximum. Do not invent zero columns to replace unmeasured genes.

```
java -jar omicsmatic-<version>.jar neuronchat infer --input cells.tsv --source-file NeuronChat_source_file.R --database interactionDB_human.rda --rscript /path/to/Rscript --seed 1 --permutations 100 --out first
```

The notebook sets a variable named strict to 0, then calls `run_NeuronChat(x,M=100)` without passing the variable. The actual strict default is 1. Every required contributor group needs at least one measured gene. The paper reports trim of 0.1. The tagged trimean function has no trim argument. It combines the 25th, 50th and 75th percentiles with weights 0.25, 0.5 and 0.25. The adapter keeps the original calculation. The seed defaults to 1 for repeatability. An original study seed was unavailable.

The source tests all sender and receiver groups with 100 permutations per eligible nonzero interaction. A permutation contributes to P when its score strictly exceeds the observed score. The tagged code checks each ordered P separately against 0.05 times its rank divided by the number of edges within that interaction. It does not use a cumulative step-up rule. Zero empirical P can occur with a finite number of permutations.

* `edges.tsv` gives interaction, sender, receiver, raw strength, empirical P, retained weight and status. `coverage.tsv` reports total retained weight and status per interaction.
* **missing_groups** has placeholder zeros, including P. **zero_network** has P set to NA. Neither indicates evidence for communication. **unfiltered** means `--permutations 0` was chosen for a diagnostic calculation. **tested** means the permutation procedure ran.
* `abundance.tsv` gives group ligand and target scores. `network.tsv` sums retained weights across all 190 interactions. `runtime.tsv` lists cell counts, signaling gene coverage and R versions. `--timeout-seconds` defaults to 7200. Increase it for larger datasets where appropriate.

## Compare two conditions in Java

```
java -jar omicsmatic-<version>.jar neuronchat compare --matrix first/edges.tsv --matrix-b second/edges.tsv --out comparison
```

Check matched gene coverage, normalization and permutation settings before comparison. The command requires identical interaction and group sets and complete square sender-by-receiver tables. It aligns by names. Supply control first and the comparison condition second. Java multiplies the second tensor by the first total weight divided by the second total, then reports scaled second minus first. Summing across interactions before multiplying by this constant gives the same network. The paper specifies equal totals and the notebook uses the first total as the target.

For the notebook single-interaction view, append `--interaction GABA_GABRA2`. This applies the source weight_threshold method independently in each condition, retaining only weights strictly above that interaction's fifth percentile, then rescales the selected networks. This choice can change the contrast relative to the full network. Zero totals fail explicitly because the scaled comparison is undefined.

`contrast.tsv` gives both original networks, the scaled second network and the difference. `groups.tsv` gives outgoing and incoming differences summed by group. These are descriptive differences. Compare the signs with the supplied condition order before reporting.

## Verification

[verify.py](neuronchat/verify.py) compares the packaged commands with a direct invocation of the tagged functions on synthetic normalized expression for 36 cells in three groups. It exercises all 203 human signaling genes in a separate unfiltered check. Two smaller expression panels use 100 permutations each, with missing-group and zero-network cases. It compares edge scores, P fields, filtered weights, abundances, aggregate weights and both contrast modes. No patient expression data or clinical outcomes were reproduced.

```
python docs/literature/neuronchat/verify.py --jar omicsmatic-<version>.jar --source folder-with-both-files --rscript /path/to/Rscript --library /path/to/R-library --out comparison.json
```
