# SNP2Cell score propagation (R021)

[The Nature study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) integrated osteoarthritis association signals with cluster-specific marker profiles in a human skeletal development atlas. In Methods, “SNP2Cell”, the authors describe mapping scores onto a network, propagating them, running 1,000 permutations and combining the profiles at each node.

This native Java implementation accepts a **pre-scored graph and one marker profile**. Supply scores already mapped onto the same nodes. The scope excludes LD weighting, variant mapping, network inference, marker discovery, MAD-based statistics and subnetwork selection. A node’s combined score does not establish a causal association.

## Run

```sh
java -jar omicsmatic.jar snp2cell propagate --scores nodes.tsv --edges edges.tsv --permutations 1000 --seed 42 --out new-results
```

Both files are tab-separated, with headers. Put each node in the first file exactly once, including isolated nodes. Scores must be finite and nonnegative with positive total in each profile.

```tsv
node	gwas	marker
A	1	0
B	0	3
C	3	1
```

The edge file uses directed edges from source to target. Use finite, nonnegative weights and at most one row per ordered pair. Both endpoints must have scores. To represent an undirected relationship, supply both directions.

```tsv
source	target	weight
A	B	1
A	C	3
B	C	2
```

## Read results

`results.tsv` retains input node order. Its `gwas` and `marker` columns are propagated scores. The command uses the [SNP2CELL statistical methods](https://github.com/Teichlab/snp2cell/blob/9d62cfe1163bc4a62d5400a7233960e8417658ca/snp2cell/snp2cell_class.py) as a reference.

* Personalized PageRank starts uniformly. The damping factor is 0.85 and the stopping rule is L1 change below the node count times 0.000001. Nodes with zero outgoing weight distribute their mass according to the normalized profile.
* For each profile separately, the command permutes node labels and reruns the propagation. It takes consecutive Fisher–Yates shuffles from Java Random, GWAS first, marker second. Defaults are 1,000 permutations and seed 42. Use at least two permutations. Preserve node order, seed and permutation count for replay. A Python seed of the same value gives different draws.
* `__pval` is the fraction of permutations strictly above the observed score. Ties are excluded and no pseudocount is added. Zero means no exceedance among the requested draws. `__FDR` is the Benjamini–Hochberg adjustment over all nodes within that profile.
* `__zscore` uses the permutation mean and sample standard deviation, accumulated online. The final score is the smaller of the two Z scores. This is a choice of columns for the upstream minimum operation. No further scaling is applied.

**Check the status column.** Zero null variance can give NaN or infinity. Rows marked `undefined_z` should be excluded from interpretation even if their minimum is finite. Check score variation and the number of permutations. Floating-point rounding near ties can affect strict comparisons.

**SKIP3** means a file is missing. Restore the file and rerun in a new directory. **FAIL2** indicates invalid options, invalid data or failure to converge within 100 iterations. Check the terminal and any `WARNINGS.md` and `analysis-status.json` files. Neither outcome publishes scores.

## Verify

The [verifier](snp2cell/verify.py) requires NumPy, SciPy, pandas, NetworkX and statsmodels. Supply [the original source file](https://raw.githubusercontent.com/Teichlab/snp2cell/9d62cfe1163bc4a62d5400a7233960e8417658ca/snp2cell/snp2cell_class.py) unchanged.

```sh
python docs/literature/snp2cell/verify.py --source snp2cell_class.py --java /path/to/java --jar omicsmatic.jar --work new-check --receipt new-check.json
```

After checking the source SHA-256, the verifier executes the original `_prop_scr`, `add_score_statistics`, `combine_scores` and two helper method bodies. It bypasses the logging decorator and unrelated imports. It replays Java's shuffles on a synthetic weighted graph with a dangling node and a self-loop. This compares the propagation and statistical calculations on identical permutations. It cannot verify the study's random draws or biological results.
