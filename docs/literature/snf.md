# Similarity network fusion and UMAP for matched samples

[AJHG study P195](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639096/) compared medulloblastoma samples using four kinds of measurements. The authors built a network for each kind, fused the networks, displayed the samples with UMAP and compared the networks using two-group partitions. The Java implementation covers these numerical steps for supplied matrices.

**Only one published layer was reconstructed.** The checked workbooks identify 29 samples. Table S5 supplies 14,178 boundary scores per sample. Tables S3 and S4 give counts per sample. Counts alone cannot determine which features two samples share. Reproducing the study fusion requires the matched binary calls for domains and loops, the compartment scores and the study preprocessing choices. Keep the original sample identifiers private. No study groups, subtype assignments or published plot are inferred here.

## Choose the input

Prepare a tab-separated manifest. Each path is relative to the manifest unless absolute. The example names below refer to the four-view control produced by the comparison script.

```text
view	metric	matrix
scores1	sqeuclidean	score1.tsv
scores2	sqeuclidean	score2.tsv
calls1	jaccard	call1.tsv
calls2	jaccard	call2.tsv
```

Use two to 32 distinct files for `snf` and exactly one for `snf-view`. Use unique view names of up to 80 ASCII letters, digits, underscores, dots or hyphens. Start with a letter, digit or underscore. The names `view`, `obs_id` and `fused` are reserved. Each tab-separated matrix begins with `obs_id`, followed by unique column names. Use the same unique observations in the same order in every file. Resolve missing values before running the analysis. Document all exclusions.

| Metric | Required entries | Operation |
| --- | --- | --- |
| `sqeuclidean` | Complete numeric features | Sum squared differences across all columns |
| `variance40` | Complete numeric scores | Rank by sample variance, retain the ceiling of 40% of columns, then calculate squared Euclidean distances. Break ties in input order and export the retained column indices. |
| `jaccard` | Binary presence or absence, coded 1 or 0 | Divide the number of different calls by the size of the union. Two empty sets cause an error. |
| `precomputed` | A square table with column IDs in row order | Use the supplied finite, symmetric, nonnegative distances with zero diagonal directly. |

The study describes missingness and variance filters. Review undefined positions before preparing the matrices. The rounding rule for the 40% filter is an explicit implementation choice. For the checked Table S5, all scores were finite and the Java and R selections contained the same 5,672 positions.

## Run the Java analysis

Use a fresh output directory for every command. Substitute the full JAR path for `omicsmatic.jar`. The examples run in the comparison directory described below. The first two commands analyze the single available layer. The last two use generated data to exercise all four inputs.

```text
java -jar omicsmatic.jar cell-embed --method snf-view --views published.tsv --out layer --no-config --no-log
java -jar omicsmatic.jar cell-embed --method umap --engine java --metric precomputed --matrix layer/distances.tsv --neighbors 8 --epochs 200 --init random --seed 42 --out layer-map --no-config --no-log

java -jar omicsmatic.jar cell-embed --method snf --views mixed.tsv --k 20 --sigma 0.3 --iterations 16 --out fused --no-config --no-log
java -jar omicsmatic.jar cell-embed --method umap --engine java --metric precomputed --matrix fused/distances.tsv --neighbors 8 --epochs 200 --init random --seed 42 --out map --no-config --no-log
```

Fusion defaults follow the article. The [cited R fork](https://github.com/maxconway/SNFtool/tree/3642405689babb0ecedb80f6dd213273f70e8b73) identifies itself as SNFtool 2.2. The paper gives no release or commit. This comparison pins that revision and uses its equal-weight update, including both divisions by the number of other views. It runs a fixed number of iterations. The Java profile uses two clusters for spectral discretization and normalized mutual information (NMI). Labels are arbitrary. Compare group membership across pairs of samples.

Use 3 to 1,000 samples, 2 ≤ K < sample count, finite positive sigma and 1 to 1,000 iterations for fusion. With n samples, m views, p input features per view and t iterations, require m × n² ≤ 8 million and 2 × m × n² × K × t ≤ 2 billion for fusion. Each feature table must meet n × (n − 1) × p / 2 ≤ 250 million. Single-layer preparation omits diffusion.

## Inspect the outputs before plotting

* Check `WARNINGS.md`, the manifest and `views.tsv` for hashes, column counts and file prefixes. Each view has an affinity matrix. Check the feature list for each `variance40` view.
* In single-layer mode, `distances.tsv` contains the original layer distances. In fusion mode, look at the separate layer distances, `fusion.tsv` and `half-minus-similarity.tsv`. The latter preserves the literal subtraction described by the authors, including negative self-distances on both controls.
* **Check the diagonal convention.** The authors do not specify handling of self-distances. For [precomputed UMAP](umap-native.md), the fusion output `distances.tsv` replaces only the diagonal with zero. Any negative off-diagonal value prevents export of this file. Inspect the inputs and network before proceeding. Never convert a missing distance file to an all-zero matrix.
* `partitions.tsv` lists sample groups. Fusion also emits `concordance.tsv` and `view-distances.tsv` for NMI and one minus NMI between **views**. These matrices have different dimensions from the sample distances. An unresolved spectral gap prompts a warning. A row that cannot be normalized leaves the partition and dependent values unavailable. Treat constant partitions with care because the reference returns zero NMI for them.
* **SKIP3** means required files or programs are unavailable. Restore them in an approved environment before retrying. **FAIL2** means the arguments, inputs or calculation failed. Read the diagnostic, correct the cause and use a new output directory. A **NO_RESULT** warning identifies a specific unavailable output even when other tables were produced.

## Reference comparison

[Recorded checks, source URLs and SHA-256 values](snf/RESULTS.json) cover the article, four workbooks, R files and package examples. Use the URLs in `article_files` and `reference_files` to restore the two directory trees with the exact relative names. The verifier checks the hashes before sourcing any R file. The Java analysis itself needs no R or Python installation.

For the comparison, use Python 3.11.9, openpyxl 3.1.5, NumPy 1.26.4, SciPy 1.11.4, scikit-learn 1.3.2, numba 0.59.1, pynndescent 0.5.13, umap-learn 0.5.3, R 4.6.1 and plyr 1.8.9. Run from the repository root with Java and Rscript on PATH or supply `--java` and `--rscript` paths.

```text
python tools/literature/snf/verify.py --source article --snf SNFtool --jar omicsmatic.jar --out comparison
```

| Input | Sample partitions agreeing with R | Largest absolute fusion difference | Matching UMAP graph edges | Shared layout neighbors in the nearest seven |
| --- | ---: | ---: | ---: | ---: |
| Table S5, 29 samples | 1 of 1 | Single layer | 142 of 142 | 183 of 203 |
| Package examples, 200 samples | 3 of 3 | 5.56 × 10⁻¹⁶ | 808 of 808 | 945 of 1,400 |
| Four generated views, 53 samples | 5 of 5 | 5.33 × 10⁻¹⁵ | 218 of 218 | 241 of 371 |

The R squared distance calculation on Table S5 left self-distances up to approximately 2.91 × 10⁻¹⁰. Java sums squared differences directly. The largest absolute difference over the full matrix was 3.20 × 10⁻¹⁰ or less. The verifier allows 5 × 10⁻¹⁰ absolute error for this matrix, 2 × 10⁻¹¹ elsewhere and 2 × 10⁻¹⁰ relative error. The two fusion controls agreed on NMI within 5 × 10⁻¹⁶.

The [UMAP comparison](https://umap-learn.readthedocs.io/en/latest/api.html) uses identical supplied distances, eight neighbors, 200 epochs, random initialization and seed 42. Those settings are comparison choices. Graph edge weights differed by at most 2.99 × 10⁻⁸. Java repeated the exact graph, bandwidth and coordinate tables. The independent Python and Java layouts differed. The final column counts common members of each sample's seven nearest neighbors in the two fitted layouts.
