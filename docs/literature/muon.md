# muon TF-IDF and LSI for human single-cell ATAC data

[R021](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) reports muon 0.1.2 for normalizing cell-by-peak counts and latent semantic indexing. These native Java commands implement the defaults in the [released Python wheel](https://pypi.org/project/muon/0.1.2/#files). Treat the defaults as a reproducible choice where the article omits details. Filtering, modality joins, batch correction and downstream clustering are separate steps.

```sh
java -jar omicsmatic-0.4.1.jar muon tfidf --counts counts.tsv --out normalized
java -jar omicsmatic-0.4.1.jar muon lsi --counts counts.tsv --components 2 --out reduced
```

Both commands read **raw** counts. Use the three TSV columns below. Keep all rows for a cell together. Each pair must occur once at most. Unlisted pairs are zero. Give an explicit zero to retain an otherwise absent cell or peak. Input order determines axis order.

```tsv
cell	peak	count
a	x	3
a	y	1
b	y	1
b	z	2
c	x	2
c	z	1
d	z	5
```

For count *x*, cell total *r*, peak total *c* and *n* cells, each nonzero entry becomes `log1p(10000 × x / r) × log1p(n / c)`. The denominator *c* counts all observations of a peak, including repeated counts in the same cell. The output includes sparse `tfidf.tsv` and both axis lists. Empty axes remain zero and generate a warning.

LSI uses the bundled Java ARPACK routines on the smaller side of the sparse matrix. It orders singular values from largest to smallest. It centers each left singular vector and divides by its population standard deviation for `embeddings.tsv`. The corresponding right vectors are in `loadings.tsv`. The reported component standard deviations are singular values divided by √(*n* − 1). Default rank is 50. Select fewer components than both dimensions. Signs can flip in pairs and equal singular values allow rotations.

**If the analysis stops**, inspect `analysis-status.json` and the warning text. SKIP3 means the input file needs restoring. For FAIL2 check the TSV, counts and rank, then retry with a fresh output directory. Reduce the rank or increase the Java heap if memory is insufficient. Numerically singular directions, a failed residual check or constant cell scores stop the run. No partial result tables are accepted.

## Comparison

The [verifier](muon/verify.py) checks the wheel SHA-256 before running its two original functions with a minimal in-memory container. It uses Python 3.11, NumPy 1.26.4 and SciPy 1.11.4. NumPy 2 rejects the original sparse copy operation. Python is needed only for this comparison.

```sh
python -m pip download --no-deps muon==0.1.2
python docs/literature/muon/verify.py --wheel muon-0.1.2-py3-none-any.whl --java java --jar omicsmatic-0.4.1.jar --work new-check --receipt comparison.json
```

Three synthetic matrices span 12 × 17, 97 × 64 with empty axes, and 213 × 503. The check compares every normalized value, embedding, loading and component SD at ranks 5, 12 and 50 with a maximum absolute error threshold of 10⁻⁸ after paired sign alignment. These are numerical tests. The study's original cell matrix and reported clusters were not rerun.
