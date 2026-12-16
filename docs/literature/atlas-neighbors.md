# Atlas queries and integration on prepared human cell embeddings

`atlas-neighbors` accepts one row per cell in a UTF-8 tab-separated file.
Cell IDs must be nonempty and unique within a file. Supply finite coordinates
in a shared basis. Columns must have unique names. Use an unused output directory
for each command. Both operations keep the input cell order.

## Install and run

Use a private Python 3.11 environment and the [tested dependencies](atlas-neighbors/requirements.txt).
On Windows, compiling Annoy from source requires a working C++ build toolchain.
Use the environment’s own Python executable for both installation and execution.
The commands below assume that environment is activated.

```text
python -m pip install -r docs/literature/atlas-neighbors/requirements.txt
java -jar omicsmatic.jar atlas-neighbors query --python python --reference reference.tsv --query query.tsv --out mapped
java -jar omicsmatic.jar atlas-neighbors integrate --python python --input pcs.tsv --out aligned
```

**SKIP3** means a prerequisite is missing or a provider has an incompatible
version. Check the executable and input paths and install the pinned packages
where permitted. If installation is prohibited, leave the analysis skipped.
**FAIL2** means an invalid matrix, unusable result, timeout or execution error.
Read stderr and `WARNINGS.md` in the status directory. Correct the input or
environment before retrying. Increase `--timeout` beyond 1800 seconds if needed.
A failed or skipped analysis does not publish result tables. Successful runs
include input hashes, provider code, log, package versions and status.
Use `--seed` to change the random seed from 0. Approximate searches can vary
across machines and package builds.

## R020 · PyNNDescent

[He et al., Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/)
mapped organoid cells to a developing human brain reference by searching a
shared latent representation. The CPU branch uses PyNNDescent. See the
[atlas authors’ graph code](https://github.com/devsystemslab/HNOCA-tools/blob/e37996218af3a3bd5730727a919d7c8a4896b420/src/hnoca/mapping/wknn.py).

Both files begin with `cell` followed by the same ordered numeric axes.
The adapter uses PyNNDescent 0.5.13, one seeded Euclidean reference index
and one worker. These are implementation choices. It queries reference rows
and query rows separately, retaining self-matches and ties as returned.
The paper uses 100 neighbors. To change this, set `--k` to a positive integer
up to the number of reference cells. Provide at least 31 reference cells for
the default 30-neighbor index.

`reference.tsv` and `neighbors.tsv` give one-based rank, reference neighbor ID
and distance for every returned edge. For each query edge Java counts the
reference IDs shared by the endpoints’ two neighbor sets. With count s and
neighborhood size k, the edge weight is `(s / (2*k - s))²`. Zero-weight edges
remain visible. These are graph edges. Cell-type transfer and learning the
shared latent space are separate steps.

## R027 · Scanorama

[Heimberg et al., Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11864978/)
used Scanorama 1.7.4 as a comparison method when evaluating integration across
human single-cell studies. Their [reporting summary](https://pmc.ncbi.nlm.nih.gov/articles/PMC11864978/pdf/#page=27)
lists Scanpy 1.9.2. This adapter uses Scanorama 1.7.4 through
[Scanpy 1.10.4](https://github.com/scverse/scanpy/blob/1.10.4/src/scanpy/external/pp/_scanorama_integrate.py).
It passes `batch_size=None` to match the original
[1.9.2 wrapper](https://github.com/scverse/scanpy/blob/1.9.2/scanpy/external/pp/_scanorama_integrate.py),
which left that argument at the underlying Scanorama default.

Start `pcs.tsv` with `cell`, `batch`, then the shared principal components.
Each batch must occupy one contiguous block. Supply two or more batches with
at least `--k` cells each. The adapter uses approximate matching with the
wrapper defaults of 20 neighbors, sigma 15 and alpha 0.10. Batch labels are
encoded by first appearance for the provider. `integrated.tsv` preserves the
IDs, original labels and column names, replacing the coordinates with
`X_scanorama`. Unchanged output triggers a warning to check batch overlap.
The operation excludes expression preprocessing, PCA fitting, benchmark
metrics and SCimilarity model training.

## Recheck a built JAR

Provide absolute executable paths, a new work directory and a new receipt path.

```text
python docs/literature/atlas-neighbors/verify.py --java JAVA_EXE --jar JAR --python PYTHON_EXE --work NEW_DIR --receipt RECEIPT.json
```

The comparator generates deterministic synthetic coordinates and checks
14,500 reference and 1,300 query edges against direct PyNNDescent calls.
It recomputes edge weights with Python sets and compares all 576 adjusted
coordinates to a direct Scanorama assembly. It also checks missing-runtime
and invalid-input handling. These tests cover the software operations only.
They do not reproduce either study’s biological findings.
