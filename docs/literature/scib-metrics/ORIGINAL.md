# Reproducing the original scib-metrics comparisons

The following commands generate 384 synthetic cells with known batch and biological labels, run the original 0.3.3 Python benchmark, and verify every score and group aggregate from the OmicsMatic entry. Use the [pinned CPU environment](../../scib-metrics-runtime.md). Set `SCIB_PYTHON` to its Python executable and `JAR` to the packaged OmicsMatic JAR. Run these commands from this directory with new output directories.

```sh
export PYTHONHASHSEED=0
export NUMBA_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export JAX_PLATFORM_NAME=cpu
"$SCIB_PYTHON" make_fixture.py synthetic
"$SCIB_PYTHON" direct_benchmark.py synthetic reference-standard --profile standard
"$SCIB_PYTHON" direct_benchmark.py synthetic reference-r020 --profile r020
"$SCIB_PYTHON" compare_cli.py --python "$SCIB_PYTHON" --jar "$JAR" --fixture synthetic \
  --reference reference-standard --profile standard --out pipeline-standard
"$SCIB_PYTHON" compare_cli.py --python "$SCIB_PYTHON" --jar "$JAR" --fixture synthetic \
  --reference reference-r020 --profile r020 --out pipeline-r020
"$SCIB_PYTHON" make_score_oracle.py score-oracle
```

The standard fixture supplies two distinct embeddings and the pre-integration representation. The R020 fixture introduces two duplicates in different embeddings. The direct run and the packaged R020 comparison both set the igraph RNG to seed 27 for the Leiden resolution search. The study profile itself leaves Leiden unseeded unless a seed is supplied. Compare the table headers, both embedding rows, missing entries, and the final metric-family row. The verifier uses an absolute and relative tolerance of 0.00002 for finite numeric scores.

`make_score_oracle.py` writes 28 original categorical PCR comparisons covering full and two-component fits, unscaled and scaled scores, reversed and identical embeddings, constant matrices, a single batch, and nearly balanced batch means. Its separate four-cell example has an exactly zero baseline and records the original division exception. The two additional aggregate fixtures exercise original `get_results` on measured-score tables containing constants, missing values and a single embedding. All example cells and measurements are generated locally.

To repeat the standard check for ArchMap's edition, run `direct_benchmark.py` with the pinned 0.5.0 interpreter and a new reference directory. Then pass that interpreter and `--edition 0.5.0` to `compare_cli.py` with another new output directory. Use the 0.3.3 interpreter for the R020-specific graph edits and the PCR transport oracle.
