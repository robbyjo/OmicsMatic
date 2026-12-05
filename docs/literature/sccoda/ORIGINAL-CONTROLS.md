# Original scCODA CPU controls

The qualified HMC operation uses the unmodified 0.1.9 scientific modules, TensorFlow CPU 2.12.1 and TensorFlow Probability 0.20.1 under Python 3.10. The runtime verifier checks the original model constructor, sampler and summary source hashes. The installed dependencies cover this HMC operation. The upstream package also advertises scanpy and R-backed tools for other analyses. [Original PyPI release](https://pypi.org/project/scCODA/0.1.9/) · [Runtime identity](RUNTIME.json) · [Complete installed versions](CPU-VERSIONS.txt)

~~~sh
bash tools/literature/sccoda/install_cpu.sh "$HOME/.local/opt/omicsmatic/sccoda/0.1.9" /path/to/python3.10
~~~

The installer reserves a new prefix and makes `bin/python` available after the source hashes, required versions and CPU smoke test pass. An occupied prefix produces an error. If installation fails, inspect the reported cause and use a fresh prefix for the retry. The scientific HMC controls use neither a GPU nor R.

## Public reference and comparisons

The scCODA authors deposited their model-comparison count matrices, design assignments, effect tables and benchmark results. Dataset 0 has four samples and five cell types. The original scripts specify reference index 4. The final fit uses their published target FDR 0.05 and original default 20,000 results and 5,000 burn-in, with a declared software-validation seed. The original sampler additionally slices the returned array at the burn-in index, leaving 15,000 draws. The comparison records every sampled parameter, every posterior-predictive and diagnostic variable, the observed matrix, and every effect and intercept summary. [Benchmark deposit](https://doi.org/10.5281/zenodo.6473255) · [Authors' benchmark configuration](https://github.com/theislab/scCODA_reproducibility/blob/2fb85a2a93fb388f503464eea90bc091733f41d6/benchmarking/model_one_job.py) · [Reference restoration](BENCHMARK-REFERENCE.json)

A second comparison uses the first archived dataset with at least eight samples, dataset 100. It has ten samples and ten cell types. Its supplied two-group design receives an alternating technical batch variable within each group solely to test a factorial formula, explicit categorical baselines and original automatic cell-type reference selection. This control uses FDR 0.2, 1,200 results, 300 burn-in and seven leapfrog steps.

**Unreportable original fit.** One seeded default run rejected all 15,000 retained draws and all were divergent. The resulting estimates cannot support inference. The complete failed trace was retained privately and used to check the packaged warning. A separate comparison on the same original counts uses a fixed step of 0.002 with zero adaptation steps and 2,000 retained draws. [Rejected-trace control](UNREPORTABLE-CONTROL.json)

Independent source HMC runs with the same Python hash seed, Python/NumPy/TensorFlow seeds, counts and single-threaded CPU settings can yield different posterior draws. The original does not pass an explicit seed to TensorFlow Probability’s sampler. A fixed posterior permits exact verification of the deterministic summaries. The qualification record gives empirical sampling differences and the separate comparison with the authors’ deposited results. For user analyses, compare independent chains and inspect divergences, acceptance and uncertain effects. [Original sampler](https://pypi.org/project/scCODA/0.1.9/#files) · [Full comparison](FIT-PACKAGED.json)

## Replay

Restore the reference archive using the exact generation in the reference receipt. Set `PY` to the verified CPU interpreter, `JAR` to the built CLI, `TOOLS` to the repository’s `tools/literature/sccoda` directory and `ARCHIVE` to the restored archive. Use a new working directory. The original program exports counts and metadata from the authors’ HDF5, fits the model with the public API and keeps the full posterior on the machine running it.

~~~sh
"$PY" "$TOOLS/control_original.py" "$ARCHIVE" published original-published
"$PY" "$TOOLS/control_original.py" "$ARCHIVE" factorial original-factorial
"$PY" "$TOOLS/control_original.py" "$ARCHIVE" fixed-step original-fixed-step
for run in a b; do
  PYTHONHASHSEED=0 PYTHONNOUSERSITE=1 "$PY" "$TOOLS/control_original.py" "$ARCHIVE" factorial "original-fixed-$run"
done
for n in 1 2 3; do
  "$PY" "$TOOLS/control_original.py" "$ARCHIVE" published "short-original-$n" --retained-control "$n"
done

java -jar "$JAR" sccoda fit --python "$PY" --counts original-published/counts.tsv \
  --covariates original-published/covariates.tsv --formula x_0 --reference 4 \
  --seed 54 --out packaged-published

java -jar "$JAR" sccoda fit --python "$PY" --counts original-factorial/counts.tsv \
  --covariates original-factorial/covariates.tsv --formula 'Condition * Batch' \
  --baseline Condition=Control --baseline Batch=one --seed 71 --draws 1200 \
  --burnin 300 --leapfrog 7 --fdr .2 --out packaged-factorial

java -jar "$JAR" sccoda fit --python "$PY" --counts original-published/counts.tsv \
  --covariates original-published/covariates.tsv --formula x_0 --reference 4 \
  --seed 54 --draws 4 --burnin 3 --leapfrog 1 --fdr 1 --reference-absence 0 --out packaged-short
java -jar "$JAR" sccoda fit --python "$PY" --counts original-fixed-step/counts.tsv \
  --covariates original-fixed-step/covariates.tsv --formula x_0 --reference 4 \
  --seed 54 --draws 2500 --burnin 500 --leapfrog 10 --adapt-steps 0 --step-size .002 \
  --out packaged-fixed-step
"$PY" "$TOOLS/compare_fits.py" "$JAR" . --archive "$ARCHIVE" > fit-comparison.json
~~~

Only aggregate numerical comparisons and provenance are published. The two fitted user studies have separate study records.
