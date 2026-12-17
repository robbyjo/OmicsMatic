# PyClone-VI for serial tumor samples (R005)

[The Nature Genetics study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549044/) used PyClone-VI 0.1.2 with default parameters on HMF and GLASS single-nucleotide variants from multiple time points. The authors supplied copy number and purity and excluded sex chromosomes. See Methods, “Estimating cancer cell fractions of mutations.”

This command starts with an annotated table for **one person**. Supply a separate file per patient. It cannot establish whether sample IDs belong to the same person. It does not call mutations, estimate copy numbers or infer purity. The check below uses synthetic data only.

## Run

```sh
java -jar omicsmatic.jar pyclone-vi prepare --input snvs.tsv --out review
java -jar omicsmatic.jar pyclone-vi fit --input snvs.tsv --python /path/to/venv/bin/python --seed 42 --out model
```

Use the original tab-separated file for both calls. A row must identify one mutation and one sample. Include all time points and use consistent IDs across samples.

| Column | Value |
| --- | --- |
| chromosome | Human 1–22, X or Y, with optional chr prefix |
| mutation_id, sample_id | Nonblank text. Use distinct prefixes such as mut12 and time2 to prevent numeric coercion. Avoid pandas missing-value tokens such as NA. |
| ref_counts, alt_counts | Nonnegative integer read counts. Zero depth is retained and flagged. |
| major_cn, minor_cn | Nonnegative integer tumor copy numbers, major at least minor |
| normal_cn | Positive integer normal copy number |
| tumour_content | One purity per sample, greater than 0 and at most 1 |
| error_rate | Optional per-observation rate above 0 and below 0.5. The default is 0.001. |

Java writes `input.tsv` and `excluded.tsv`. Review exclusions before fitting. A mutation on X/Y, absent from any sample, or with zero major copy number in any sample is excluded in full. The adapter requires at least two samples and preserves the original sample set even if one sample has no usable rows. A missing row cannot be treated as zero alternate reads.

## Runtime

Install [these pinned dependencies](pyclone-vi/requirements.txt) once in an isolated environment if installation is allowed. With CPython 3.11 on Windows, run

```powershell
py -3.11 -m venv env
env\Scripts\python.exe -m pip install -r docs/literature/pyclone-vi/requirements.txt
```

Supply that executable to `--python`. The [upstream 0.1.2 source](https://github.com/Roth-Lab/pyclone-vi/tree/6607ea19d26095455f4dfee49d9e441954555270) declares 0.1.1 in setup.py. The adapter checks all seven Python module hashes after CRLF normalization. The release uses the removed NumPy alias `np.float`, so this integration requires NumPy 1.23.5. Windows NumPy 1.x creates 32-bit integer arrays where the upstream Numba class requires 64-bit arrays. On Windows the adapter sets `NUMBA_DISABLE_JIT=1` in the child, running the original Python code without JIT compilation. Large fits can take longer. Increase `--timeout` from 1800 seconds if required.

The adapter calls `run.fit` and `run.write_results_file` at upstream defaults including binomial likelihood, 10 candidate clusters, a 100-point grid and one restart. Initialization is random unless you specify `--seed` (0–2147483647). The seed above is a verifier choice. The paper did not give a seed.

In `results.tsv` each retained mutation/sample has a cluster ID, the assigned cluster's mean cancer cell fraction and posterior standard deviation, and the mutation's assignment probability. Values use upstream four-decimal rounding. Use `fit.h5` for full precision and inspect `stats/elbo` if flagged. Keep all outputs private where applicable, including `fit.log`, the normalized input and sample IDs. `versions.txt` records the runtime.

**SKIP3** means the input, executable or pinned dependencies are unavailable. Restore them where permitted, or keep the analysis skipped. **FAIL2** means invalid data, option or fit. Check the console, `WARNINGS.md` and `analysis-status.json`, correct the indicated issue and use a new output directory. Failed and skipped fits publish no model or fractions.

## Reference check

```sh
python docs/literature/pyclone-vi/verify.py --java /path/to/java --jar omicsmatic.jar --python /path/to/venv/bin/python --work new-check --receipt new-check.json
```

The [verifier](pyclone-vi/verify.py) generates 18 synthetic mutations at three time points, adds four exclusion cases and independently constructs an upstream input. It runs both original Click commands at seed 42 and compares all 54 result rows, nine HDF5 datasets including the full posterior and ELBO history, and posterior normalization. It also tests duplicate records, unsafe IDs and an unavailable executable. This checks software agreement only. The study cohorts were not accessed.
