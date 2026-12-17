# PoSTcode decoding from measured intensities

[To et al., Nature, R021](https://doi.org/10.1038/s41586-024-08189-z) used PoSTcode to assign RNA identities to spatial spots. The [article's methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578895/) report a probability threshold of 0.6, spot size 5, Trackpy percentile 90 and separation 2. This command begins with measured intensities. Upstream imaging, registration, detection, segmentation, assignment of spots to cells and downstream cell filtering remain separate.

**Version warning.** The paper names v1.0. The [public package metadata](https://github.com/milana-gataric/postcode/blob/0f2a4f7f1e463c06984e7eeee4df901f0dc636c9/setup.py) lists 0.1. The adapter runs the unmodified [Gataric et al. decoder](https://github.com/milana-gataric/postcode/blob/0f2a4f7f1e463c06984e7eeee4df901f0dc636c9/source-code/postcode/decoding_functions.py) at commit `0f2a4f7f1e463c06984e7eeee4df901f0dc636c9` under its [MIT license](https://github.com/milana-gataric/postcode/blob/0f2a4f7f1e463c06984e7eeee4df901f0dc636c9/LICENSE). Equivalence to the authors' historical runtime and results on their data remains unverified.

## Inputs

Supply UTF-8 tab-separated files with a header. Preserve field order, give each spot and target a unique identifier and use finite numbers.

* `measurements.tsv` starts with `spot`, `x`, `y` followed by all measured intensity columns in round-major order. For two rounds and three channels the fields are `r1c1`, `r1c2`, `r1c3`, `r2c1`, `r2c2`, `r2c3`. Use at least two channels. Coordinates are carried through unchanged. The adapter reshapes the intensities into the decoder's spot × channel × round order.
* `targets.tsv` starts with `name`, then `r1`, `r2`, and so on. Supply one distinct pattern of one-based channel numbers per target. Leave at least one pattern unused. Reserved names are `spot`, `x`, `y`, `background`, `infeasible` and `nan`.
* `posterior.tsv` starts with `spot`, `x`, `y`, followed by the named targets in order and the final columns `background`, `infeasible` and optionally `nan`. Each score must be in [0, 1] and the sum within 0.00001 of one. The optional column is a binary class indicator for undefined upstream scores.

## Run the original decoder

In an installation environment where downloads are permitted, save [decoding_functions.py](https://raw.githubusercontent.com/milana-gataric/postcode/0f2a4f7f1e463c06984e7eeee4df901f0dc636c9/source-code/postcode/decoding_functions.py) without changing its line endings in a new directory named `model`. The required SHA-256 is `58afae7b8954cd62aa7ac126e31b95b438ca3fcc5e65eb4e1a979362dc9dce48`. Set up an isolated interpreter with [the tested package versions](postcode/requirements.txt). The following example uses Windows paths from the project root. On Unix use `model/runtime/bin/python` for the environment interpreter.

```text
python3.13 -m venv model/runtime
model/runtime/Scripts/python.exe -m pip install -r docs/literature/postcode/requirements.txt
java -jar omicsmatic.jar postcode decode --spots measurements.tsv --codebook targets.tsv --decoder model/decoding_functions.py --python model/runtime/Scripts/python.exe --out decoded --no-config --no-log
```

Use a new output directory. The original Pyro model runs on CPU with seed 1, 60 optimization steps and a maximum batch size of 15,000. Use `--seed` to change the initialization and `--timeout` to change the time limit in seconds (default 3,600). The fit uses spots strictly below the 99.95th percentile for every measurement. At least two training rows and nonconstant values for every measurement are required. The fitted model scores all rows. Upstream defaults include a modified background prior and 0.05 prior mass for the remaining patterns. **Check available memory first.** The decoder enumerates all channel combinations. For C channels and R rounds it can allocate a score array with approximately C^R columns per spot.

Inspect `fit.tsv` (iteration and loss), `normalization.tsv` (per-measurement log offset, mean and standard deviation), `runtime.tsv` (versions and sizes), `model.log` and `WARNINGS.md`. A completed run does not establish convergence. The original source can emit a PyTorch deprecation warning about the default tensor type.

## Apply a threshold in Java

```text
java -jar omicsmatic.jar postcode call --posterior decoded/posterior.tsv --threshold 0.9 --out stricter --no-config --no-log
```

Both commands write `calls.tsv` with each spot, coordinates, winning class, probability, status and acceptance flag. Java retains the first maximum in column order. Following the [upstream notebook](https://github.com/milana-gataric/postcode/blob/0f2a4f7f1e463c06984e7eeee4df901f0dc636c9/notebooks/example_iss_tile.ipynb), a named target must **exceed** the threshold (default 0.6). A tie with the cutoff gets `below_or_equal`. Background, infeasible and undefined classes remain visible and are always rejected. The `call` operation requires only Java and a posterior table.

**SKIP3** means a required file, executable or import is unavailable. Restore the indicated prerequisite or use a compatible environment where installation is permitted. **FAIL2** indicates invalid data, a mismatched decoder, a timeout or another model error. Read stderr, `analysis-status.json` and `WARNINGS.md`, check the table headers, channel patterns, decoder checksum and model diagnostics, then retry with a new output directory. Neither condition publishes partial scores.

## Verify the packaged command

With Python 3.11 or newer, supply the actual Java executable path, packaged JAR, source directory from the setup above and a new JSON path. If the virtual environment is elsewhere, pass its interpreter via `--python`.

```text
python docs/literature/postcode/verify.py --java /path/to/java --jar omicsmatic.jar --source model --out postcode-check.json
```

The deterministic fixture uses 384 synthetic spots, four abstract targets, three channels and three rounds. The verifier runs the original function independently on the intensity array, compares all 2,304 posterior scores, 27 normalization constants and 60 losses, and checks calls against the original display helper at thresholds of 0.6 and 0.9. It checks missing Python and duplicate patterns separately. The tested CPU run (Python 3.13.13, PyTorch 2.7.1+cu128, Pyro 1.9.1) used 375 spots for fitting and accepted 276 and 260 spots at the respective cutoffs. The report records the package and source hashes. These counts describe the synthetic fixture only.
