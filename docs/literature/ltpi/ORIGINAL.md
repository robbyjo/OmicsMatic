# Original LTPI 1.0

The three `ltpi` original operations execute the five Python source files in the article's Zenodo deposit. The source files and released example data match Git commit `e12c6ffd3fd447c34643485395babdc0db564619`. The authors licensed LTPI under MIT and supplied an unversioned numerical environment. The tested implementation uses CPython 3.12.3, NumPy 1.26.4, SciPy 1.13.1, pandas 2.2.3, numba 0.60.0 and scikit-learn 1.5.2. LTPI estimates genetic liability for research. Its output is on a liability or rank-normal scale. [Study software deposit](https://doi.org/10.5281/zenodo.14531633) · [Git source](https://github.com/cuelee/LTPI/tree/e12c6ffd3fd447c34643485395babdc0db564619) · [P147](https://doi.org/10.1038/s41588-025-02370-4)

## Install

Run the installer with Linux x86_64 CPython 3.12 and pip 22.3 or newer. Use a new directory. The installer authenticates every wheel and the source ZIP, probes the five numerical packages and runs the original help command.

```sh
python3.12 tools/literature/ltpi/runtime_install.py --prefix "$PWD/ltpi-1.0" --download
export LTPI_SOURCE_DIR="$PWD/ltpi-1.0/source"
export LTPI_PYTHON="$PWD/ltpi-1.0/py/bin/python"
```

For an offline install, restore the source and wheel bundle using their exact-generation commands in ORIGINAL-REFERENCES.json, then use the following command. The manifest includes each PyPI distribution URL and checksum. A personal environment can be selected with `--python PATH --source-dir DIR`. The driver verifies the five production source checksums before executing them and reports the numerical versions actually loaded.

```sh
python3.12 tools/literature/ltpi/runtime_install.py --prefix "$PWD/ltpi-offline" \
  --references docs/literature/ltpi/ORIGINAL-REFERENCES.json \
  --source-archive LTPI-main.zip --wheel-bundle cpython312-linux-x86_64-wheels.zip
```

## Run the three published examples

Start with the example directory installed alongside LTPI.py. `omicsmatic` denotes the ordinary packaged CLI. `--out` creates a new output directory for each analysis.

```sh
e="$LTPI_SOURCE_DIR/example"
omicsmatic ltpi binary-original --bin "$e/binput.txt" --prevalence "$e/prevalence.txt" \
  --gencov "$e/genetic_covariance_bin.txt" --pi trait_A --seed 143 --out binary
omicsmatic ltpi quantitative-original --con "$e/qinput.txt" \
  --gencov "$e/genetic_covariance_con.txt" --bout binary/result --pi trait_A --out quantitative
omicsmatic ltpi select-original --gencov "$e/genetic_covariance_bin.txt" --pi trait_C --out selected
```

- Binary input has one unique `IID` per row and trait-named columns with 0, 1 or missing. The release accepts `X` and pandas missing entries, including empty fields. The first included `TID` in the `TID prev` prevalence file is the target. Each nonmissing prevalence is between zero and one. The release orders traits using this file even when the binary phenotype columns have a different order.
- Covariance files have a tab-separated column header followed by a square numeric array. The row order is implicit and must match the header. With no `--envcov`, the release uses a diagonal matrix with entries equal to one minus each genetic variance. `--shrink G|E|B` and `--shrink-target` request the original binary covariance routine. In the archived release, its utility calls an unimported iterated_covariance_optimization function, raising NameError when shrinkage is attempted. The wrapper returns exit 2 with this original error. To analyze a separately regularized covariance, provide that matrix as an input and omit the shrinkage flag; record how the matrix was obtained. Inspect the original log for the condition numbers and source warnings.
- The binary GHK simulation uses 50,000 draws by default. `--nsample` controls the multiple-trait case. The single-trait branch uses its own hard-coded one million draws. The wrapper sets NumPy's and Python's global seeds before entering the original script, defaulting to zero. The released CLI itself has no seed option. Scores can vary across seeds and numerical environments.
- Quantitative input has unique `IID` rows and auxiliary numeric traits. Its genetic covariance starts with the target, followed by the named auxiliaries. Supply binary output from the **same target**, including both prefix files. The original binary files store scores and configuration keys, so an external prefix alone cannot establish the target name. The quantitative reader drops rows missing every auxiliary. It matches retained IDs to the binary sample file and uses the observed auxiliaries for each person. The released refinement computes a conditional mean by matrix inversion.
- Set `--pi` on a fit to check the target implied by the input order. Standalone selection uses `--pi` directly. Both fits also accept `--pick`. The implementation sets the maximum number of auxiliaries to `Q - 1` and caps it at the available count. `--r2` controls the incremental R² threshold. A genuine target-only selection returns the single target in `selected-traits.tsv`; upstream omits its raw R² and shrinkage tables in that case.
- Scores are in `ltpi_scores.tsv` and the original `result.ltpi_scores.gz`. Binary `result.config_summary` includes configuration-specific genetic liability estimates and G_SE. `--rint` preserves original stage-specific column names and the source's tied-rank transformation. ATSA writes `result.selected_traits`, `result.shrinkage_value` and `result.r2_summary` when it selects an auxiliary. Study-parameter choices and reference distributions must be assessed separately for other cohorts.

## Diagnostics and controls

Read `settings.tsv`, `result.log`, `original.log`, the output manifest and `WARNINGS.md`. Exit 3 identifies an unavailable Python, dependency or release source. Restore the two authenticated archives or point the CLI to a compatible installation. Exit 2 identifies input and analysis failures including mismatched targets, nonexistent binary prefix files, duplicated IDs, unknown categorical codes and invalid covariance dimensions. For a timeout, check the log and increase `--timeout-seconds` if the input is appropriate. The source reports per-configuration estimates, and individual output files contain subject identifiers. Keep these results in the analysis workspace.

The reproducible verifier launches the actual archived script in a separate process, then compares the full payloads of every scientific output against a fresh packaged run. The comparison reads decompressed gzip content so header timestamps do not influence it. The demonstration uses the authors’ illustrative seven-person binary and four-person quantitative inputs. The three original examples, both rank transformations and eight diagnostic cases passed on the final package. For trait_A alone (prevalence 0.05 and genetic variance 0.5), seeded Monte Carlo means and standard deviations for unaffected, affected and unknown status differed from their analytic Gaussian values by at most 0.00317 and 0.00150, respectively. In this branch, G_SE is the conditional standard deviation of genetic liability. The results were identical for `--nsample 31` and `--nsample 47000`. [Scientific comparison](ORIGINAL-QUALIFICATION.json) · [Analytic moment comparison](ORIGINAL-MOMENTS.json) · [Installer checks](ORIGINAL-INSTALLER.json). [Reference manifest](ORIGINAL-REFERENCES.json) · [Installer](../../../tools/literature/ltpi/runtime_install.py) · [Verification driver](../../../tools/literature/ltpi/runtime_qualify.py)
