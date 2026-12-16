# Verify the R046 trajectory comparison

See the [command guide](../../genes2genes.md) for input formats and interpretation. The original Genes2Genes [v0.1.0 release](https://github.com/Teichlab/Genes2Genes/tree/2c4e71a1ff13d23a3ecc986da0c8aa9843fe4efa) has the interface used by the [R046 notebook](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/7_Trajectory_analysis/Genes2Genes_alignment_analysis_RQ1-v2.ipynb#L1501-L1508). The notebook SHA-256 was `966fd8dc1a3e8a38bb1b4df4f74987070fd4ab91f47e63a26bf9b625ede19957`. The adapter checks the installed version and five source hashes, normalizing CRLF first.

## Install in a separate environment

Use the tested CPython 3.11 environment and [version pins](requirements.txt). These pins describe the Windows validation environment. A compiler and Python development headers are needed for the legacy dependency. The published leven 1.0.4 source distribution's pre-generated C++ failed to compile on Python 3.11. Regenerate the extension from the [upstream Cython source](https://github.com/semanticize/leven/tree/0153ef0b1dfec74b9a5f686d91868fa6ff0eb466) when necessary. The validation used MSVC, Cython 0.29.37 and setuptools 74.1.3. The upstream Genes2Genes code was unchanged.

With the environment activated and pip available, run these commands from this folder. Set SCRATCH to an empty directory for source builds. Install only where permitted.

```sh
python -m pip install -r requirements.txt
python -m pip install Cython==0.29.37 setuptools==74.1.3 wheel
git clone https://github.com/semanticize/leven.git "$SCRATCH/leven"
git -C "$SCRATCH/leven" checkout --detach 0153ef0b1dfec74b9a5f686d91868fa6ff0eb466
python -m cython --cplus -3 "$SCRATCH/leven/leven/_levenshtein.pyx"
python -m pip install --no-build-isolation "$SCRATCH/leven"
python -m pip install setuptools==75.8.2
python -m pip install "git+https://github.com/Teichlab/Genes2Genes.git@2c4e71a1ff13d23a3ecc986da0c8aa9843fe4efa"
python -m pip check
```

The Genes2Genes ZIP SHA-256 was `3c1aca861dffdee17694fde7ab713a0e1d128f81ab09f2c13884d89396fbf077`. The validation built leven in a separate interpreter and installed its wheel into the comparison environment. IPython 9 failed to provide a legacy display import. On the Windows test machine a native solver import crashed when OSQP was loaded after OR-Tools. The reference and adapter both preload OSQP. The pinned solver versions and IPython 8 passed the comparison. Do not update this environment in place for an unrelated analysis.

## Run the independent checks

Set CHECKS to this folder, JAVA and PYTHON to the absolute executable paths and JAR to the absolute path of this build's executable JAR. In a new directory with Python assertions enabled run

```sh
mkdir fixture
(cd fixture && "$PYTHON" -I "$CHECKS/reference.py")
"$PYTHON" -I -B "$CHECKS/verify.py" --java "$JAVA" --jar "$JAR" \
  --python "$PYTHON" --fixture fixture --work check --receipt receipt.json
```

The reference constructs synthetic matrices for 135 and 157 cells. Scanpy filters the rare feature, includes a background gene in the denominator, normalizes and logs the two full matrices. The original pooled aligner runs with one worker on AnnData inputs and the study's visualization helper supplies 14 positions per trajectory. The adapter uses the provider's serial aligner on expression tables prepared by Java, with reordered rows and columns and overlapping cell IDs across cohorts. The verifier supplies the real Java OptBinning command's cell and grid outputs.

The checks compare each alignment string, the consensus path, screening flag, similarity, cost, fold change and all 140 fitted trend rows. They require exact path and flag agreement and an absolute tolerance of 1e-8 on the numerical outputs. Missing Python must produce SKIP3. An adaptive cuts file supplied in place of a grid must produce FAIL2. Neither may publish partial alignments.

An initial counts implementation normalized by division followed by multiplication and applied Java log1p. It produced one different tied path with a cost discrepancy around 1e-14. The final implementation divides by the per-cell total scaled to 10,000 and uses NumPy log1p. Keep these operations in this order. On this fixture both modes then matched all five paths, the consensus and all measured values exactly. No study participant measurements were used. These checks cannot establish specific biological results from the paper.
