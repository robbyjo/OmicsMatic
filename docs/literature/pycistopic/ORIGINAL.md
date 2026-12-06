# Original pycisTopic comparisons

The private validation runtime uses pycisTopic 2.0a0 commit `dca4bb6bc03ae1fba651075334bb19324331e4e8`, the source recorded for this project's approved SCENIC+ dependency. P094 reports 2.0a0. P008 specifies the MALLET backend and a 150-iteration, seed-555 candidate grid. Its MALLET release was not reported. The validation uses the original UMass MALLET 2.0.8 release, the original Ray/lda backend, and pySCENIC `d2309fed83759a0e66e0a995ef3d2f40bf4d6c1a` for AUCell thresholds. [Runtime receipt](RUNTIME.json) · [pycisTopic source](https://github.com/aertslab/pycisTopic/tree/dca4bb6bc03ae1fba651075334bb19324331e4e8) · [Previous runtime source selection](../HANDOVER_SCENICPLUS_2026-11-23.md) · [UMass MALLET distribution](https://mallet.cs.umass.edu/dist/mallet-2.0.8.tar.gz)

## Restore the private runtime

The pinned upstream pycisTopic package carries VIB's academic noncommercial SCENIC+ agreement. The project uses an unmodified, private internal academic installation. Keep the vendor source, archives and private installation within the permitted institution. Follow the original acknowledgement terms for publications. The BSD or GPL license of another component does not change these terms. [VIB agreement](https://github.com/aertslab/pycisTopic/blob/dca4bb6bc03ae1fba651075334bb19324331e4e8/LICENSE.txt)

The installer requires Linux x86-64, Git, CPython 3.11 with venv and pip, and a Java runtime for MALLET. The qualified host used the retained MultiQC 1.14 environment's Python 3.11.0 as its base, a separate pycisTopic environment, NumPy 1.26.4, pandas 1.5.0, SciPy 1.12.0, Ray 2.9.3, lda 3.0.0 and Java 11 for MALLET. It checks the 61 other locked distributions, original scientific module hashes, upstream license and MALLET executable and JARs. The captured dependencies support fitting, binarization and summit consensus. Optional pseudobulk and notebook dependencies require separate setup. [Installer](../../../tools/literature/pycistopic/original_setup.py) · [Package URLs and hashes](../../../tools/literature/pycistopic/original-lock.json)

```sh
base="$HOME/.local/opt/omicsmatic/nfcore-hic/2.1.0/conda-v3/envs/multiqc-1.14/bin/python"
runtime="$HOME/.local/opt/omicsmatic/pycistopic/2.0a0"
cache="$PWD/pycistopic-private-downloads"
java11=/usr/lib/jvm/java-11-openjdk-amd64/bin/java
python3 tools/literature/pycistopic/original_setup.py --base-python "$base" \
  --prefix "$runtime" --cache "$cache" --java "$java11"
python3 tools/literature/pycistopic/original_setup.py --verify \
  --prefix "$runtime" --cache "$cache" --java "$java11"
```

**SKIP3 — runtime unavailable.** Supply a working private interpreter, the matching unmodified package and a permitted MALLET executable for the MALLET backend. When running OmicsMatic itself, select Java 21. The original MALLET shell script resolves its own `java` from PATH. **FAIL2 — integrity mismatch or failed calculation.** Restore the flagged package from the pinned URL and digest, or correct the reported input and rerun in a fresh output directory. A checksum or incomplete model failure yields no scientific result.

## Fitting controls

An independent seeded accessibility fixture contains 50 named input regions, 36 cells, integer fragment counts and two regions with zero fragments. The control compares K = 2 and 3 with one worker, 35 iterations, seed 555 and an accessibility threshold of two. For each backend, the packaged analysis reproduced all 420 entries of the original topic–region and cell–topic probability matrices and all eight candidate metric values. Maximum absolute difference was zero. All 50 source BED names, coordinates, original row numbers and retained flags matched, including two dropped regions. The metrics are Arun 2010, Cao Juan 2009, Mimno 2011 and log likelihood. [Original driver](../../../tools/literature/pycistopic/original_fit.py) · [Measured fitting results](ORIGINAL-FITTING.json)

## Topic selection controls

The regional input contains three region-weight columns. The cell input transposes the original topic-by-cell representation into the tabular feature-by-topic format. The original optionally smooths each feature across topics, rescales each topic to its observed minimum and maximum for thresholding, then returns selected feature scores on the pre-rescaling scale. The selection rule is strictly above the cutoff. Under top-N, ties at the next ranked value may reduce the number of selected features. A requested N of zero selects none. Otsu, Yen and Li use the normalized topic histogram. For Li the original evaluates a grid of cutoff candidates, scoring each using the two classes' binned moments. Empty histogram bins can create ties whose outcome depends on floating-point summation order.

The direct comparison reads the cutoffs from the original program's plotting output and checks every selected identifier and numerical score. Across 21 cases and 63 thresholds, all feature sets and 560 selected scores matched. The largest absolute deviations were 1.12 × 10⁻¹⁶ for a threshold and 8.89 × 10⁻¹⁶ for a score. Cases include cell and region score tables, smoothing enabled and disabled, ties, zero and final valid rank, and alternate histogram bin counts. Six packaged upstream-dispatch cases also matched all 113 original scores exactly, including region and cell AUCell and the study choices of Otsu and Li. [Native comparison driver](../../../tools/literature/pycistopic/original_binarization.py) · [Native threshold results](ORIGINAL-BINARIZATION.json) · [Upstream dispatch comparison](ORIGINAL-UPSTREAM-BINARIZATION.json)

For a fresh numerical comparison, run the three test scripts with the pinned private interpreter. The fit driver takes `inputs`, `original` for each backend, then `compare`. Both binarization drivers take `original` followed by `compare`. Each creates a new output directory. Set `OMICSMATIC_JAVA` to the Java 21 executable and prepend the chosen Java 11 directory to PATH when comparing fits. For native binarization, run with Java 21 on PATH. [Upstream dispatch driver](../../../tools/literature/pycistopic/original_adapter.py)
