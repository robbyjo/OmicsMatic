# Conda environments for nf-core/hic 2.1.0

The 30 process aliases in this workflow share 19 distinct Conda recipes. The recipe table gives the exact module path, original direct package requirements and alias for each process. It covers the Bowtie2 trimmed-read import alias as well as the separate DNase and restriction-fragment modules. Those two modules declare the same dependencies with different whitespace. [Pinned release](https://github.com/nf-core/hic/tree/fe4ac656317d24c37e81e7940a526ed9ea812f8e) · [Process recipes](../../../src/main/resources/org/jlinalg/omics/nfcore-hic210/RECIPES.json)

## Restore the checked builds

Use an x86_64 Linux host and a Conda installation that provides both `bin/conda` and `bin/activate`. From the OmicsMatic checkout, select a permanent, private installation directory and a separate, disposable cache. On the validation host Conda 4.7.10 lives at `/opt/anaconda`.

```sh
runtime="$HOME/.local/opt/omicsmatic/nfcore-hic/2.1.0/conda-verified"
cache="$(mktemp -d)"
python3 -B src/main/resources/org/jlinalg/omics/nfcore-hic210/install_conda.py \
  --prefix "$runtime" --cache "$cache" --conda-home /opt/anaconda \
  --lock docs/literature/nfcore-hic210-conda/package-lock.json.gz
```

The preparer downloads and verifies the official micromamba 2.3.3 Linux executable. An existing byte-identical binary can be supplied with `--solver`. The lock records the original direct specifications and hashes for every resolved archive. A completed installation writes `environments.json` under the permanent prefix. The manifest includes the installation-specific package metadata hashes, exact prefixes, and the Conda executable and activation-script fingerprints used by Nextflow 22.10.6. Leave the permanent installation in place for as long as an analysis refers to it. [Installer](../../../src/main/resources/org/jlinalg/omics/nfcore-hic210/install_conda.py) · [Portable package lock](package-lock.json.gz)

## Dependency failures and recovery

**Cooler 0.8.11 and MultiQC 1.14 can fail at startup after a successful unpinned dependency solve.** Cooler imported the removed pandas function `is_categorical`. MultiQC imported the removed setuptools module `pkg_resources`. The portable lock restores Cooler with pandas 1.2.3 and MultiQC with setuptools 65.6.3. Their complete package sets came from the original workflow image metadata. HiCExplorer uses its original image's Python 3.9.7 and NumPy 1.21.4. The three primary package builds in those images recorded local build-machine URLs. Their corresponding public Bioconda downloads matched the original SHA-256 digests. [Published image pins](../../../src/main/resources/org/jlinalg/omics/nfcore-hic210/IMAGES.json)

**SKIP3 (exit 3)** identifies an unavailable platform, executable, package, or working activation. Inspect the per-recipe log in the specified cache and rerun with the checked lock. An interrupted prefix should be inspected before choosing a fresh permanent directory. **FAIL2 (exit 2)** identifies an invalid recipe set, a mismatch with the lock, or changed package metadata. Restore the two original setup resources and the package lock, and use a fresh prefix if the installed files changed. The setup tests actual Cooler, MultiQC, Cooltools and HiCExplorer startup before admitting environments.
