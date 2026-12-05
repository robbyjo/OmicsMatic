# Installing and checking the MSstats R runtime

The `msstats dda` command uses original Bioconductor MSstats 4.8.7 and MSstatsConvert 1.10.5. The Java `msstats compare-native` operation accepts protein-run summaries directly and runs without R. P032 also used artMS 1.18.0 to call MSstats. Repeating that study requires its feature intensities, contrast definitions and artMS settings. [CLI guide](WORKFLOW.md) · [P032 data audit](P032.md)

## Check an existing R installation

Run from the project root. The helper checks that the two exact packages load, reports the resolved paths and dependency versions, and opens the released six-protein benchmark. The authorized Linux host uses `/usr/bin/Rscript` and a private R library under the current user's home directory.

```sh
python3 tools/literature/msstats/setup_runtime.py check \
  --rscript /usr/bin/Rscript --library "$HOME/.local/opt/omicsmatic/msstats/4.8.7/library"
```

Use the same executable and library with the CLI's `--rscript` and `--r-library` options. On the qualified host the interpreter was R 4.6.2. Both an existing library and a separately installed library reproduced the complete original benchmark tables, including all 180 contrast rows and 214 protein-run rows across two normalization settings. [Runtime versions and checksum comparison](RUNTIME.json) · [Fold changes and technical uncertainty](SPIKEIN.md)

## Install into a private library

Use an environment where R, development headers, a C/C++ compiler and make are available. Building missing numerical dependencies may also require Fortran, BLAS, LAPACK and system development libraries. The helper builds four SHA-256-pinned source archives in a temporary directory and moves the checked library into place after all packages load. It uses already available R dependencies by default. Pass `--install-dependencies` to let BiocManager install missing dependencies into the new private library. [Installation helper](../../../tools/literature/msstats/setup_runtime.py)

```sh
python3 tools/literature/msstats/setup_runtime.py install --install-dependencies
python3 tools/literature/msstats/setup_runtime.py check
```

| Package | Release | Original archive |
| --- | --- | --- |
| MSstats | 4.8.7 | [Bioconductor 3.17](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/MSstats_4.8.7.tar.gz) |
| MSstatsConvert | 1.10.5 | [Bioconductor 3.17](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/MSstatsConvert_1.10.5.tar.gz) |
| marray | 1.78.0 | [Bioconductor 3.17](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/marray_1.78.0.tar.gz) |
| log4r | 0.4.3 | [CRAN archive](https://cran.r-project.org/src/contrib/Archive/log4r/log4r_0.4.3.tar.gz) |

For offline installation, place these four original files in one directory, make the R dependency libraries available locally, and run `python3 tools/literature/msstats/setup_runtime.py install --archives /path/to/archives`. The generation-pinned GCS copy of MSstats 4.8.7 includes the original spike-in data. [Archive restore command and hashes](SPIKEIN-REFERENCE.json)

## Warnings and recovery

- **SKIPPED, exit 3.** If R is absent, point `--rscript` to an installed executable. For missing R packages or an unwritable destination, restore the dependencies or use a new writable `--library` directory. When installation is disallowed and a matching installation is unavailable, skip `msstats dda`. Existing compatible protein-run summaries can still be analyzed by the documented native operation. [CLI usage](WORKFLOW.md)
- **ERROR, exit 2.** A source archive failed its checksum. Restore the exact release and rerun the installer. The checker reports a version mismatch as an unavailable runtime and lists the required and detected versions.
- **Existing library with conflicting packages.** Run `check` to inspect the loaded versions. To install the pinned sources alongside existing software, specify a new, previously unused path with `--library`. An existing incompatible library is preserved. [Verified failure cases](RUNTIME.json)
