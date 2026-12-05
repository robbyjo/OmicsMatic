# Install or verify VarDictJava 1.8.3

The `vardict call` command runs the MIT-licensed Unix distribution of VarDictJava 1.8.3. The release includes the caller, its four Java dependencies, the R strand-bias and somatic tests, and the Perl VCF converters. The runtime requires Java, Rscript and Perl on the execution host. The reference calibration also uses samtools to index the decompressed FASTA.

Run these commands on Linux from the OmicsMatic source tree. A new installation goes under `$HOME/.local/opt/omicsmatic/vardict/1.8.3`. Add `--home /path/to/1.8.3` to choose another location, then pass that directory to `vardict call --runtime`.

```sh
python3 -B tools/literature/vardict/setup_runtime.py --install --download
python3 -B tools/literature/vardict/setup_runtime.py
```

For an offline installation, first restore the original ZIP using its exact-generation command in the reference receipt. Then run the installer on that local file. [Generation-pinned original references](REFERENCE-GCS.json)

```sh
python3 -B tools/literature/vardict/setup_runtime.py --install --archive VarDict-1.8.3.zip
```

The setup checks all 7,633,969 bytes of the archive against SHA-256 `c1940c1b0308a431879010b52036c02c39ca0f97af04fd56c2f1b6febe75734b`. It verifies each extracted member and tests the released launcher before publishing the installation directory. It also verifies files in an existing installation. OmicsMatic independently checks its ten Unix runtime members before each call. The tested Linux system used OpenJDK 21.0.13.1, Rscript 4.6.2, Perl 5.38.2 and samtools 1.19.2. [Official release](https://github.com/AstraZeneca-NGS/VarDictJava/releases/tag/v1.8.3) · [Pinned MIT license](https://github.com/AstraZeneca-NGS/VarDictJava/blob/a7f4e77a118e6bc8bfb96f57237e3dbeca823ad9/LICENSE)

**Installation warnings.** Exit 3 identifies a missing runtime or prerequisite. Make the named executable available and rerun, or select an existing complete installation. Exit 2 identifies a damaged archive, changed member, invalid installation or failed launcher. Restore the pinned ZIP and install into a new directory. The original converter writes `##source=VarDict_v1.8.2` in VCFs produced by the verified 1.8.3 distribution. Use the archive and member hashes to identify the software release.

The release, reference and upstream fixture files can be checked without cloud access using the source URLs encoded in `references.py`. For a complete software check, follow the [original caller comparison](ORIGINAL.md).
