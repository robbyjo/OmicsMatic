# Locate PLINK in an installed plinkbinr package

**Check the SHA-256 and any warnings before using the reported path.** This command reads the package and hashes the selected file. It never runs PLINK, installs software or changes permissions.

The [TEMR study, P177](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739928/) names plinkbinr in its software list. Its exact package version and call remain unknown. This Java command implements the package's [`get_plink_exe()` lookup](https://github.com/explodecomputer/plinkbinr/blob/fd2a23a7b47fa3f01476af9515e2e49bf366ea76/R/get.R) for a single explicitly selected R library. The comparison establishes lookup behavior only.

## Use

In R, `dirname(find.package("plinkbinr"))` identifies the library containing an installed package. If installation is permitted and needed, install the [pinned snapshot](https://github.com/explodecomputer/plinkbinr/tree/fd2a23a7b47fa3f01476af9515e2e49bf366ea76) into a separate R library. For example, download its [source archive](https://codeload.github.com/explodecomputer/plinkbinr/tar.gz/fd2a23a7b47fa3f01476af9515e2e49bf366ea76) as `plinkbinr.tar.gz`, create `rlib`, then run the following commands.

```sh
R CMD INSTALL --library=rlib plinkbinr.tar.gz
java -jar omicsmatic-0.4.1.jar plinkbinr locate --library rlib --out lookup
```

Replace the example JAR name with your packaged JAR. Use a fresh output directory. For an existing installation, run only the second command with your library path. The input directory must contain `plinkbinr/DESCRIPTION` and the installed `plinkbinr/bin` directory. Raw source archives have a different layout.

Read `lookup/plink.tsv` for the host platform, package version, resolved path, SHA-256 and comparison with the pinned binary. File selection follows the R host names Windows, Darwin and Linux. A checksum match identifies the file contents. It does not establish whether the binary can run on your processor or whether execution is permitted.

| Host | Bundled file | Reference SHA-256 |
| --- | --- | --- |
| Windows | plink_Windows.exe | `a29f76abe1fc61026922116d262373b529b75b4a1333e0e4d543b031454cb647` |
| Darwin | plink_Darwin | `debaa605d05498b40d4fdbb12cde1cdacfd74775a42633bea2c44306ba175c89` |
| Linux | plink_Linux | `6e0c01bec5cb8a0d3d9d089492c545a5cbc4c8122f7b75a3f7523684855085d0` |

## When a run stops or warns

Read `analysis-status.json` and any `WARNINGS.md` before continuing.

- **SKIP3** means the package, the host binary or the required platform support is missing. Select an installed library or install the package only when permitted. Otherwise skip this lookup or supply your own compatible PLINK path directly to the downstream command.
- **FAIL2** indicates an invalid argument, wrong package, malformed metadata or unreadable or empty binary. Check the reported path and retry in a new output directory. Argument and output path errors can appear on the console before any file is created.
- **Completed with warnings** means a path was found. A differing package version or checksum requires a provenance check. For a file without execution permission, use a permitted compatible installation before running any analysis.

## Verification

[The comparison script](plinkbinr/verify.py) reads all three bundled files and compares the lookup on the current host with the installed R package. It also verifies both failure codes and the absence of a result table on failure. Run from the checkout with Python 3 and a trusted isolated package installation.

```sh
python docs/literature/plinkbinr/verify.py --jar omicsmatic-0.4.1.jar --library rlib --out comparison.json
```

The Windows check used R 4.6.1 and plinkbinr 0.0.0.9000 at the commit linked above. R and Java selected the same file, which reported PLINK v1.90b6.10 64-bit (17 June 2019) during separate version verification. The Java tests check the platform naming rules for Linux and macOS. Execution on those two systems remains untested.
