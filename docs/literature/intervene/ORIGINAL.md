# Original Intervene 0.6.5 qualification

The reference implementation comes from the authors’ BSD release tag `623caefec8cdcf329c390e1d3b718a2c76c30f15`. The Biocontainers release image supplies the original dependencies. The complete Linux amd64 image comprises 33,270 filesystem entries and 171 Conda package records. The author source tree comprises 87 files. The image includes Python 3.7.8, pybedtools 0.8.1, BEDTools 2.29.2, R 4.0.3, UpSetR 1.4.0, ggplot2 3.3.2 and Matplotlib 3.3.3. [Author release and license](https://github.com/asntech/intervene/tree/623caefec8cdcf329c390e1d3b718a2c76c30f15) · [Complete pinned runtime](RUNTIME.json)

The versioned image is `quay.io/biocontainers/intervene:0.6.5--pyh3252c3a_1`, with manifest SHA-256 `936817596f2e8cec901c264c7178adec98f96c17b9b1f8bde62d07bf2ba7e0df`. Its installed Python source matches the authors’ PyPI 0.6.5 distribution after accounting for the CLI interpreter line. The Git tag differs in quotation of the citation text and the historic Shiny hyperlink preceding the UpSet expression. The final expression line is compared independently. The complete qualification runs the unmodified tag in the original image. [Distribution identity checks](RELEASES.json) · [PyPI 0.6.5](https://pypi.org/project/intervene/0.6.5/)

## Install or verify

The research runtime needs a compatible Linux x86-64 host with permission to run PRoot. Installation uses ordinary user permissions. Run the commands from a repository checkout with Python 3.12, `curl` and `dpkg-deb`. The preparer verifies the original tag archive, OCI manifest, image configuration, every layer and the pinned PRoot/umoci packages. The tag and the Bioconda edition have separate launchers. Local installation and downloads are explicit choices.

```sh
tool=tools/literature/intervene
prefix=/private/intervene/0.6.5
python3 "$tool/original_setup.py" --prefix "$prefix" --cache /private/intervene-cache \
  --allow-install --allow-download --expected docs/literature/intervene/RUNTIME.json \
  --out /private/intervene-setup.json
"$prefix/bin/intervene-tag" --version
"$prefix/bin/intervene" --version
python3 "$tool/original_setup.py" --verify --prefix "$prefix" \
  --expected docs/literature/intervene/RUNTIME.json --out /private/intervene-verification.json
```

An existing verified cache supports offline installation by omitting `--allow-download`. An existing compatible set of exact Debian helper binaries can be reused with `--support-from` pointing to its installation root. Two fresh extraction paths produced identical complete source, package and filesystem inventories. A preliminary interpreter probe regenerated three Python bytecode caches. The final launcher disables bytecode writes. Each of the three files was restored from its verified OCI layer, compared with the independent clean install, and covered by the complete inventory check before the final scientific controls.

## What was compared

For each combination the original program selects the first included set, filters its complete records by overlapping every other included set, then excludes records overlapping any excluded set. The comparison verifies every mask, source ordering, duplicated records and complete output bytes. A feature may pass through overlaps with distinct parts of a long interval. The expected output counts follow the original record-selection rule.

The paper-data cases run both native and original Venn and UpSet commands. The P046 runs use the paper's set order and figure settings. The P013 primary author summit files and the secondary same-factor OCT4 conditions are separate inputs. Additional cases cover repeated and bridging records, zero-length intervals away from chromosome start, reversed input order, all Venn geometries from two through six sets, seven- and eight-set UpSet displays, minimum save counts, zero values, degree ordering and tied bars. The eight-set fixture validates software behavior for the P169 panel size. The study’s controlled-access cell-line peak coordinates remain unavailable. [Original versus Java results](ORIGINAL-COMPARISON.json) · [P013 inputs and limits](P013.md) · [P046 inputs](P046.md)

Each output figure must render as a nonblank single-page PDF. The numerical checks read every original Venn count annotation, the original UpSet expression, the actual UpSetR ordering and the original PDF's set-label positions. Separate native SVG exports expose every Venn numeric label and the selected UpSet bar labels, column order, highlighted matrix points and displayed set-row order. Page dimensions, colors and font rendering are recorded or governed by each renderer. Pixel identity is outside the scientific comparison.

With the same inputs restored, the following runs the full qualification. PyMuPDF 1.26.5 is a verification dependency. The Java command and the scientific launcher run independently.

```sh
PYTHONPATH=/private/pdf-verifier python3 tools/literature/intervene/original_compare.py \
  --runtime /private/intervene/0.6.5 --jar /private/omicsmatic.jar --java /path/to/java \
  --p046 /private/P046-bed3 --primary /private/mm9-windows --secondary /private/mm10-windows \
  --work /private/new-intervene-runs --out /private/ORIGINAL-COMPARISON.json --workers 4
python3 tools/literature/intervene/original_limits.py --runtime /private/intervene/0.6.5 \
  --java /path/to/java --jar /private/omicsmatic.jar --work /private/new-intervene-refusals \
  --out /private/ORIGINAL-LIMITS.json
```

## Warnings and required actions

**SKIP3** during original setup or comparison means a required runtime, dependency, authorized download or compatible host is unavailable. Supply the exact verified software or select a permitted private installation. The native Java commands can run without the Python and R verification environment.

**FAIL2** means setup integrity or an original-versus-native output comparison failed. Keep the output directory, review the affected mask, saved-file hashes, original stderr or plotting diagnostic, and rerun into a fresh location after correcting the named input or dependency. BEDTools 2.29.2 rejects a zero-width record at coordinate zero and space-delimited BED fields. Both programs reject these inputs before producing a complete scientific figure. Zero-width records at positive coordinates are covered separately. [Original failure controls](ORIGINAL-LIMITS.json)
