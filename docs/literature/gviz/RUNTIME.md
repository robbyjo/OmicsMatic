# Original Gviz runtimes

P153 reports Gviz 1.46.1 with GenomicInteractions 1.36.0. P227 reports Gviz 1.38.4. P175 names Gviz and leaves the version unspecified. The two private libraries restore the original Bioconductor source packages under their cited editions. The checks ran with R 4.6.2 and its installed dependencies. The papers’ complete historical R environments were unavailable. [Paper roles](../p153-code-availability/README.md) · [Gviz 1.46.1 release](https://bioconductor.org/packages/3.18/bioc/html/Gviz.html) · [Gviz 1.38.4 release](https://bioconductor.org/packages/3.14/bioc/html/Gviz.html)

| Private library | Exact release packages | Source identity |
| --- | --- | --- |
| 1.38.4 | Gviz 1.38.4 | Bioconductor 3.14, source commit `6cde2b9` |
| 1.46.1 | Gviz 1.46.1, GenomicInteractions 1.36.0 and InteractionSet 1.30.0 | Bioconductor 3.18, Gviz source commit `ef98aa8` |

Gviz is distributed under Artistic-2.0. GenomicInteractions and InteractionSet are distributed under GPL-3. The four authentic package archives include the human Gviz alignment files and indexes, BigWig, GTF, CpG annotations and gene model used in the example figures. Each has a URL, full SHA-256, byte size, GCS generation and restore command. [Reference receipt](REFERENCE-GCS.json)

From the project root, restore the four archives from the reference receipt, or download them directly. Then install each needed version into a separate user directory.

```sh
python3 -B tools/literature/gviz/references.py sources
for v in 1.38.4 1.46.1; do
  python3 -B tools/literature/gviz/setup_runtime.py --version "$v" --install --sources sources
  python3 -B tools/literature/gviz/setup_runtime.py --version "$v"
done
```

The verifier checks the original package versions and load locations and asks the original R functions to render a PNG. The project wrapper for an existing installation is `$HOME/.local/opt/omicsmatic/gviz/<version>/bin/Rscript`. Pass this path to `gviz render --rscript`. The 1.46.1 wrapper also verifies both interaction packages. Setup requires a working R installation with the release’s declared R dependencies, the compilation tools needed by InteractionSet, and Cairo graphics support. The installation builds into a temporary private library and publishes it after the plot succeeds.

**SKIP3** means Rscript or the requested installation could not be found. Select the matching wrapper or restore and install the archived version. **FAIL2** identifies an archive integrity error, missing build dependency, unusable graphics device or failed smoke plot. Inspect the named package error or graphics diagnostic, install the dependency locally as permitted, and rerun in a new installation directory. The variant-specific and assay-specific qualifications are documented in the [original software comparison](ORIGINAL.md).
