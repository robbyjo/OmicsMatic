# Original BEAST2 TreeAnnotator

`treeannotator summarize-original` runs the unmodified Java application by Andrew Rambaut and Alexei J. Drummond on a file of previously sampled trees. The selectable releases are BEAST2 2.6.0 and 2.6.7, the BEAST versions reported with P041 and P002 respectively. Neither paper specifies a separate TreeAnnotator binary version. [BEAST2 2.6.0 source](https://github.com/CompEvol/beast2/blob/0c8adafd01daf237fd0320f643c6a04c08cfa78b/src/beast/app/treeannotator/TreeAnnotator.java) · [BEAST2 2.6.7 source](https://github.com/CompEvol/beast2/blob/4da8b9baa95050aebc76e964bb30cf8247a6c32b/src/beast/app/treeannotator/TreeAnnotator.java) · [Paper evidence](PAPERS.md)

## Install and run

The platform-independent application JARs and their LGPL notices are available in the official BEAST2 distributions. The restore script uses Python 3.11 or later and checks each file against the source lock. With Python, a JVM and an empty local reference directory, run the following from the project root. The qualified Linux JVM was OpenJDK 21.0.13.1. [Release sources and hashes](../../../tools/literature/treeannotator/original_sources.json)

```sh
python3 tools/literature/treeannotator/original_restore.py \
  --refs ./treeannotator-refs --record ./treeannotator-refs.json \
  --install-root "$HOME/.local/opt/omicsmatic/treeannotator"

java -jar "$OMICS_JAR" treeannotator summarize-original \
  --release 2.6.7 --trees ./treeannotator-refs/primate-mtDNA.trees \
  --burnin-percent 10 --heights ca --out ./annotated-primates
```

For an offline install, place the 13 files at their locked paths below `--refs` and add `--offline`. The reference receipt includes the generation-specific restore command and full SHA-256 for every object. The installed runtime consists of `beast.jar` and `COPYING` under each version directory. For a different installation, pass `--beast-jar FILE` or set `TREEANNOTATOR_BEAST_JAR`. Use `--java FILE` to select another JVM. [Reference receipt](ORIGINAL-REFERENCES.json) · [Restore script](../../../tools/literature/treeannotator/original_restore.py)

The default original operation selects the maximum-clade-credibility tree, applies zero percent burn-in, sets common-ancestor heights and uses release 2.6.7. The result is `annotated.tree` in NEXUS format. The manifest records input and runtime checksums. `runtime.log` captures the upstream messages. An unavailable file or release mismatch returns exit 3. Invalid parameters, an empty tree block or an unsuccessful original run return exit 2. Errors include the recovery action in `WARNINGS.md`. Use a new output directory for each run.

## Two historical height differences

On release 2.6.0, requesting `--heights keep` selects common-ancestor heights. Release 2.6.7 preserves the target tree’s original heights. The adapter warns on the affected release.

When release 2.6.0 actually discards at least one sample and computes common-ancestor heights, it includes one zero for each discarded sample in the arrays used to report `CAheight_mean`, `CAheight_median`, `CAheight_95%_HPD` and `CAheight_range`. Its branch-height calculation uses only retained samples. Both behaviors also apply to `keep` on 2.6.0. The historical output is retained verbatim and the result directory carries a warning. Select release 2.6.7 to report these four fields on retained samples. [Independent source calculations](../../../tools/literature/treeannotator/original_clades.py)

For the 1,001-tree primate posterior with 10% burn-in, each release retained 901 trees and produced a root height of 86.195824 from its branches. The 2.6.0 root `CAheight_mean` is 77.584852 and its reported 95% interval is [0, 114.121364]. The 2.6.7 mean is 86.195824 and its interval is [54.088847, 116.941132]. These numbers use the time scale supplied by the tutorial posterior. [Original comparisons](ORIGINAL-COMPARISON.json)

## Comparison inputs

The two publicly released, precomputed Taming the BEAST primate posteriors contain 1,001 and 10,001 sampled trees for 12 taxa. They were distributed under CC BY 4.0 with the Introduction to BEAST2 tutorial. The comparison reads only the published trees. It checks complete original/packaged NEXUS bytes, clade frequencies, MCC scores, height means and medians, and the version-specific root annotations. It also exercises gzip input, a sampled target tree, posterior thresholds, low-memory processing and constructed numeric traits for discrete and bivariate HPD annotations. These are independent software controls. [Tutorial source](https://github.com/Taming-the-BEAST/Introduction-to-BEAST2/tree/5bd82fa6a0dae938934a52b031922a640972b3b0/precooked_runs) · [Comparison code](../../../tools/literature/treeannotator/original_compare.py)

To repeat the complete original comparison, restore the references above and run `python3 tools/literature/treeannotator/original_compare.py --refs ABSOLUTE_REF_DIR --work NEW_ABSOLUTE_WORK_DIR --jar ABSOLUTE_OMICS_JAR --out ABSOLUTE_JSON_PATH`. The verifier checks the successful outputs and requires a diagnostic for each tested missing or invalid input.
