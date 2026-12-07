# Original fineSTRUCTURE commands

The four 4.x stages drive a separately installed fineSTRUCTURE **4.0.1** or **4.1.1** `fs` executable. They address haplotype painting, chromosome combination, population MCMC and tree fitting. The project verifies the selected release from the actual executable’s version banner at startup. The study of Australia reports 4.0.1. The Armenian study reports 4.1.1 for clustering and separately identifies CHROMOPAINTER v2 for painting. The adapter’s paint stage invokes the painter bundled in `fs`. Equivalence with that separately distributed Armenian painter has not been established. [fineSTRUCTURE manual](https://gensoft.pasteur.fr/docs/finestructure/4.1.1/manual.pdf) · [Original source](https://github.com/danjlawson/finestructure4)

Each command takes `--release 4.0.1|4.1.1` and `--out NEW`. Optional `--runtime-dir DIR` selects a directory containing `fs` (Windows `fs.exe`) or `bin/fs`. The default search uses `FINESTRUCTURE_RUNTIME_DIR`, then `~/.local/opt/omicsmatic/finestructure/RELEASE/bin`. The installation must be authorized for the intended use. The source distributions carry noncommercial and indemnification terms. Users obtaining the programs should review the applicable release terms. The adapter records the executable digest and `version.log`. `--timeout-seconds N` bounds a scientific subprocess. [Author software and conditions](https://people.maths.bris.ac.uk/~madjl/finestructure/finestructure.html)

## Standalone ChromoPainterV2 and ChromoCombine

The Armenian study explicitly names standalone ChromoPainterV2. Select `--release chromopainterv2` for that implementation. The author repository’s C file has SHA-256 `f5181e4827f3b9931f881bf13ae632ba7e41c664f7a24dadd079eff4ae7578d3`. Its bytes are identical in the 2021 and 2024 versions checked. The executable is `ChromoPainterv2`. The default installation location is `~/.local/opt/omicsmatic/chromopainterv2/8431f656/bin`. The original source carries CC BY-NC-ND 4.0 terms. [Author source](https://github.com/sahwa/ChromoPainterV2/blob/8431f656c9074459a6c5c51939b3b269887ace69/ChromoPainterv2.c) · [License](https://github.com/sahwa/ChromoPainterV2/blob/8431f656c9074459a6c5c51939b3b269887ace69/LICENCE.txt) · [Original instructions](https://github.com/sahwa/ChromoPainterV2/blob/8431f656c9074459a6c5c51939b3b269887ace69/ChromoPainterv2Instructions.pdf)

```sh
java -jar omicsmatic.jar finestructure paint-original --release chromopainterv2 \
  --phase chr22.phase --ids cohort.ids --recomb chr22.recomb --samples 0 \
  --em-iterations 10 --estimate-ne true --estimate-mutation true --out chr22-em

java -jar omicsmatic.jar finestructure paint-original --release chromopainterv2 \
  --phase chr22.phase --ids cohort.ids --recomb chr22.recomb \
  --populations source-donor-recipient-list.txt --recipient-first 2 --recipient-last 10 \
  --em-iterations 10 --estimate-ne true --estimate-mutation true --samples 3 --out donor-panel

java -jar omicsmatic.jar finestructure combine-original --release chromocombine-0.0.4 \
  --paintings chromosome-prefixes.txt --out calibrated-counts
```

With no population list, the painter receives `-a 0 0` for every individual. `--populations` selects its `-f` donor and recipient list, and `--recipient-first`/`--recipient-last` pass its bounds. Its `-s` is the number of sampled donor paths for each haplotype. The executable initializes the random number generator from the clock and offers no seed switch. For deterministic comparisons of expected chunk counts, probabilities and EM trajectories, set `--samples 0`. With positive sample counts the adapter preserves the sampled paths. The nine output files include plain `paint.samples.out`, `paint.priorprobs.out` and one `paint.EMprobs.out` block per selected recipient. The per-locus gzip file can have no records under the exposed options. EM runs also produce the final painting outputs, including the five matrices used in chromosome combination.

The standalone combiner reads original table headers. Its installed executable is `chromocombine` under `~/.local/opt/omicsmatic/chromocombine/0.0.4/bin`. It combines all five original matrix types and computes a correction factor. In 0.0.4 the last donor value written to each regional chunk-count and squared regional chunk-count row repeats the penultimate donor value. The original computes the correction factor before writing these tables. Use the source paintings when recovering individual regional donor values. `WARNINGS.md` records this behavior. [Original 0.0.4 distribution](https://people.maths.bris.ac.uk/~madjl/finestructure-old/chromocombine-0.0.4.tar.gz)

Both tools lack a version-reporting flag. The adapter checks the actual help banner and executable SHA-256. On another compiler or architecture, an independently built painter can be verified with its pinned `source/ChromoPainterv2.c` and local `ORIGINAL-BUILD.json` containing `source_commit`, `source_sha256` and `executable_sha256`. For standalone ChromoCombine, retain the pinned `chromocombine-0.0.4.tar.gz` and the local `source-provenance.json` with `release`, `source_sha256` and `binary_sha256`. Keep the source and receipt in the installation directory immediately above `bin`. Missing or mismatched source identity gives exit 3. The verified original build and restoration details are in [the original qualification](ORIGINAL.md).

## Standalone 0.0.2

The independently compiled author release 0.0.2 supports three operations. Select `--release 0.0.2` for `mcmc-original`, `tree-original` or `extract-original`. The executable is named `finestructure` and reports its version with `-V`. The default installation path is `~/.local/opt/omicsmatic/finestructure/0.0.2/bin/finestructure`. The original package was compiled without source edits. Its source SHA-256 is `9a3780fd0ad5668324607d7706f46aebc7661f7293d4f925dc90decb39d480f6`. This release has Creative Commons BY-NC-ND 3.0 terms. [Original release](https://people.maths.bris.ac.uk/~madjl/finestructure-old/finestructure-0.0.2.tar.gz) · [Terms](https://creativecommons.org/licenses/by-nc-nd/3.0/)

```sh
java -jar omicsmatic.jar finestructure extract-original --release 0.0.2 \
  --counts cohort.chunkcounts.out --state sampled.mcmc.xml \
  --extract coincidence --out posterior-coincidence

java -jar omicsmatic.jar finestructure extract-original --release 0.0.2 \
  --counts cohort.chunkcounts.out --state fitted.tree.xml \
  --extract copying --out population-copying
```

`coincidence` runs the original `-e meancoincidence` extractor and preserves `meancoincidence.csv`. `copying` runs `-e X2` and preserves `X2.csv`, the original recipient-population by donor-population normalized copying matrix. Supply a single, saved tree partition for the demonstrated X2 extraction. Each route validates the original roster, dimensions, row and column names, and finite entries. MCMC uses `finestructure -m oMCMC` and tree fitting uses `finestructure -m T`. Both accept the same typed sampling or hill-climbing controls illustrated below. A fixed-seed demonstration on the complete 140-person author example produced 41 saved iterations at 0 through 1,200 and a tree containing all individuals. Source version, executable, inputs and settings determine reproducibility. [Original qualification](ORIGINAL.md)

## Paint phased chromosomes

```sh
java -jar omicsmatic.jar finestructure paint-original \
  --phase chr1.phase --ids cohort.ids --recomb chr1.recomb \
  --em-iterations 10 --estimate-ne true --estimate-mutation true \
  --release 4.1.1 --runtime-dir /opt/finestructure/4.1.1 --out chr1-em
```

Supply an upstream PHASE haplotype file, an ordered ChromoPainter ID file with individual name, population and keep flag, and the matching per-marker recombination map for that chromosome. The original receives `cp -g PHASE -t IDS -a 0 0 -r MAP` for all-against-all copying. `--unlinked true` selects `-u` in place of a map. Haplotypes are diploid by default. `--haploid true` passes `-j`. Fixed `--ne X` and `--mutation X` pass `-n` and `-M`; a specified zero mutation asks this version of ChromoPainter to derive the Watterson estimate. Optional `--samples`, `--region-size` and `--seed` pass `-s`, `-k` and `-S` to the painter. The original linked model uses the recombination scale when estimating Ne. [Original option parsing](https://github.com/danjlawson/finestructure4/blob/27d9c287eac0bba7a870e0f3b55158e26137d023/cp/ChromoPainterMutEM.c)

The output retains the original `paint.EMprobs.out`, `paint.prop.out`, `paint.samples.out.gz` and five painting matrices. Each recipient’s EM trajectory starts at zero. Each row holds the source likelihood(s) and the final two fields for recombination scaling and mutation. The original runs a final likelihood evaluation after the requested number of EM updates. The adapter checks each recipient and iteration. For the Armenian paper’s method, the ten-iteration calibration used chromosomes 1, 4, 15 and 22; use separately estimated study parameters for the fixed-parameter painting stage. A single chromosome run is only one part of that workflow. [Original EM implementation](https://github.com/danjlawson/finestructure4/blob/27d9c287eac0bba7a870e0f3b55158e26137d023/cp/ChromoPainterSampler.c)

## Combine paintings

```sh
java -jar omicsmatic.jar finestructure combine-original \
  --paintings chromosome-prefixes.txt --ids cohort.ids \
  --release 4.1.1 --runtime-dir /opt/finestructure/4.1.1 --out whole-genome
```

Put one original painting prefix on each line, such as `chromosome-1/paint`. Relative paths resolve against the list’s directory. Each prefix must supply `.chunkcounts.out`, `.regionchunkcounts.out`, `.regionsquaredchunkcounts.out`, `.chunklengths.out` and `.mutationprobs.out`. The adapter hashes all five inputs for each prefix. ChromoCombine aggregates those quantities and estimates the calibration factor in `combined.chunkcounts.out`. A positive finite `#Cfactor`, matching row and donor orders across all matrices and at least one observed copied chunk are required. Zero-count recipients receive a warning. Optional `--ids` passes the original `-i` argument for assigning column names. [Original ChromoCombine](https://github.com/danjlawson/finestructure4/tree/27d9c287eac0bba7a870e0f3b55158e26137d023/chromocombine)

## Sample populations and fit a tree

```sh
java -jar omicsmatic.jar finestructure mcmc-original \
  --counts whole-genome/combined.chunkcounts.out \
  --burnin 100000 --iterations 2000000 --thin 10000 \
  --release 4.1.1 --runtime-dir /opt/finestructure/4.1.1 --out clustering

java -jar omicsmatic.jar finestructure tree-original \
  --counts whole-genome/combined.chunkcounts.out --mcmc clustering/mcmc.xml \
  --release 4.1.1 --runtime-dir /opt/finestructure/4.1.1 --out tree
```

The MCMC command passes the original `fs fs -X -Y` with `-x` burn-in, `-y` sampling iterations and `-z` thinning. The example settings are those reported for the Armenian study. `--initial-state` supplies the optional population initialization argument. The tree stage passes `fs fs -m T -X -Y`; its optional `--iterations` maps to the tree hill-climbing `-x` and `--comparisons` to `-t`. Both commands support `--seed N` via `-s` and `--cfactor X` via `-c`. Omitted settings retain upstream defaults. A square table with matching, ordered recipient and donor labels is required for clustering.

Outputs preserve the original `mcmc.xml` and `tree.xml`. A completed trace must report finite posteriors, valid original population memberships, the requested header settings and the observed series of saved iteration numbers. Historical outputs can end at the last saved step strictly before the requested sampling length. The manifest records the actual last iteration and number of records. Each tree is checked against the same roster both in its population partition and at its Newick tips. These checks establish structural completeness; judging chain mixing or between-chain agreement requires additional analysis. [Original workflow](https://github.com/danjlawson/finestructure4/blob/27d9c287eac0bba7a870e0f3b55158e26137d023/fsproject.cpp)

## Status and recovery

An output directory must be new. Inspect `analysis-status.json` first. Exit 0 publishes validated scientific products. Exit 3 identifies a missing input, unusable installation or mismatched version. Restore the indicated files or supply a suitable installation. Exit 2 identifies invalid settings, a failed process, a timeout or incomplete scientific output. `WARNINGS.md` and the available `runtime.log` and `version.log` contain the diagnosis. An unsuccessful run publishes diagnostics and withholds partial scientific products. The original executable and every supplied scientific input are hashed before and after a successful run.

The separately executable native commands `coincidence`, `copying-matrix`, `clade-counts` and `calibration-factor` work on existing results. Author-archived MCMC and tree XMLs provide a direct public control for the result validators. Consult [the original qualification](ORIGINAL.md) for the released data and the exact extent of original executable qualification.
