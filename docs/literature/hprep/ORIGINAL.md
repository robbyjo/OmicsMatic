# Running the original HPRep analysis

HPRep compares protein-anchored chromatin contacts measured by HiChIP or PLAC-seq. The normalization command runs the original positive-Poisson or negative-binomial regression in each chromosome's AND and XOR strata. The scoring command runs the original chromosome-1 smoothing selection and reports a separate distance-stratified concordance for each sample pair and autosome. [HPRep method](https://doi.org/10.3390/cimb43020082) [Author manual](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/README.md)

Use a locally authorized copy of the authors' unmodified revision `e4182f2cd828cfba46c9587a3894f752fafbfa82`. Its repository provides example commands and datasets and has no declared software license. OmicsMatic ships an independent process launcher and checks the two script fingerprints. Each analysis requires a fresh output directory. [Original scoring script](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/bin/HPRep/HPRep.R) [Original normalization script](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/bin/HPRep/normalize_bins.R)

For an anchor list from peak coordinates, the native `hprep anchors` command exports the table consumed by both scoring engines. [Peak input and endpoint rules](ANCHORS.md)

## Normalize each sample

```sh
java -jar omicsmatic.jar hprep original-normalize \
  --reg-dir sample1-regression-inputs --sample Sample1.5k \
  --script /path/to/HPRep/bin/HPRep/normalize_bins.R \
  --chromosomes 22 --resolution 5000 --regression pospoisson \
  --rscript /path/to/Rscript --out sample1-normalized
```

Supply upstream MAPS/HPRep `reg_raw.chrN.Sample1.5k.and` and `.xor` files for every requested autosome. Change the filename prefix with `--prefix`. The header must include `bin1_mid`, `bin2_mid`, `dist`, `count`, `logl`, `loggc`, `logm` and `logShortCount`. HPRep writes the first two as genomic bin starts and measures distance in bin units. AND means both ends overlap anchor bins. XOR means one end does. The original removes adjacent bin pairs and zero counts, fits the two strata separately, and uses effective length, GC, mappability and short-contact enrichment as covariates. A caller can supply an optional `--filter FILE` with the original `chr` and `bin` columns. [Original preprocessing](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/bin/HPRep/split_and_xor.py)

The default fit is `pospoisson`. The documented alternative is `--regression negbinom`. The unchanged script computes `log2(1 + observed/expected)` and writes the original six-field `normalized.txt` plus per-chromosome and per-stratum `information-criteria.tsv`. The R interpreter must have VGAM, MASS and data.table installed. Convergence and numerical behavior vary with data and package version. The launcher preserves original fit failures and their diagnostics.

**P046 runtime warning.** On the observed-depth glial contact profiles, R 4.6.2 with VGAM 1.1-14 returned `vglm.fitter: missing value where TRUE/FALSE needed` in the original positive-Poisson model for all 12 chromosome-1 inputs and three of 12 chromosome-21 inputs. Both covariate designs for the inspected IJ351 chromosome-1 fit were full rank and contained finite values. Repeating the same unmodified original call on the same files with R 3.6.3, VGAM 1.1-3, MASS 7.3-51.4 and data.table 1.12.8 completed all 24 fits. Point `--rscript` to a compatible user-space historical installation if this error occurs. The authors documented R 3.6.0 and these three package versions. Restore the tested Linux environment with `micromamba create -p /path/to/private-r36 --file ORIGINAL-R36-LINUX.lock`. [Exact historical Linux package lock](ORIGINAL-R36-LINUX.lock) [Author dependency list](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/README.md#dependencies)

## Tune and score the samples

Use a tab-separated manifest. Relative paths resolve against the manifest's directory.

```tsv
sample	normalized	anchors
Sample1	sample1-normalized/normalized.txt	Sample1.anchors.txt
Sample2	sample2-normalized/normalized.txt	Sample2.anchors.txt
```

```sh
java -jar omicsmatic.jar hprep original \
  --samples samples.tsv --script /path/to/HPRep/bin/HPRep/HPRep.R \
  --tune-first Sample1 --tune-second Sample2 --chromosomes 22 \
  --resolution 5000 --range 1000000 --seed 12345 \
  --rscript /path/to/Rscript --out original-scores
```

The normalized file uses the fields `Chr Bin1 Bin2 Obs_count Exp_count Normalized_count`, in that order. The anchor file uses `chr start end`. Either stage-3 input may be gzip-compressed with a `.gz` filename. Base R and data.table are required. Some data.table builds also require R.utils for compressed input.

The original selects smoothing on chromosome 1, combining anchor positions across every supplied sample. A non-replicate tuning pair is recommended when available. The chosen width applies to every requested autosome and sample pair. The source accepts resolutions of 5, 10, 20, 25, 40, 50, 80 or 100 kb and labels autosomes consecutively from `chr1` through `chrN`. The range in bases must be divisible by resolution. `scores.tsv` reports one score per pair per chromosome; `tuning.tsv` records both tuning samples, seed, window and selected width. [Original scoring algorithm](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/bin/HPRep/HPRep.R#L174-L247)

## Warnings and recovery

**SKIP3** means a required source file, input, R interpreter or R package is missing or incompatible. Follow the action shown on stderr and in `WARNINGS.md`, then rerun into a new directory. **FAIL2** means the inputs are invalid or the actual original procedure failed. Inspect `original.log`, `runtime.log`, the sample manifest and the stage-2 covariates. Source validation failures that exit zero without producing a result are surfaced as failures. A completed run with an undefined score emits a warning and preserves that score in the result.

The authors' positive upstream example uses four mouse libraries, 19 autosomes, 10-kb bins, 1-Mb range, `mESC_sample1.10k` and `mouse_brain_sample1.10k` for tuning, and seed 12345. Their released table contains 114 sample-pair/chromosome scores. [Example settings](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/bin/run_pipeline_stage_3_example.sh) [Author result table](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/example/example.results.txt)

The four original normalized mouse tables, four anchor files and published 114-score result are available from a generation-pinned project reference. All nine files matched their upstream Git blobs and SHA-256 digests after full archive readback. Use the project owner’s registered reference location or the authors’ pinned example directory. [Benchmark reference receipt](ORIGINAL-BENCHMARK-REFERENCE.json)

## Study validation scope

The P046 paper identifies the HPRep comparison of developing human cortex PLAC-seq libraries as Extended Data Fig. 1f. The authors’ released code README labels that panel 1d. Their released scripts identify the tool but leave the exact HPRep revision, smoothing pair, seed and original normalized matrices unspecified. The native and original comparisons use disclosed choices: a 5-kb resolution, a 1-Mb range, IJ356 (oRG) and IJ351 (OPC) for training, and seed 12345. Each study score is the original weighted distance-stratified coefficient for an individual autosome. [P046 author analysis notes](https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/blob/353b9a93ec420b20c7cf2e2f3949e36759a3af04/ExtFig/README.md) [P046 study](https://doi.org/10.1038/s41586-026-10987-6)

The observed-depth control retains 4,906,741 normalized contacts on physical chromosome 1 and 485,816 on physical chromosome 21 across 12 libraries. The source's chromosome-at-a-time positive-Poisson functions matched the chromosome-21 normalization from the top-level script for every contact. The maximum differences were 4.55 × 10⁻¹³ in expected counts and 5.33 × 10⁻¹⁵ in normalized counts; all 24 AND/XOR information-criteria rows matched. For this control only, the top-level normalizer treated one chromosome at a time as its first chromosome. The restored contact and anchor tables retain the original physical chromosome labels. Smoothing was trained on physical chromosome 1.

The 22-autosome original run completed all 528 positive-Poisson fits and produced 30,831,157 normalized contacts from ten million eligible contacts per library. Its 1,452 chromosome-level scores covered all 66 distinct library pairs. Java and R both selected a six-bin smoothing half-width. Their maximum absolute score difference was 2.78 × 10⁻¹⁵. The independent readback compared all 44 members of 15 original result archives and all four members of the native score archive. [Original scientific receipt](ORIGINAL-VALIDATION.json) · [Archive and per-library comparison](ORIGINAL-STUDY-ARCHIVES.json)

The modern VGAM environment completed nine of 24 observed-depth library and chromosome profiles. Fifteen positive-Poisson fits failed. All 24 profiles completed under the historical environment. Across the nine successful profiles, 352,270 genomic bin pairs had identical observed counts and all 18 printed information-criteria rows matched. The largest absolute differences were 4.90 × 10⁻⁸ in expected counts and 3.91 × 10⁻⁹ in normalized counts. [Contact-level runtime comparison](ORIGINAL-RUNTIME-COMPARISON.json) The private method-comparison archive preserves the distinct modern fits, failure diagnostics, alternative negative-binomial pilot and validation using physical chromosome 21 labels. [Method-comparison recovery](ORIGINAL-METHOD-ARCHIVE.json)

The twelve libraries represent eight named specimens. IJ361 pooled three specimens. The roster gives distinct specimens for all 12 within-cell-type pairs. Six of the 54 between-cell-type pairs share a specimen. The group summaries describe these libraries and their dependency structure. [Published specimen roster](P046-LIBRARIES.tsv)
