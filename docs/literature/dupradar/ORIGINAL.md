# Original dupRadar duplication QC

P182 names Picard and dupRadar together in the duplicate-marking step of its human cartilage RNA-seq analysis. The paper does not identify a dupRadar version, function or set of arguments. Here `dupradar analyze-original` consumes a BAM whose duplicate flags are already set, applies the released `analyzeDuprates` function to the matching GTF, and optionally runs the package's fitted model and visualization. Picard duplicate marking is a separate upstream operation. The P182 alignments are under controlled access. [P182 paper](https://doi.org/10.1016/j.ajhg.2024.10.019) · [Study and access details](../isotwas/STUDY-ROLES.md) · [Package publication](https://doi.org/10.1186/s12859-016-1276-2) · [Bioconductor vignette](https://bioconductor.org/packages/release/bioc/vignettes/dupRadar/inst/doc/dupRadar.html)

## Installation

The default pair is dupRadar 1.44.0 and Rsubread 2.28.0 from Bioconductor 3.24. The 1.36.0 option selects dupRadar 1.36.0 and Rsubread 2.20.0 from Bioconductor 3.20, contemporary with publication. Both pairs were compiled from the unchanged official packages and tested using R 4.6.2 on Linux. The dupRadar source uses GPL-3. Match the package pair when reproducing results. R, its development headers, a C/C++ toolchain, GNU make, zlib development headers and the recommended KernSmooth R package support source installation. The Linux installer accepts a new directory, verifies source sizes and SHA-256 hashes, then loads and checks both R namespaces. [Original package](https://bioconductor.org/packages/dupRadar) · [Installer](../../../tools/literature/dupradar/install_original.py) · [Verified source restores](ORIGINAL-INSTALLER.json) · [Source generations and checksums](ORIGINAL-REFERENCES.json)

```bash
python3 tools/literature/dupradar/install_original.py \
  --version 1.44.0 --prefix ./dupradar-current --allow-download
python3 tools/literature/dupradar/install_original.py \
  --version 1.44.0 --check ./dupradar-current
```

For offline installation, restore the two archives for the desired version into one directory using the generation-specific commands in the reference receipt. Replace `--allow-download` with `--archives DIR`. Use `--version 1.36.0` throughout for the publication-era pair. A user-supplied library can be checked independently using `--check DIR`. The analysis also supports `DUPRADAR_RSCRIPT` and `DUPRADAR_R_LIBRARY`. Supply a Linux runtime when the local operating system does not support these Bioconductor packages.

## Count, fit and plot

```bash
java -jar omicsmatic.jar dupradar analyze-original \
  --bam marked.bam --gtf genes.gtf.gz --stranded 0 --paired false --threads 2 \
  --r-library ./dupradar-current --version 1.44.0 --fit --plot --out qc
```

Use an exon GTF with `gene_id` attributes and chromosome names and coordinates matching the BAM. Preserve duplicate-marked alignments. The library options are the original Rsubread strand codes 0 (unstranded), 1 (stranded) and 2 (reverse-stranded). Use `--paired true` for paired-end libraries. Omitting both switches selects the original single-end, unstranded defaults.

The original package runs four featureCounts passes, independently toggling inclusion of multi-mapping reads and duplicate-marked reads. `rates.tsv` retains its 14 original columns and gene order. The multi-mapping-inclusive measures carry the `Multi` suffix, including the original spelling `PKMMulti`. Unique-read measures use `allCounts`, `filteredCounts`, `dupRate`, `dupsPerId`, `RPK` and `RPKM`. The mapped-library denominator includes mapped but unassigned observations. A zero total produces the original `NaN` duplication rate. [Original function documentation](https://rdrr.io/bioc/dupRadar/man/analyzeDuprates.html)

`--fit` writes `fit.tsv` with the intercept and slope of the original fractional-response binomial logit model, their exponentiated values returned by dupRadar, the effective number of observations, residual degrees of freedom, deviance, iteration count and convergence. The predictor is log10 unique-read RPK. Each eligible gene contributes one observation. `--plot` calls the original `duprateExpDensPlot`, including its fitted curve, and writes `density.png`. `runtime.tsv` records R, dupRadar, Rsubread and KernSmooth versions. The manifest records BAM and GTF SHA-256 hashes. [Package manual](https://bioconductor.org/packages/release/bioc/manuals/dupRadar/man/dupRadar.pdf)

## Validation and recovery

Both original releases assigned 4,913 multi-mapping-inclusive counts and 130 unique counts under the unstranded setting on the package's duplicate-marked human GM12878 BAM with its six-gene chromosome 1 annotation. Their corresponding duplicate counts were 2,070 and 45. All four original featureCounts summaries gave a mapped denominator of 6,198. The unstranded original glm used three expressed genes, with intercept −6.06521884 and slope 4.18594017. The package returned exponentiated values of 0.00232225 and 65.7552931. Reverse strandedness assigned only two multi-mapping-inclusive counts and zero unique counts. Both original programs then returned an unestimable fit and failed to draw the density plot. These results demonstrate why the library's actual strandedness matters. The separate direct reference driver checks all four count configurations and original fit/plot outcomes. [Reference driver](../../../tools/literature/dupradar/original_direct.R) · [Packaged comparison](../../../tools/literature/dupradar/original_qualify.py) · [First package results](ORIGINAL-QUALIFICATION.json) · [Final package results](ORIGINAL-FINAL.json)

To replay the independent comparisons, install both package pairs, then run the following from the project checkout. The six direct result directories also contain the four featureCounts assignment summaries and mapped denominators.

```bash
for edition in current historical; do
  lib="$(realpath "./dupradar-$edition")"
  ext="$lib/dupRadar/extdata"
  for strand in 0 1 2; do
    R_LIBS_USER="$lib" Rscript --vanilla tools/literature/dupradar/original_direct.R \
      "$ext"/wgEncodeCaltechRnaSeqGm12878R1x75dAlignsRep2V2_duprm.bam "$ext/genes.gtf" \
      "$strand" false "direct/$edition-s$strand"
  done
done
python3 tools/literature/dupradar/original_qualify.py --jar omicsmatic.jar \
  --reference direct --current-lib ./dupradar-current --historical-lib ./dupradar-historical \
  --out original-comparison
```

**SKIP3** identifies unavailable BAM/GTF inputs, R or a matched package library. Follow the action in `WARNINGS.md`, install or restore the indicated prerequisite, and retry with a new output directory. **FAIL2** covers malformed BAM/GTF, incompatible options, failed original counting, and a requested fit or plot the data cannot support. For an unestimable fit or plot, omit the optional switch to retain the original counts, check the library's strand and pairing settings, and examine how many genes have positive unique-read RPK. A count-only run with no assigned reads records a warning. A run with no duplicate-marked reads contributing to assigned genes also warns because removing duplicates before input can produce that pattern.
