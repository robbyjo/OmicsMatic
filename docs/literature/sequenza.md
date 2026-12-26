# Sequenza copy-number analysis for paired tumour and normal specimens

[Audit the P042 germline BRCA table and count HR pathway events](p042-hr-pathway.md) from supplied HRD scores, annotated calls and matched copy-number segments. **CancerVision calling and HRD prediction remain pending.**

[Analyze copy-number timing and focal amplification](cna-timing.md) from existing P042 tables or Sequenza calls. Review differences between the script and Methods before interpreting results. CancerVision execution remains skipped.

Use one specimen per analysis. Keep genomic measurements, logs and identifiers private. This is a research workflow. **CancerVision, Polysolver and LOHHLA execution and patient-level interpretation are skipped.** Read `WARNINGS.md` and `analysis-status.json` in each new output directory.

## Start with segments

Use Java 17 or later. Both commands run locally without R. Choose the model matching the source of your analysis. Use the average depth ratio from the original 3.0.0 extraction, replacing the example value below. Version 2.1.2 fixes that ratio at one.

```sh
java -jar omicsmatic-0.4.1.jar sequenza fit --segments segments.tsv --version 3.0.0 --average-depth-ratio 0.99996927094301535 --sex female --out current
java -jar omicsmatic-0.4.1.jar sequenza fit --segments segments.tsv --version 2.1.2 --sex female --out legacy
```

The UTF-8 tab-separated header uses the names from `sequenza.extract`.

```text
chromosome	start.pos	end.pos	Bf	N.BAF	sd.BAF	depth.ratio	N.ratio	sd.ratio
```

Supply non-overlapping segments in ascending order per chromosome. Use positive positions, a strictly larger end and bare chromosome labels 1–22, X and Y. Preserve the extract's minor allele fraction (0–0.5), depth ratio, site counts and standard deviations. Use literal `NA` for unavailable Bf or dispersion. Check that all segments belong to the same assembly and specimen. Supply the appropriate upstream sex-chromosome model. The female profile excludes Y. The male profile fits autosomes, calls X and Y from depth alone in 3.0.0 and withholds those haploid calls in 2.1.2.

## Extract and fit an indexed example

```sh
java -jar omicsmatic-0.4.1.jar sequenza extract --seqz example.seqz.txt.gz --rscript /path/to/Rscript --assembly hg19 --sex female --out extracted
```

This optional adapter calls the installed R Sequenza 3.0.0 extraction and then runs the native model. Supply an absolute Rscript path, sorted bgzip seqz and its matching adjacent `.tbi`. Check the sample identity and rebuild the index if you change the input. Repeated positions are counted and retained. The example uses the upstream hg19 defaults. Use precomputed matching segments for other assemblies, including the P042 GRCh38 analysis. The R adapter reads the seqz into memory for GC statistics. Check memory and the two-hour extraction timeout before using large inputs.

The adapter uses the package's own depth tables and supplies the resulting `gc.stats` explicitly. This avoids the obsolete `parallel` argument that fails with iotools 0.4-0.1. Compare the [original releases](https://cran.r-project.org/src/contrib/Archive/sequenza/) and [workflow](https://rdrr.io/cran/sequenza/f/vignettes/sequenza.Rmd). Inspect `extract.log` for package and bandwidth warnings. R 4.6.1 warns that the automatic density bandwidth ignores observation weights. The comparison preserves that behavior. Keep `segments.tsv` and `average-depth-ratio.txt` together.

## Interpret the files

* **fit.tsv** gives cellularity (tumour fraction), ploidy and the bounds of the 95% highest-posterior grid set. The bounds can span separate peaks. Inspect `posterior.tsv` for alternative solutions, boundary estimates and ties. No calls are made for tied maxima.
* **posterior.tsv** contains all 5,551 combinations of cellularity 0.10–1.00 by 0.01 and ploidy 1.0–7.0 by 0.1. The standard BAF fit requires length (end minus start) at least 3 Mb, N.ratio greater than 10 and N.BAF greater than one. Both signal weights equal length in Mb. The depth-ratio term uses log ratios. The model scores states with Student t densities on standardized deviations with five degrees of freedom. At fitting time copy numbers 0–7 are allowed, with twice the prior weight on each state at total copy number two. The older release modifies expected BAF using a discretized folded distribution. Zero dispersions use the column maximum in the fitting pass only.
* **calls.tsv** scores the full segment set at the selected optimum with total copy numbers 0–20, uniform state weights and unit BAF weight. Check `used` for fit inclusion. `CNt` is total, `A` major and `B` minor copy number. `LPP` is the selected log score. `RATIO_ONLY` leaves allelic counts unknown. Review excluded or undefined rows before any downstream analysis. Missing or degenerate measurements can prevent a call. This implementation covers the default BAF method. Mutation-frequency fitting and mutation calls remain outside it.

**SKIP3** means to restore the missing file, matching index or permitted R installation. If installation is unavailable skip extraction or use supplied segments. **FAIL2** means to check inputs, options and versions and retry in a fresh directory. **NO_RESULT** means to review segment eligibility, ties or missing study measurements. Do not interpret an absent result as zero.

## How the studies used the software

[P042, breast cancer](https://www.nature.com/articles/s41586-025-09812-3) used Sequenza 3.0.0 to estimate purity, ploidy and segmented copy number. Its restricted tumour data were not used. For a separate downstream check, the [authors' examples](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Example_data/df_her2.tsv) include ten processed ERBB2 observations.

```sh
java -jar omicsmatic-0.4.1.jar sequenza her2 --input measurements.tsv --out regional
```

Use only the first nine columns below, in order, excluding precomputed widths, contrasts and labels. Supply gene-level GCN independently of the two allele counts. Use `NA` for missing measurements.

```text
tumor_id	start	end	GCN	majCN	minCN	mean_CN_chr17	mean_CN_padding_5mbp	mean_CN_padding_1mbp
```

The [analysis code](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_4/focal_amplifications.R#L118-L148) computes width and gene-level differences from the three regional means. [Extended Data Fig. 9a](https://www.nature.com/articles/s41586-025-09812-3/figures/14) describes focal events with width at most 3 Mb, gain greater than 3 and absolute copy number at least 7. The [plotting script](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_4/ERBB2_amplification.R#L59-L66) reads a pre-existing focal flag. This reconstruction uses its 5 Mb contrast for focal gain and labels other events with gain at least one as broad. Inspect `her2.tsv`. These example calculations cannot establish the original cohort fits or clinical outcomes.

[P137, colorectal cancer](https://www.nature.com/articles/s41588-025-02349-1) used Sequenza 2.1.2 to review allele-specific copy number. The authors compared candidate losses with a separate LOHHLA analysis and manually reviewed discordances. Zero minor copy number alone was only an initial screen. Use [hla-copy](hla-copy.md) for independent numerical estimates from prepared measurements or to review an existing prediction table. The original matched data, typing, mutation calls and final review remain unverified.

## Reproduce the validation

Use Python 3.11 or newer and Rscript. Install into separate R library directories if permitted. The example below runs in R from a directory containing the two downloaded releases. The legacy library takes precedence only for its separate fit. Ensure the R environment has the Bioconductor dependencies of [copynumber 1.38.0](https://bioconductor.org/packages/3.16/bioc/src/contrib/copynumber_1.38.0.tar.gz), including GenomicRanges. If unavailable, skip the dependent comparison.

```sh
python -B docs/literature/sequenza/fetch.py --out inputs
```

```r
dir.create("lib3")
dir.create("lib2")
.libPaths(c(normalizePath("lib3"), .libPaths()))
install.packages(c("readr","iotools","seqminer","pbapply","squash","BiocManager"), repos="https://cloud.r-project.org")
BiocManager::install(c("GenomicRanges","BiocGenerics","IRanges","S4Vectors"), ask=FALSE, update=FALSE)
install.packages("https://bioconductor.org/packages/3.16/bioc/src/contrib/copynumber_1.38.0.tar.gz", repos=NULL, type="source")
install.packages("inputs/sequenza_3.0.0.tar.gz", repos=NULL, type="source", lib="lib3")
install.packages("inputs/sequenza_2.1.2.tar.gz", repos=NULL, type="source", lib="lib2")
```

```sh
python -B docs/literature/sequenza/verify.py --inputs inputs --rscript /path/to/Rscript --lib3 lib3 --lib2 lib2 --jar omicsmatic-0.4.1.jar --out comparison.json
```

The five public input hashes are in [fetch.py](sequenza/fetch.py). [reference.R](sequenza/reference.R) reconstructs the GC contingency tables independently and runs both original fits in separate R processes. Both use the same 3.0.0 example extraction to isolate the model change. [verify.py](sequenza/verify.py) checks all 197 extracted segments, 127 eligible segments, the probabilities and interval endpoints, and each final state and log score against R. It also checks the ten downstream observations with their five result columns withheld. No private patient records or licensed hosted runtimes are required.
