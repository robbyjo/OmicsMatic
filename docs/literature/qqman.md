# Manhattan and Q–Q plots for a GWAS

Use `qqman plot` for both plots, `qqman manhattan` for the chromosome plot alone or `qqman qq` for the quantile plot alone. The commands run in Java without R. They implement the default coordinate calculations in [qqman 0.1.9](https://cran.r-project.org/package=qqman) with independent PNG rendering and optional TSV exports.

**Use a complete association scan for a single trait.** A table selected by significance distorts expected quantiles and chromosome spacing. Check `summary.tsv`, `ticks.tsv` and any `WARNINGS.md` before interpreting a result. The two reference lines on a Manhattan plot do not account for multiple traits.

## Plot a results table

Replace `omicsmatic.jar` with your executable JAR and use a new output directory each time. In a tab-delimited `gwas.tsv`, use positive integers for `CHR` and `BP`, a nonblank `SNP` identifier and a numeric `P`. The Q–Q command only needs `P`. For the upstream example, export `qqman::gwasResults` to this file with tab separation, headers, no quotes and no row names.

```sh
java -jar omicsmatic.jar qqman plot --input gwas.tsv --out both --no-config --no-log
java -jar omicsmatic.jar qqman manhattan --input gwas.tsv --coordinates true --out manhattan --no-config --no-log
java -jar omicsmatic.jar qqman qq --input gwas.tsv --coordinates true --out quantiles --no-config --no-log
```

* `manhattan.png` plots −log₁₀(P) in chromosome and base-pair order. Sorting is stable at ties. The first observed chromosome keeps its base positions. Each subsequent chromosome starts one unit after the previous maximum, retaining within-chromosome gaps. The gray palette alternates by observed chromosome. Blue denotes 10⁻⁵ and red denotes 5 × 10⁻⁸ in the default mode. Lines outside the observed axis limits are clipped.
* `ticks.tsv` gives the exact median plotted position and count for each chromosome. Short chromosome labels can shift horizontally for legibility while tick marks remain at the medians. A single chromosome uses a numeric axis in bp.
* `qq.png` compares expected and observed −log₁₀(P) with the equality line in red. For rank i starting at 1 and n retained probabilities, the expected probability is (i − a)/(n + 1 − 2a). The [R plotting convention](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ppoints.html) uses a = 3/8 for n ≤ 10 and a = 1/2 otherwise. Repeated probabilities contribute separate ranks.
* `--coordinates true` writes `manhattan.tsv` and/or `qq.tsv`, including every plotted row before rasterization. Leave it off to save memory and disk. The full study exports together require about 1 GB. Use `--title` for a descriptive caption. A `--labels` TSV may supply up to 12 distinct `CHR`, `BP`, `LABEL` entries. Resolve tied positions before labeling them.

**Input rules.** The Manhattan commands require 0 < P ≤ 1. This stricter check rejects out-of-range or nonfinite entries even where an R graphics device might silently omit them. A displayed zero can reflect rounding. Restore the original probabilities. Q–Q alone filters numeric values outside the open interval (0, 1) and missing tokens such as NA, NaN and Inf. It warns about omissions. A combined plot keeps P = 1 in Manhattan only. SKIP3 means an input was unavailable or no usable points remained. FAIL2 means the indicated file or option needs correction. Read stderr and the run's `analysis-status.json` and `WARNINGS.md` where available. Use a fresh directory after fixing the cause.

## Verify the R049 discovery scan

[Yan et al., AJHG](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087407/) used qqman to plot GWAS results for adipose fatty acids. The example below uses one full **age-adjusted arachidonic acid** scan. The deposited files use GRCh38 and have no rsID column. The study reader maps X to 23, retains both alleles in the generated plotting ID and uses the paper's suggestive threshold of 10⁻⁶. The genome-wide line remains 5 × 10⁻⁸. The paper's separate study-wide threshold is about 2.8 × 10⁻⁹.

Place [gwas_C20_4n_6.assoc.txt](https://zenodo.org/records/15294670/files/gwas_C20_4n_6.assoc.txt?download=1), [PMC13087407.1.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/PMC13087407.1.xml) and [mmc2.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC13087407.1/mmc2.xlsx) together under `refs`. Use the [main study deposit](https://doi.org/10.5281/zenodo.15294670), credited to the study authors under CC BY 4.0. The [preparation script](../../tools/literature/qqman/study.py) needs Python 3.11 or later. It checks each digest, prepares the R table, and checks three leads against Table 3 and the remaining suggestive associations against Table S5. Review `study/study.json` before using its labels. Each label names one gene in the reported region for orientation. It makes no inference of causality.

```sh
python -B tools/literature/qqman/study.py --refs refs --out study
java -Xmx3g -Djava.awt.headless=true -jar omicsmatic.jar qqman plot --format r049 --input refs/gwas_C20_4n_6.assoc.txt --labels study/labels.tsv --title "Arachidonic acid in adipose tissue" --coordinates true --out plots --no-config --no-log
```

The Java study run processes all 7,775,540 variants on 22 autosomes and X. Three reached genome-wide significance and another 28 fell between the two thresholds. None met the separate study-wide threshold. The 20,389 adjacent rows sharing a preceding base position were kept. The label file supplies the three rsIDs from the paper. The Java reader can also plot another complete table with the same schema when given a matching title and labels.

## Compare against the original R functions

The following optional checks use R with qqman 0.1.9 and calibrate. Use the same prepared inputs as above. The R run requires considerably more memory than the Java plotting step. If the packages are unavailable, skip this independent comparison and record that it remains unverified.

```sh
Rscript --vanilla tools/literature/qqman/oracle.R study/input.tsv oracle r049
python -B tools/literature/qqman/compare.py --study study --oracle oracle --plots plots --out comparison.json
```

The [R script](../../tools/literature/qqman/oracle.R) captures plotting arguments from the installed functions. The [comparison](../../tools/literature/qqman/compare.py) checks all four coordinate arrays, chromosome groups, ticks, axis limits, thresholds and PNG dimensions. Manhattan positions must match exactly. Logarithms have an absolute tolerance of 10⁻¹². Fonts, layout, and label placement use Java2D. The article did not specify a qqman version. The check uses an explicit reference version and one of the 36 discovery scans.
