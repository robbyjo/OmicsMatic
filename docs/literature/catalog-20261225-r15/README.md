# Omics and GWAS catalog, 25 December 2026, revision 15

Search **4,408 reported uses** across **250 papers**, **3,982 distinct paper–tool pairs** and **1,065 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations across 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Skip an analysis when a required license, input, runtime or permitted installation is unavailable. See the [evidence](tool-uses.tsv) and [implementation status](implementation-status.tsv) for the scope of each operation. Catalog searches do not run the analyses.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P137 --id jtools --out plots
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r14 --out previous
```

## Plotting regression coefficients in P137

The [P137 Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695633/) describe one [reported use](tool-uses.tsv#L4409) of `jtools` (`plot_summs`) in body paragraph 84. Figure 5a,b replaces the full patient list with the smallest and largest patient coefficients. Extended Data Figure 10 omits the patient list, and panel 10a also omits sample type. The paper gives no jtools release, so the version field is blank. The [167 supplementary citations](version-evidence.tsv) are unchanged.

The Java command plots supplied coefficients. Choose a custom term list or a Figure 5 profile based on the [authors’ code](https://github.com/elakatos/EPICC_immune_analysis/blob/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/5.fig.intra-tumour_differences.R#L16-L75). The `main` view selects the listed predictors. The `range` view adds the observed minimum and maximum patient terms. In the authors’ example tables these match the two terms named in each script call. The `full` view excludes `(phi)` and `(Intercept)`. The profiles cover Figure 5 selections only. Extended Data Figure 10 has no preset. These commands neither refit the models nor reproduce the full study.

**Check patient IDs before interpreting the range.** Both terms share the label `Patient (min/max)`. Lines 25 and 69 specify C518 and C519 for WGS and C537 and C550 for FFPE. Those names need not identify the extremes in another dataset.

```sh
java -jar omicsmatic.jar jtools plot-summs --input coefficients.tsv --profile wgs --out wgs-range --view range
java -jar omicsmatic.jar jtools plot-summs --input coefficients.tsv --profile ffpe --out ffpe-main --view main
java -jar omicsmatic.jar jtools plot-summs --input coefficients.tsv --profile ffpe --out ffpe-full --view full
```

## Verify the edition

The [review](review.json) pins the [preceding edition](../catalog-20261225-r14/README.md), [P137 article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12695633.1/PMC12695633.1.xml) and [Figure 5 script](https://raw.githubusercontent.com/elakatos/EPICC_immune_analysis/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/5.fig.intra-tumour_differences.R). Save the latter two files as `SOURCES/P137.xml` and `SOURCES/fig5.R` and run from the repository root.

```sh
python -B tools/literature/roll_catalog.py --edition 20261225-r15 --sources SOURCES
```

The verifier checks both file hashes, paragraph 84, the selected terms, repeated patient labels and exclusions. Omitting `--sources` checks only the catalog and its review metadata.
