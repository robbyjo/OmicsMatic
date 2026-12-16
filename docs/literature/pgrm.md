# Replication of phenotype–genotype associations

[Chen et al., R037](https://www.nature.com/articles/s41586-025-09350-y) compared Taiwan Precision Medicine Initiative results with published associations. [PGRM](https://github.com/PheWAS/pgrm/tree/a524c5d359f5388c2f27021a64414015236d3f84) provides a reference map and annotation functions. The command uses the original R implementation for matching, power and association-level annotation. Java calculates replication metrics overall, by category and by phecode. A saved annotation file can be summarized without R.

## Warnings and required actions

* **SKIP3** means the input, Rscript or the required packages are unavailable. Point to the correct path and verify the versions in your R library. When installation is prohibited, keep the analysis skipped.
* **FAIL2** means the options, records, upstream run or output checks failed. Correct the indicated problem. An input with no matched associations cannot provide a replication rate. Check build, ancestry, V1.2 codes, and REF and ALT order before rerunning.
* Treat rates with zero denominators as undefined. Inspect `unmatched.tsv`, `provider.log`, `versions.txt` and `analysis-status.json`. Repeated matches contribute separately. Keep ratios distinct from percentages and keep the power-adjusted replication rate separate from the actual to expected ratio.

## Prepare R and run

Use R with data.table, checkmate, gaston, glue, ggplot2, nleqslv and MASS. For example, with permission to install in your own library, run these R commands. Use the same library with Rscript.

```r
install.packages(c("data.table","checkmate","gaston","glue","ggplot2","nleqslv","MASS","remotes"))
remotes::install_github("cran/genpwr@51c256c4ce838a132b56287b63a6db579eb925b0", upgrade="never")
remotes::install_github("PheWAS/pgrm@a524c5d359f5388c2f27021a64414015236d3f84", upgrade="never")
```

The comparison used PGRM 0.1.0 with [genpwr 1.0.4](https://github.com/cran/genpwr/tree/51c256c4ce838a132b56287b63a6db579eb925b0). R037 did not specify the package commit or solver seed. PGRM uses randomized numerical starts through genpwr. The default `--seed 440` makes these calculations repeatable. Preserve input order and versions when comparing runs. The default `--timeout` is 3600 seconds.

```sh
java -jar omicsmatic.jar pgrm evaluate --input cohort.tsv --ancestry EAS --build hg19 --rscript /path/bin/Rscript --out eas
java -jar omicsmatic.jar pgrm evaluate --input cohort.tsv --ancestry ALL --build hg19 --rscript /path/bin/Rscript --out all
java -jar omicsmatic.jar pgrm summarize --input eas/annotated.tsv --out rates
```

Use a tab-separated header. Provide `SNP` as chromosome:position:REF:ALT on hg19 or hg38, `phecode` as a literal V1.2 code, positive integer `cases` and `controls`, an ALT-oriented `odds_ratio`, association `P` and positive confidence bounds `L95` and `U95`. Do not convert codes to floating point or add a chromosome prefix. Only those eight fields go to R. No cohort information is uploaded. Supported ancestry filters are EAS, ALL, EUR, AFR, SAS and AMR.

## Definitions and comparison

* The package matches the SNP and phecode. For ALL it takes the largest catalog −log10(P) per pair, retaining ties. The annotated rows include the original input row, association identifier, effect direction, confidence interval comparison and power.
* `rr` divides replicated by tested. Replication requires P < 0.05 and a compatible direction. PGRM counts a unit odds ratio as compatible with either direction. It calculates power from the published lower odds ratio bound, risk allele frequency and cohort counts, with special handling for control to case ratios above 50.
* `powered_rr` is replication among rows flagged as powered by PGRM (Power ≥ 0.8). `powered_rate` is the fraction of tested rows flagged as powered. The Java summary honors the supplied flags and warns on disagreement with the threshold.
* `aer` divides the actual number of replications with known power by their unrounded sum of power. Missing power excludes a row from both parts of AER. It remains in the overall replication rate. For a summary-only run provide assoc_ID, phecode, category_string, rep, powered and Power. Use 0 or 1 for both flags, and an empty field, NA or NaN for unavailable power.

Run the comparison with Python 3.11 or later and openpyxl. Use [Supplementary Tables 1–16](https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/41586_2025_9350_MOESM3_ESM.xlsx) for the optional published-aggregate audit.

```sh
python pgrm/verify.py --java /path/bin/java --jar omicsmatic.jar --rscript /path/bin/Rscript --work verify-pgrm --receipt pgrm.json --table 41586_2025_9350_MOESM3_ESM.xlsx
```

This checks the public BioBank Japan example against the original PGRM functions with two ancestry settings. The separate Table S3 audit checks published counts and rates for the Taiwan study. Individual Taiwan power estimates and the original cohort results are unavailable for independent reconstruction.
