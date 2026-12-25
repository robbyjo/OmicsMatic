# Label-free proteomics with artMS

Use MaxQuant evidence with artMS run keys to prepare feature intensities in Java or fit protein contrasts with the original artMS 1.18.0 and MSstats 4.8.7. The cited *Nature* study used this version pair. Its public PRIDE inventory contains search identifications, raw files and design annotations. Repeating its quantitative fit requires the original feature intensities, run keys, contrast definitions and analysis settings. [Study](https://doi.org/10.1038/s41586-024-08314-y) · [Public data](https://www.ebi.ac.uk/pride/archive/projects/PXD056255) · [Upstream artMS release](https://ftp.gwdg.de/pub/misc/bioconductor/packages/3.17/bioc/src/contrib/artMS_1.18.0.tar.gz)

## Compare protein abundance in Java

[Run artms quantify-native](literature/msstats/artms-native.md) for a label-free comparison between independent groups, or specify [a paired or multi-condition design](literature/msstats/artms-design.md). Supply evidence, run keys and a contrast. Check WARNINGS.md and results/finite-tests.tsv before interpreting any change. A missing condition can produce an infinite change with adjusted P equal to zero.

## Prepare feature intensities in Java

```sh
java -jar omicsmatic.jar artms prepare --evidence evidence.txt --keys keys.txt --out prepared
java -jar omicsmatic.jar artms spectral-counts --evidence evidence.txt --keys keys.txt --out counts
```

Use tab-separated evidence and key files. Typical key fields are `RawFile`, `Condition`, `BioReplicate`, `Run` and `IsotopeLabelType`. Run names and isotope labels bind intensities to the experimental design. Default preparation uses abundance filtering (`AB`), removes contaminants and removes protein groups. Select `--modification PH` for the original phosphosite filter. Use `artms prepare --help` for the other settings. Optional `--contrasts` selects conditions using artMS contrast conventions.

`msstats-input.tsv` contains protein, peptide, precursor charge, fragment ion, product charge, isotope, condition, replicate, run, fraction and intensity. artMS aggregates repeated observations and represents missing feature-by-run intensities with `NA`. The separate `spectral-counts.tsv` sums MS/MS counts. Spectral counts and feature intensities measure different quantities.

## Fit contrasts with the original R packages

```sh
java -jar omicsmatic.jar artms quantify --evidence evidence.txt --keys keys.txt \
  --contrasts contrasts.txt --settings artms.yaml --rscript Rscript \
  --r-library /path/to/R/library --out quantified
```

Supply contrasts in the format accepted by artMS. For example, `Cal33-HSC6` on a line requests the signed difference in that order. The optional `--settings` flag accepts a full upstream YAML configuration. The default comes from the installed artMS release. Keep label-free data processing and MSstats enabled. The command copies input files into a temporary directory, directs the original output there, and turns off optional plotting, QC reports and annotation. The resulting `results/settings.yaml` records the effective settings. A source installation is available from the matching Bioconductor release. Install artMS 1.18.0, MSstats 4.8.7 and their dependencies in compatible R libraries. Use `R_LIBS_USER` to add libraries when the two releases are installed separately. [Package documentation](https://biodavidjm.github.io/artMS/reference/artmsQuantification.html)

`results/comparisons.txt` is the original protein-by-contrast table, including fold changes, standard errors and adjusted p-values. The same folder contains the intermediate MSstats input, feature and protein-level data, sample and group summaries, model QC, power and sample-size outputs, and the fitted R object. Inspect `results/runtime.json` for the installed package versions, table counts and output checksums.

**Warnings and recovery.** Exit 3 skips a missing input, R executable or required package. Restore the file or install the edition named in `WARNINGS.md`, then rerun in a new output directory. Exit 2 indicates an invalid setting, failed fit, or absence of any testable contrast. Inspect `original.log`, the run keys and replicate coverage. A verified fit with zero testable contrasts keeps its tables and fitted object in `unreportable/`. When some contrasts have missing tests or nonfinite estimates, successful fits retain the original rows and report their count in `WARNINGS.md`. A new output directory is required on every run.
