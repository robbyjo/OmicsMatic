# Link chromatin accessibility to gene expression

Run `snapatac links` to fit the window-based model in Java. Run `snapatac links-r` with the same input files to call the original SnapATAC 1.0.0 function. Both model a peak's accessibility in each cell as a function of the expression of the specified gene in that cell. Supply the expression measurements on the scale used for the analysis. [Original predictGenePeakPair implementation](https://github.com/r3fang/SnapATAC/blob/249f163482c6e4032233ae8dc46a911741de781a/R/predictGenePeakPair.R)

```sh
java -jar omicsmatic.jar snapatac links --matrix binary.mtx --features peaks.tsv --cells cells.tsv --expression expression.tsv --windows windows.tsv --out window-links
java -jar omicsmatic.jar snapatac links-r --matrix binary.mtx --features peaks.tsv --cells cells.tsv --expression expression.tsv --windows windows.tsv --rscript /path/to/Rscript --out original-window-links
java -jar omicsmatic.jar snapatac links-pairs --matrix binary.mtx --features peaks.tsv --cells cells.tsv --expression expression.tsv --pairs eligible-pairs.tsv --out pair-links
```

| Input | Contents |
| --- | --- |
| `--matrix` | Matrix Market coordinate matrix. Rows are features in `peaks.tsv` order. Columns are cells in `cells.tsv` order. Use binary accessibility. |
| `--features` | Tab-separated header `feature chromosome start end strand`. Use a unique feature identifier, matching chromosome names, integer closed coordinates and a strand of `+`, `-` or `*`. Convert a BED start to a closed coordinate by adding one. |
| `--cells` | One column headed `cell`, with one unique cell identifier per matrix column. |
| `--expression` | First column headed `cell`, followed by one numeric column per gene of interest. Include each matrix cell exactly once. Row order may differ from matrix order. A missing expression value (`NA`) omits that cell from that gene's fit. |
| `--windows` | Header `gene chromosome start end strand`. Supply one explicit interval per gene, including the exact width and strand used to construct it. Centered ranges near chromosome starts may have a negative lower endpoint. |
| `--pairs` | Header `gene feature`. Each row names a gene column and a matrix feature. Supply the eligible pairs in the desired order. Repeated rows produce repeated fits. |

The window-based commands select overlaps on the same chromosome with compatible strands. A wildcard strand matches either sign. Features touching an interval endpoint overlap, and the selected features retain their matrix order. The original function then removes peaks with zero total accessibility. Empty selections and selections that reduce the original matrix to one peak can fail. Check the source coordinates and genome build, and inspect `WARNINGS.md` when an analysis fails. The historical P153 default notebook retained dimensions for singleton slices. Its behavior can therefore differ from the released function on those inputs. [P153 study](https://doi.org/10.1038/s41588-026-02695-8) · [Authors' K562 Xu analyses](https://github.com/anderssonlab/scE2G_analysis/tree/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/2.Prediction/K562_Xu)

Each fit uses a binomial model with a logit link, an intercept and one expression coefficient. The window-based commands report a two-sided Wald P-value for a positive coefficient and set the P-value to one for a negative coefficient. The native command records the number of overlapping and positive-coverage features for every successfully processed window in `link-summary.tsv`. The R function can accept fractional accessibility between zero and one and warn about noninteger successes. Original convergence and boundary warnings affect the interpretation of a reported coefficient or standard error.

P153 also compared models on explicitly selected pairs. The authors restricted ABC candidates to distance below 1,000,000 bp and retained E2G intervals overlapping an ABC interval with the same target gene and chromosome. They binarized ATAC counts, aligned RNA barcodes to ATAC cell order, discarded genes without expression, normalized RNA by library size with Seurat's log transform, and reconciled gene identifiers with their GENCODE v43 mapping. Supply the resulting identifiers and values to `links-pairs`. It fits those rows in order with binary accessibility and reports the two-sided P-value for either direction. The separate default K562 Xu workflow used a centered window of **500,000 bp total width**. [Study methods](PAPERS.md)

All three commands write `links.tsv`. The coordinate columns identify the tested feature. `beta` is its fitted log-odds coefficient per unit of gene expression, `stde` is its standard error, `zvalue` is the Wald statistic, `Pval` is the mode-specific P-value and `logPval` is its negative base-10 logarithm. A constant predictor can leave the slope undefined and stop the source fit. Exit 2 identifies a failed fit or invalid input. Exit 3 identifies a missing input or original runtime. Inspect the warning or R diagnostic, correct the input or runtime, and rerun to a new output directory.
