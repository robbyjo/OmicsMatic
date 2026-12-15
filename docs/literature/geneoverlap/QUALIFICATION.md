# GeneOverlap comparison with Bioconductor

The Java command calculates the probability of an intersection at least as large as the observed one given the set sizes and background. Changing the background can change this enrichment P value and the conditional odds ratio while leaving the Jaccard similarity unchanged.

The Nature Genetics study used Jaccard similarity in constructing human brain meta-modules and tested additional disease and amyloid signatures. The AJHG study tested enrichment of differentially expressed genes in psychiatric susceptibility gene lists. The Nature gut atlas reports an 18,485-gene background for its marker comparisons. [Brain study](https://doi.org/10.1038/s41588-024-01961-x) · [Organoid study](https://doi.org/10.1016/j.ajhg.2025.07.020) · [Gut atlas](https://doi.org/10.1038/s41586-024-07571-1)

Comparisons use GeneOverlap 1.34.0, 1.50.0 and the recovered historical 0.99.3 edition. The brain study reports 1.34.0. The organoid Methods give no edition. The gut atlas reports 0.99.0, whose exact source remains unresolved. The original command checks the selected package version, records its R version and reports a missing edition with exit 3. [Runtime comparisons and historical sources](RUNTIME.md) · [Native numerical comparisons](NATIVE-COMPARISON.md)

The controls cover membership order, contingency counts, one-sided Fisher P values, conditional odds ratios, Jaccard similarity, and rectangular and self-comparison matrices. Cases include empty sets, repeated genes, exact zeros and ties. The original adapter calls the package's heatmap function. [Original-package comparison](check_original.R) · [Native oracle](native_oracle.R) · [Matrix comparator](compare_matrices.py) · [Command examples](../../geneoverlap.md)
