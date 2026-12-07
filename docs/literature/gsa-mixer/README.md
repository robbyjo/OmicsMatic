# GSA-MiXeR gene-set heritability

GSA-MiXeR estimates how much SNP heritability belongs to a gene set and compares that share with a baseline model fitted to the same GWAS. P131 used version 2.1.1 for major depressive disorder (MDD) and four genetic factors shared with physical disease. [Nature Genetics study](https://doi.org/10.1038/s41588-026-02735-3) · [Original release](https://github.com/precimed/gsa-mixer/tree/ab28c098d5394b1c95c0f3494915da4e825e0d3e) · [How the paper used the tool](PAPERS.md)

| Task | OmicsMatic command |
|---|---|
| Split GWAS statistics by chromosome and prepare LD files | `gsa-mixer split`, `gsa-mixer prepare-ld` |
| Fit the baseline and full original gene models | `gsa-mixer baseline`, `gsa-mixer full` |
| Perform an independent competitive gene-set test | `gsa-mixer magma` |
| Partition per-SNP heritability and posterior uncertainty across genes and gene sets in Java | `gsa-mixer partition` |
| Recreate the ST5, ST7 and ST9 workbook, including leave-one-gene-out diagnostics | `gsa-mixer report` |
| Audit exploratory and MAGMA-prefiltered results for a tested collection | `gsa-mixer select` |

The first five commands use the pinned upstream programs. The three native operations run directly in Java. The packaged original produced the same LD binaries and 152 fitted numeric parameters as direct execution in the release benchmark. The Java report reproduced all 7,344 data cells, column headings and row ordering in the original schizophrenia workbook. This covers 25 MAGMA-prefiltered sets, 81 positive-ΔAIC sets and 535 genes. [Original benchmark](ORIGINAL.md) · [Workbook comparison](NATIVE-REPORT.json) · [Build and tests](BUILD.json)

**Results for the four public GWAS.** The chromosome 21 and 22 checks used 279,835 reference SNPs and 640 annotated categories per factor. For all 2,560 factor–category combinations, the Java partition returned the same full-model h², baseline h² and fold enrichment as the original. The original tutorial separately supplied 100 posterior draws for 283 categories. Java matched their h² standard errors to within 1.31 × 10⁻¹⁸. The four regional fits used an effective sample size reconstructed from public summary statistics. The study supplement provides the genome-wide results for interpretation. [Numerical comparisons](NATIVE-PARTITION.json) · [Public study data and limitations](PAPERS.md)

**Selection changes interpretation.** The paper lists 665 exploratory results. All 665 had positive ΔAIC, and 655 also had enrichment above one. The other ten meet the released formatter’s exploratory rule but fall below the threshold in the paper’s Methods. Of the 50 conservative entries, six matched an exploratory entry for the same trait, collection and gene set. Per-trait unfiltered MAGMA outputs were unavailable. Reconstructing a conservative decision requires the tested family size. Leave the decision unassessed when that number is unknown. [Published selections](STUDY-TABLES.json) · [Audited native decisions](STUDY-NATIVE-SELECT.json)

**Warnings and action.** Exit 3 means an input or required original runtime is unavailable. Restore the named component, then rerun in a fresh output directory. Exit 2 means a command or scientific input failed validation. Check the diagnostic and original stage log. For posterior uncertainty, supply per-SNP draws from the same fit. For a competitive test, check the number of genes mapped onto the supplied LD reference and the specific family of tested sets. The regional tests used independently sourced GO annotations. Private DrugBank memberships and the investigator-certified MDD-only data are outside this regional rerun. The study’s published results for both are included. [Original commands and diagnostics](ADAPTER.md) · [Native commands and field definitions](NATIVE.md)
