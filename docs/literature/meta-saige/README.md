# Meta-SAIGE for rare-variant gene–phenotype associations

P106 used Meta-SAIGE to combine study-level variant scores and sparse linkage-disequilibrium matrices, and to test rare-variant associations across UK Biobank and All of Us. The authors released phenotype-level association tables and a separate chromosome 7 example with the cohort inputs needed to run the estimator. [Paper](https://doi.org/10.1038/s41588-025-02403-y) · [Association tables](https://doi.org/10.5281/zenodo.17292561) · [Publication software](https://doi.org/10.5281/zenodo.17292443)

| Input | Command | Output |
| --- | --- | --- |
| Cohort scores, marker metadata, and per-gene LD | `meta-saige run` | Original R gene-mask and Cauchy tests, coverage and runtime diagnostics |
| Per-mask P values | `meta-saige combine-masks` | Native Cauchy combination of the supplied mask values for each chromosome/gene |
| Deposited gene and mask results | `meta-saige scan-results` | Significant associations at the exome and cross-phenotype cutoffs using reported Cauchy rows |

Build with `gradlew executableJar` and run `java -jar build/cli/omicsmatic-0.4.1.jar meta-saige --help`. The two native operations run on Windows and Linux with the packaged Java application. The R adapter requires the pinned source and the authors’ SKAT fork. [Original adapter and recovery](ADAPTER.md) · [Native commands](NATIVE.md)

**When interpreting the public results**, use `scan-results` to query the released combined statistic. Some deposited component values exceed one. The native commands retain their coordinates, mask labels and exact printed values in `invalid-p-values.tsv`. The mask combination for an affected gene is unavailable. Its independently reported Cauchy row can still be queried. The publication release can also print an adjusted mask P value while combining its unadjusted value. [Study and release comparison](PAPERS.md) · [Original implementation](https://github.com/leelabsg/META_SAIGE/blob/83700615c97d1b0eb2603378af64b9a37c2e2465/R/MetaSAIGE.R#L327-L342)
