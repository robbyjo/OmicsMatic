# Numbat in the 250-paper catalog

P117 used Numbat to assign somatic copy-number clones in single-cell RNA sequencing from one 64-year-old female adrenal donor. It mapped those calls onto general and focused cell-type embeddings. A scan of all 250 frozen articles found one application in Methods paragraph 66 and its original method citation, reference 68. The article reports **“Numbat (2.6)”**. No corresponding release was identified in the original package history. Numbat 1.4.2 is the separately qualified comparator. [P117](https://doi.org/10.1038/s41588-026-02737-1) · [Numbat method](https://doi.org/10.1038/s41587-022-01468-y) · [Corpus audit](SOURCE-ROLES.json)

## What the authors ran

The Methods describe integration of expression and allele evidence without preselecting cells for CNVs. The archived notebook loads a fitted donor object. It calls the mutation history, phylogenetic heatmap and single-cell tree methods, selects bulk clones with more than 50 cells, and plots copy-number profiles using a minimum log-likelihood ratio of 10. It inspects entropy for segments 13a, 22a, 8a and 9a. The article reports chromosome 13/22 losses and 8/9 gains. Cell matching uses the first 16 barcode characters and a donor prefix. Clone 1 is normal, clone 2 aberrant, and unmatched cells are “Other”. The code computes each fraction over all donor cells bearing that embedding’s cluster label, including Other. It substitutes zero for an undefined fraction when drawing an empty cluster. [Archived code](https://doi.org/10.5281/zenodo.20258071) · [Pinned notebook](https://gitlab.com/MaksimovDenis/adrenalglandscatlas/-/blob/5eb548cf9eaa330819fe6441bebefdacbb2dfbf1/Adrenal2/HumanAdult/ClonalAnalysis.Rmd)

## Recovered findings

We read all 48 printed normal and aberrant counts in Supplementary Fig. 31 and independently checked each of the 24 cluster totals against the institutional atlas. All totals matched. The focused embedding is a subset of the general embedding. [Original vector figure](https://ndownloader.figshare.com/files/59789183) · [Author atlas](https://adameykolab.hifo.meduniwien.ac.at/cellxgene/filecrawl/2026_NatGen_Kastriti_Maksimov) · [Figure counts](STUDY-FIGURE.json) · [Atlas audit](STUDY-ATLAS.json)

| Fig. S31 scope | Clusters | Normal cells | Aberrant cells | Total |
|---|---:|---:|---:|---:|
| General cortex and mesenchyme, panel b | 16 | 812 | 381 | 1,193 |
| Focused embedding, panel c | 8 | 338 | 173 | 511 |
| Three general zona reticularis clusters grouped by the figure bracket | 3 | 466 | 7 | 473 |
| Focused ZR2 | 1 | 142 | 3 | 145 |

The paper describes three aberrant zona reticularis cells. Both focused ZR2 and general ZR2 have three. The general figure additionally records two aberrant ZR1 cells and two aberrant ZR3 cells. General VSMCs have 11 aberrant cells among 18. Focused TRANS-TFPI2-USP53 has 37 among 50, whereas TRANS-RGS5 has zero among 41 and TRANS-STEAP4 has zero among 33. These observed groups support comparison of clone frequencies. Lineage direction remains an interpretation of the study. [Fig. 4 and study discussion](https://doi.org/10.1038/s41588-026-02737-1) · [Fig. S31](https://doi.org/10.6084/m9.figshare.25158701.v1)

The public all-cell matrix has 60,146 cells from 11 donors, including 1,387 cells from the selected donor. Of these, 194 have no adrenocortical group assignment, yielding 1,193 for panel b. The cortex matrix contains 39,985 cells. Its focused labels identify 511 of the same donor’s cells, with 682 outside that embedding. The cluster totals reconcile with every printed clone pair, so Other is zero for every displayed cluster. Both the general H19 cluster and focused ProlCS/PROG cluster contain zero donor cells. [Public H5AD metadata](STUDY-ATLAS.json)

## Running the released-data check

`numbat clone-composition --input counts.tsv --out result` accepts tab-separated columns `embedding, cluster, normal, aberrant, other`. A cell-labelled input uses `embedding, cluster, cell, clone`. Use `NA` for an unknown count. The packaged workflow preserves missing denominators and reports an undefined fraction for an empty cluster. The publication’s plotting script draws those empty fractions as zero.

On the authorized host, use `study_metadata.py STAGE` to read only the required H5AD observation vectors by byte range. Obtain the checksum-pinned S31 PDF and use Poppler `pdftotext -bbox` to prepare `refs/fig31.bbox.xml`. Then run `study_figure.py STAGE`, `Rscript --vanilla study_oracle.R STAGE` and `study_package.py STAGE JAR --sha256 SHA256`. The independent R check executes all four published counting and fraction expressions on anonymous frequency expansions of the figure. These counters contain no original patient barcodes. [Packaged comparisons](STUDY-PACKAGE.json) · [Reference recovery](STUDY-REFERENCES.json) · [Private study recovery](STUDY-PRIVATE-RETENTION.json)

**Human donor inference remains unavailable.** The published H5AD files provide expression and annotation, including the group denominators above. Their metadata omit donor clone assignments, haplotype counts and posteriors. Both the GitLab tree and the 226-entry Zenodo archive omit the fitted Numbat object loaded by their notebooks. The files use different donor aliases and contain identical expressions for the four cluster statistics. Original genotyping, fitting and per-cell clone trees require additional inputs. Raw human reads require approval from the EGA data access committee. Study tables, published figures and verified observation metadata remain privately recoverable on the authorized host. [EGA access](https://ega-archive.org/datasets/EGAC00001003383) · [GEO processed data and mouse reads](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253852) · [Author archive](https://doi.org/10.5281/zenodo.20258071)
