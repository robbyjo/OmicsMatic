# Souporcell in the developmental atlas and the donor demultiplexing study

## P008 developmental single-cell atlas

The authors used Souporcell to assign cells from multiplexed developmental libraries to donors after ambient RNA correction. They also applied Scrublet as a separate doublet screen. The Methods give no Souporcell version. The [frozen article anchors](../vireo/SOURCE-ROLES.json) identify the relevant paragraph. [Article](https://doi.org/10.1038/s41586-025-09875-2)

The public study metadata list 34 sequencing runs, 102 FASTQ links and 64 processed STARsolo archives. The processed file names and the authors’ code tree did not identify the original Souporcell run directories, genotype calls or matching donor table. Reanalysis from raw reads would require reconstructing the original per-library inputs and comparing the resulting assignments against a matching author release. The published expression matrices do not provide per-locus reference and alternate allele counts. [ArrayExpress release](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15475) · [Authors’ analysis repository](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187) · [Source inventory](PAPER-AVAILABILITY.json)

## P032 cross-well donor assignment

The authors ran unversioned Souporcell per well and used its `shared_samples.py` utility to reconcile donors across wells. They describe comparing output VCFs. Running the original matching program also requires the paired allele-count matrices and row-ordered assignment table from each well. The GEO series lists processed expression and guide-assignment data. The five Zenodo ZIP central directories contain a downstream donor table and analysis code. Their file lists do not identify the complete original per-well inputs. The R analysis reads the published donor table at line 92. [Article](https://doi.org/10.1038/s41586-024-08314-y) · [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278572) · [Authors’ Zenodo release](https://doi.org/10.5281/zenodo.13924126) · [ZIP evidence](P032-ARCHIVE.json) · [Cross-well matching](MATCH.md)

**Published output recovered.** The donor table contains 249,799 unique well–barcode pairs from eight wells. Only 215,468 bare barcodes are distinct, so the well identifier must be retained when joining records. The authors supplied two named donor labels and the missing value `NA`. Three per-cluster likelihood columns describe local clusters. The published cell status and final donor label are separate fields. [Public table inventory and cross-tabulation](PAPER-AVAILABILITY.json) · [Pinned original and restoration command](P032-PUBLIC-REFERENCE.json)

| Published status | Donor A | Donor B | Missing donor | All |
| --- | ---: | ---: | ---: | ---: |
| Singlet | 103,546 | 111,207 | 6,799 | 221,552 |
| Doublet | 0 | 0 | 15,299 | 15,299 |
| Unassigned | 1,123 | 2,141 | 9,684 | 12,948 |

**Historical replay remains unavailable for both studies.** P032’s counts can be reproduced from its deposited table. A new per-well match requires the original VCF, `ref.mtx`, `alt.mtx` and `clusters.tsv` for each of two wells. For P008, obtain the original per-library allele evidence, tool settings and donor mappings before assessing assignment agreement. Independent human donor benchmarks exercise the software on separate public datasets.

To refresh the inventories, run `python tools/literature/souporcell/p032_sources.py --help` to recover the two pinned public members, then run `python tools/literature/souporcell/paper_availability.py AUTHOR_CSV summary.json`. The first script verifies the released member bytes against CRC32 and SHA256. It reads the ZIP central directories remotely and does not claim verification of every full archive.

## Independent human validation

The packaged commands were also compared with the original release on public human PBMC data and on barcodes from two separately sequenced HipSci cell lines. Those controls quantify how often a donor received a confident assignment and how often those assignments matched known source labels. [Human comparisons and low-coverage limitations](HUMAN-BENCHMARK.md)
