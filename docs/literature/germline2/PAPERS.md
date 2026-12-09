# GERMLINE2 in the 250-paper review

The 250 checksum-verified full texts contain one GERMLINE2 study. Ringbauer, Huang and colleagues used version 1.0 to test whether long shared haplotypes could be detected after downsampling and imputing ancient human genomes. They report **zero segments between the four test individuals** across the settings they tried. They attribute the low power to phase-switch errors in the imputed genotypes. [Nature Genetics article](https://doi.org/10.1038/s41588-023-01582-w) · [Supplementary Note 10, PDF pp. 27–30](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=27) · [Corpus audit and P078 paragraph hashes](SOURCE-ROLES.json)

## Published benchmark

Four high-coverage individuals associated with the Afanasievo culture (I2105, I3950, I5273 and I5279) supplied six pairwise comparisons. The authors assembled a reference from 3,756,564 filtered transversion sites. IBIS called 157 segments longer than 4 cM, and visual review removed 23, leaving 134. The study describes 50 independent downsampling replicates per depth for whole-genome data (2×, 1×, 0.75×, 0.5×, 0.25× and 0.1×) and for 1240k capture (2×, 1×, 0.75× and 0.5×). The authors evaluated the 5–6, 6–8, 8–12 and >12 cM ranges. [Supplementary Note 5, PDF pp. 12–14](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=12)

**Historical run status: SKIPPED.** The study gives the GERMLINE2 version and aggregate negative result. The reviewed supplement, linked repository and figure source data yielded zero complete replicate input sets with the original GERMLINE2 settings and outputs. Replaying the historical comparison requires the four-sample phased replicates, map and variant choices, exact GERMLINE2 arguments and retained truth intervals. The eight Extended Data Figure 2 worksheets contain precision and sensitivity data for ancIBD and IBIS. The genome-wide Zenodo archive contains ancient-DNA ancIBD calls. Only two of the four benchmark identifiers appear exactly as written in this release, with five calls between them. Neither resource supplies the 134-interval benchmark. With zero predicted intervals, GERMLINE2’s precision has a zero denominator. [Figure 2 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM9_ESM.xlsx) · [Author code tree](https://github.com/hringbauer/ancIBD/tree/96cba990b29fde5b0e2a8275a05463a34e86e898) · [Published segment release](https://doi.org/10.5281/zenodo.8417049)

The article names classic GERMLINE 1.5.3 as a separate comparator. Supplementary Note 10 describes SNP filtering, genotype extension and slice mismatch tolerances under classic GERMLINE. It gives no equivalent GERMLINE2 flag grid. The GERMLINE2 settings below are specified for this validation. [Study](https://doi.org/10.1038/s41588-023-01582-w) · [GERMLINE2 v1.0](https://github.com/gusevlab/germline2)

## Reanalysis of released Hazleton data

The authors separately released phased examples for six people from Hazleton (I12439, I12440, I12438, I12896, I21390 and I30300). We projected the chromosome 3 imputed VCF and chromosome 20 HDF5 genotypes into Oxford HAPS in their original sample order. All records at duplicated physical positions were excluded, and each retained biallelic SNP had two called alleles per person. The chromosome 3 target panel intersects the supplied target list with its genetic map. The chromosome 20 target panel uses eligible HDF5 records. The high-INFO panels use the whole released chromosome input and apply INFO >0.8 and 0.01 < reference allele frequency < 0.99. On chromosome 3 this selects loci beyond the target list. [Author-distributed inputs and immutable restoration commands](STUDY-REFERENCES.json) · [Marker counts, discarded partial words and generated-input hashes](STUDY-INPUTS.json)

We ran each panel at 1 cM with one gap (default), then at 4 cM with zero, one or two gaps and with one gap in haploid mode. The table counts **between-person** segments, with default within-person matches in a separate column. All seven output fields, including cM, both identifiers and multiplicity, matched for native Java, the packaged upstream adapter and direct GERMLINE2 v1.0 in all 20 comparisons (60 executions). Each engine emitted 929 rows across these overlapping configurations. [Full comparisons and output hashes](STUDY-COMPARISON.json)

| Panel | Markers | Default between | Default within | 4 cM, 0 gaps | 4 cM, 1 gap | 4 cM, 2 gaps | 4 cM, haploid |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Chr3 target | 76,636 | 199 | 11 | 0 | 20 | 41 | 0 |
| Chr3 high INFO | 102,890 | 309 | 15 | 8 | 54 | 55 | 3 |
| Chr20 target | 28,714 | 107 | 1 | 0 | 24 | 32 | 0 |
| Chr20 high INFO | 4,737 | 22 | 1 | 2 | 9 | 12 | 2 |

The authors provide seven chr20 ancIBD intervals spanning 462.637 cM across seven pairs. For each interval we measured the union of same-pair GERMLINE2 calls across its genetic coordinates. At default settings the chr20 target panel covered 270.007 cM and at least half of five of the seven intervals. Of the 107 between-person GERMLINE2 calls, 88 were at least half covered by a published interval. With a 4 cM minimum and one permitted gap, all 24 reported calls were at least half covered, yet they spanned only 142.060 reference cM and left each of the seven intervals less than half covered. Allowing two gaps increased coverage to 293.436 cM, with four reference intervals at least half covered. These measurements quantify agreement between callers on the released Hazleton cohort. [Seven author-released intervals](https://github.com/hringbauer/ancIBD/blob/a8e0e9b0b476666f30b6884975859dc079a07287/docs/test/example_hazelton.ch20.tsv) · [Reference evidence for every setting](STUDY-COMPARISON.json)

The separate genome-wide release contains 952,655 rows. Using exact person identifiers, four of the six Hazleton people occur in that release, with 65 pairwise segments across the genome, including two on chr3 and three on chr20. The default target-panel calls covered at least half of each of those five intervals. The chromosome 20 example includes all six samples and gives a different set of seven reported intervals. [Release](https://doi.org/10.5281/zenodo.8417049) · [Exact-label screening and interval comparisons](STUDY-COMPARISON.json)

## Reproduction

Restore the ten files into one reference directory using the generation-pinned `restore` commands in the reference manifest, then build the public panels and run the comparisons. The preparation step requires Python with NumPy and h5py. The comparison steps use the Python standard library, Java 21, the packaged JAR and the unmodified upstream Linux executable. Supply fresh output paths and set `JAR` and `G2` to the corresponding absolute paths. [Reference manifest](STUDY-REFERENCES.json) · [Upstream installation](ORIGINAL.md)

```sh
python tools/literature/germline2/study_inputs.py refs empirical
python tools/literature/germline2/study_run.py empirical runs "$JAR" "$G2"
python tools/literature/germline2/study_compare.py refs empirical runs study-comparison.json
```
