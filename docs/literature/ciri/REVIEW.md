# Measured CIRIquant benchmarks

The cardiac study deposited a junction-by-library count matrix and a separate worksheet of the loci it analyzed. Applying the published expression filter to all **134,712 junctions in 40 left-ventricle libraries recovered all 1,500 tested junction identifiers exactly**. The CIRIquant method paper used a different benchmark, comparing sequencing with quantitative RT-PCR in six fetal tissues. Its plot supports the reported negative correlation, although the release does not pair each qPCR observation with its CIRIquant abundance. [Cardiac paper](https://doi.org/10.3390/cells12212578) · [GSE198945](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198945) · [CIRIquant method](https://doi.org/10.1038/s41467-019-13840-9)

## Cardiac expression and recurrence

The deposited CIRIquant 1.2 matrix contains 5,388,480 library-by-junction entries. Of these, 457,004 have positive support. There are 20 control and 20 heart-failure library labels. One control identifier occurs twice when the plate and library suffix are removed. The denominator here is libraries. The paper’s Methods and the deposited matrix give 134,712 raw junctions. Its Results prose gives 134,713. [Count audit](REVIEW-CARDIAC.json)

Table S5A requires at least five reads in at least half of the 40 libraries. The sensitivity to changing this cutoff by one library can be read directly from the measured counts. [Complete identity and cutoff comparison](REVIEW-HEART-PUBLISHED.json)

| Minimum libraries with five reads | Junctions retained |
| ---: | ---: |
| 19 | 1,632 |
| 20 | 1,500 |
| 21 | 1,376 |

Using the printed nominal P values in S5A recovered all 213 S5B identifiers, including 175 labeled up and 38 down. S5B's caption also mentions a fold-change threshold. Only 185 of its 213 rows have an absolute printed log2 fold change greater than one. Eleven S5A rows have a printed adjusted P value below 0.05. All 40 rows highlighted in S5C occur in S5B. The P-value comparison uses the authors’ reported tests. The independent calculation from deposited counts evaluates the abundance and prevalence filter. [Published worksheet comparison](REVIEW-HEART-PUBLISHED.json)

Five additional package profiles use one positive BSJ read as the library-level detection criterion. Prevalence is then evaluated separately across the two conditions. At one of 20 libraries, 78,664 junctions occur in controls, 99,100 in heart failure, and 43,052 in both. At 20% prevalence, an inclusive threshold finds a union of 21,378 junctions. A strict threshold finds 16,442. At all 20 libraries, the union is 92 with zero shared junctions. The comparator computed the frequency distribution independently from the original count matrix, then checked all intersections, cohort totals, recurrence counts and subset summaries. [Five profile results](REVIEW-COHORT.json)

## Original matrix helper

Two observed HEK293 chromosome 1 GTFs from SRR3479243 and SRR3479244 contain 84 and 285 circles. Their union has 359 circles, including ten shared between the preparations. In the union matrix 349 library–circle entries are absent in one source GTF and receive the source helper’s missing-value encoding. The Java release and original v1.1.3 Python 2.7 helper produced byte-identical results for all four CSVs under each of four manifests. Those manifests cover forward and reversed input order, subject metadata, and one library. The 16 comparisons check the library summaries, annotations, BSJ counts and junction ratios. [Matrix guide](MATRIX.md) · [Measured comparison](REVIEW-MATRIX.json) · [Original runtime and sample records](ORIGINAL.md)

## Quantitative RT-PCR in the method paper

The fetal source data contain 87 circle-specific qPCR observations from adrenal, heart, kidney, intestine, lung and stomach. The original sequencing counts, log2-transformed without library-depth adjustment, have a Pearson correlation of −0.648 with Ct. CIRIquant’s measured quantity in Supplementary Figure 3 is log2 abundance in counts per million. Its printed Pearson correlation is −0.79 with P = 3.8 × 10⁻¹⁸. Independent analysis of the printed marks gives correlations from −0.791 to −0.786 across four spacing choices. Between 56 and 63 distinct mark centers could be resolved. Overplotting and the PDF raster prevent recovery of all individual pairs. The CIRI2 panel prints −0.71 and its visible mark centers give −0.711 to −0.699. The deposited qPCR rows and plot-derived observations are available at separate resolutions. [Fetal source study](https://doi.org/10.1186/s13059-015-0690-5) · [Figure and source measurements](REVIEW-PUBLISHED.json)

The method paper also reports 46,984 circles from 20 paired liver tumor and adjacent-tissue samples. In Figure 6f, each qPCR group has 14 visible points. Reading the vector marks against the printed scale gives approximate median relative levels of 70.0 for adjacent tissue and 3.90 for tumor. The figure provides group membership without pairing identifiers. Supplementary Table S4 has 17 linear-to-circular and 47 circular-transcript-usage switching entries. Of the 64 rows, 55 have a printed nominal P below 0.05, all 64 have a printed adjusted P below 0.05, and 25 have printed adjusted values below the corresponding nominal values. The available release supports checking what was displayed and tabulated. It lacks the complete per-library junction inputs that would reproduce the historical fit. [CIRIquant paper and supplements](https://doi.org/10.1038/s41467-019-13840-9) · [Figure and table audit](REVIEW-PUBLISHED.json)

The first release comparison used JAR `5a67254d…`. After the original-runtime configuration argument changed, JAR `7e99dede…` reran all ten measured profiles. Its 16 CSV products matched the original Python helper and all 24 recurrence tables matched the independent checks. The recovery records identify the original document versions, the privately retained scientific source tables and the qualified package used for each comparison. [Reference generations](REVIEW-REFERENCES.json) · [Final release replay](REVIEW-FINAL.json) · [Retention receipt](REVIEW-RETENTION.json)
