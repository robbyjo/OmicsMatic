# P201 · Local alternative splicing in three Indonesian populations

Ibeh and colleagues used SUPPA2 to enumerate local splice events from Ensembl GRCh38 release 110 and calculate sample-specific percent spliced in (PSI) from Salmon 1.9.0 transcript TPM. The cohort comprised 115 male whole-blood samples, with 19 Korowai (KOR), 48 Mentawai (MTW) and 48 Sumba (SMB) participants. P201 was the sole SUPPA application identified in the 250 source articles. [Study](https://doi.org/10.1016/j.ajhg.2024.09.004) · [Corpus verification](SOURCE-ROLES.json)

## Published analysis and access

The authors’ script pins SUPPA2 2.3 and Python 3.10. Its `generateEvents` call requests strict boundaries with `-e SE SS MX RI FL -b S`, generating seven event classes. The paper evaluates SE, A3, A5, MX and RI. The two additional reference classes are alternative first and last exons. The released shell example runs `psiPerEvent` on SE. The methods extend PSI quantification to all five reported classes. The deposited SUPPA command file contains these two operations. [Pinned shell script](https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/blob/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/Differential_AS/SUPPA2_prelim_run.sh)

The study selected protein-coding and lincRNA genes, required less than 5% missing exon PSI per sample and mean TPM above 1 within a population, and restricted differential testing to events observed in every group. The reported fractional regression used a quasibinomial logit model with RNA integrity, sequencing batch, donor age and estimated proportions of six blood cell types. The authors required |ΔPSI| ≥ 0.1 and FDR < 0.05. Their R code fits regression models, removes non-estimable tests and applies Benjamini–Hochberg adjustment per modeled trait. The population comparisons and covariate corrections belong to the authors’ analysis. [Methods](https://doi.org/10.1016/j.ajhg.2024.09.004) · [Analysis code at the reviewed revision](https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/tree/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/Differential_AS)

**Original whole-blood PSI and differential testing were skipped.** The published code loads local cohort TPM, PSI, event, expressed-gene and metadata files. Data S1 and the linked Figshare deposit supply downstream results and sQTL statistics. Re-estimating individual PSI or the three differential comparisons requires authorized cohort quantifications, matching covariates and the tested-event set. [Study data availability](https://doi.org/10.1016/j.ajhg.2024.09.004) · [Figshare](https://melbourne.figshare.com/projects/Profiling_genetically_driven_alternative_splicing_across_the_Indonesian_Archipelago/204111)

## Published whole-blood results

The article states that 38,144 events occurred in all three populations, 1,337 in exactly two, and 1,002 in exactly one. These give a union of **40,483** events. The three population totals and the three published population-specific counts identify each pair-only intersection algebraically. [Original text and figure audit](STUDY-PUBLISHED.json)

| Exclusive population membership | Events |
|---|---:|
| KOR only | 121 |
| MTW only | 434 |
| SMB only | 447 |
| KOR and MTW only | 159 |
| KOR and SMB only | 187 |
| MTW and SMB only | 991 |
| All three | 38,144 |

**The printed event totals and the figures disagree.** Calibrating the 35 event-class bars in supplementary Figure S1B–F against their respective linear tick marks gives an estimated 39,504 events in all three populations. Allowing 0.02 PDF points of error on each bar height and axis span gives a combined range of 39,485–39,524. Reading the five all-three bars in main Figure 1B against its labeled 10 to 10,000 logarithmic ticks gives approximately 28,187. These graphical estimates and the 38,144 reported in the text are recorded separately. The deposit lacks the complete event list needed to resolve the difference. [Main article and Figure 1](https://doi.org/10.1016/j.ajhg.2024.09.004) · [Supplementary figures](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568790.1/mmc1.pdf) · [Digitization and bounds](STUDY-PUBLISHED.json)

| Contrast | Significant event incidences reported | Distinct genes from Figure 1C | Nonempty gene intersections across event classes | Genes named in Table S3 enriched terms |
|---|---:|---:|---:|---:|
| MTW–SMB | 419 | 376 | 12 | 50 |
| KOR–MTW | 515 | 449 | 13 | 0 |
| KOR–SMB | 738 | 609 | 16 | 122 |

The three event counts sum to 1,672 contrast-event incidences. Figure 1C counts genes within each contrast. All 41 displayed gene intersections could be digitized to within 0.04 of an integer gene. Table S3 lists genes participating in significantly enriched terms. A zero there denotes the absence of such terms. The receipt also inventories all released GO and KEGG sheets in S1–S3. [Published checks](STUDY-PUBLISHED.json) · [Data S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568790.1/mmc2.zip)

### DNM3 exon 17

The released Ensembl annotation places the 12-base exon at chr1:172323329–172323340 on the plus strand. Direct SUPPA2 and Java both generate `ENSG00000197959;SE:1:172308839-172323329:172323340-172379018:+`. The sole inclusion transcript is the paper’s ENST00000627582.3, and its reported skipping transcript ENST00000367731.5 belongs to the four-transcript denominator. The paper reports exon-17 exclusion of 22.5%, 7.6% and 7.5% in KOR, MTW and SMB, respectively. Those cohort percentages require the unavailable expression or junction counts for independent re-estimation. [Article](https://doi.org/10.1016/j.ajhg.2024.09.004) · [Reference and supplement reconciliation](STUDY-PUBLISHED.json)

For rs10752946, both released sQTL tables give β = 0.554947 and nominal P = 6.52751 × 10⁻⁷. Table S4 supplies beta-adjusted P = 0.000353443, matching the rounded β and significance quoted for DNM3. The corresponding LeafCutter phenotype is `1:172370311:172415294:clu_15485_-`. Its boundaries differ from the SUPPA exon-17 event. Table S7 reports R² = 0.7330 and FDR = 5.93 × 10⁻¹⁸ for the local-ancestry association at chr1:172407492. These measurements come from the published junction and ancestry analyses. [Data S1 reconciliation](STUDY-PUBLISHED.json)

## Full reference and measured-expression verification

The original 2.3 runtime, packaged original adapter and Java implementation agreed on all **297,986** strict events, 568,345 inclusion transcript memberships, 1,208,754 denominator memberships and 1,258,907 browser-track exon records. Counts were SE 56,820, A3 24,202, A5 21,641, MX 10,349, RI 10,555, AF 129,143 and AL 45,276. The five downstream classes total **123,567 reference events** before expression and cohort filters. [Packaged study comparison](STUDY-NATIVE.json)

Two independent measured GEUVADIS lymphoblastoid RNA-seq samples, ERR188021 and ERR188088, supply 200,401 Salmon 0.8.2 GENCODE v27 transcript TPMs each. Both native Salmon matrices matched every input TPM. Exact transcript keys matched none of the 163,798 denominator transcripts in the five-class Ensembl 110 event file because its keys lack the version suffixes carried by these quantifications. The explicit stable-ID profile removes transcript versions, preserves the GENCODE pseudoautosomal suffix and matches 117,906 denominator transcripts. This is a cross-annotation sensitivity analysis in a separate population and tissue. [Bioconductor source](https://bioconductor.org/packages/3.24/data/experiment/src/contrib/tximportData_1.42.0.tar.gz) · [Measured-expression coverage](STUDY-MEASURED.json)

Of 123,567 reference events, 65,098 had complete transcript membership under stable-ID matching. Across the two samples, 25,911 complete event/sample cells had zero total TPM, and 104,285 had finite PSI. DNM3 exon 17 had finite PSI for both samples. All 494,268 event PSI and total-TPM entries in each ID profile agreed numerically between direct SUPPA2, the packaged original and Java, including every missing value. The four packaged-original output files were byte-identical to direct SUPPA2. Two Java stable-ID outputs used different numeric text formatting with zero parsed numerical difference. Independent transcript sums and ratios had maximum absolute differences of 1.82 × 10⁻¹² TPM and 5.55 × 10⁻¹⁶ PSI. [Direct calculation](STUDY-MEASURED.json) · [Package qualification](STUDY-NATIVE.json)

## Reproduction and recovery

Restore the paper PDFs, Data S1 and original release-110 GTF from the exact generations in the reference receipt. The receipt gives sources and checksums for the three pinned analysis scripts. Restore the two GEUVADIS quantification and command files to their sample directories under `tximportData/inst/extdata/salmon`. The independent Bioconductor archive includes the two-sample metadata and package description. The original 2.3 source and runtime are documented in the original-tool guide. [Study source generations](STUDY-SOURCE-REFERENCES.json) · [Original runtime](ORIGINAL.md) · [Private scientific result readback](STUDY-PRIVATE-RETENTION.json)

From a fresh study directory, decompress the reference GTF and run source `generateEvents` with the pinned arguments above and output prefix `original-full/events`. Run `study_measurements.py ROOT` to completion before `study_package.py ROOT JAR --out FRESH_DIRECTORY`. The latter verifies both full-annotation engines and both measured expression profiles. Run `study_published.py ROOT` with PyMuPDF 1.26.7 for the publisher figures and supplemental workbook audit. [Measurement verifier](../../../tools/literature/suppa2/study_measurements.py) · [Packaged verifier](../../../tools/literature/suppa2/study_package.py) · [Published data verifier](../../../tools/literature/suppa2/study_published.py)
