# Independent repeat-pileup and manual-verdict comparison

The packaged `reviewer pileup-summary` reproduced 481,878 checked table cells from 163 unchanged human SVGs. These included the 133 figures released for the REViewer methods paper and 30 figures rendered with v0.2.7 from one HG002 sequencing assay under five settings. Four distinct HG002 loci had independent phased assembly evidence for both alleles. All eight displayed sizes agreed with that evidence. [Packaged comparison](REVIEW-PACKAGE.json) · [Independent calculations](REVIEW-DIRECT.json)

## What the figures measure

The independent comparator parsed the SVG as XML and measured positions directly on its original ten-pixel base grid. For each haplotype it checked the copy label, repeated reference rectangles and per-base reference sequence together. Within each motif band it evaluated the displayed colored read segments, their opacity and gray rectangles and base letters. The 163 figures contained 292 haplotype panels, 344 visible bands and 36,758 reference positions. The comparator counted 414,565 unique-haplotype color-matched bases, 187,121 ambiguous-haplotype color-matched bases and 23,058 gray bases. Gray includes mismatches and soft clips. A displayed base can have contributions from many reads. A copy count depends on the genotype and locus graph used to draw the figure. [Geometry comparator](../../../tools/literature/reviewer/review_geometry.py) · [Original method](https://doi.org/10.1186/s13073-022-01085-z)

## Published 12-analyst challenge

The authors released 133 genotype figures at 14 loci, the ExpansionHunter and PCR-based classifications, and 12 manual classifications per genotype. The archive contains one set of figures from the original methods study. Its creation predates the study-pinned P179 implementation. The 3,325 corresponding cells in the PDF article's supplementary workbook and the GitHub TSV agreed after case and numerical-format normalization. [Article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC9367089/) · [Pinned figure release](https://github.com/broadinstitute/StrPileups/tree/6902c07af6bc8b3501fb48e298edc767941a5199)

`reviewer review-verdicts --input Table-S1.tsv --out review` accepts a tab-separated table with Sample, Locus, PCR_verdict, EH_verdict and consecutive Analyst1 through AnalystN fields. The four supported categories are normal, intermediate, full-expansion and double-expansion. Matching ignores capitalization. The operation writes recorded genotypes and modes, per-locus agreement, per-analyst agreement and totals. It reports ties and preserves all tied modes in the output. Complete classifications are required for every row.

| Comparison | Recovered result |
|---|---:|
| Unanimous manual four-class votes | 98 of 133 genotypes |
| At least three dissenting votes | 9 of 133 |
| Equal-frequency modal votes | 2 genotypes |
| Mean dissenting votes per FMR1 genotype | 0.9375 |
| ExpansionHunter versus PCR, using all four classes | 98 of 133 |
| ExpansionHunter versus PCR, Figure 4d definition | 114 of 133 |
| Unanimous votes among the 114 Figure 4d matches | 94 |
| Unanimous votes among the 19 Figure 4d differences | 4 |
| ExpansionHunter versus PCR, all loci normal versus expanded | 121 of 133 |
| Mean manual matches per analyst, all loci normal versus expanded | 121.75 of 133 |

Figure 4d grouped all expansions together at FMR1 and C9orf72. The remaining loci used the original four classes. Dissent counts always used the recorded four-class votes. The all-locus binary analysis is a separate calculation. Two FXN figure-metadata files report 11 reviewers matching PCR where all 12 votes in the workbook agree with PCR after case normalization. Calls described by bounds or text remain categorical. These selected challenge genotypes do not provide an unselected clinical error rate. [Verdict calculations](../../../tools/literature/reviewer/review_verdicts.py) · [Publisher's paper](https://doi.org/10.1186/s13073-022-01085-z)

The disease-repeat SVG sizes agreed with the worksheet’s ExpansionHunter sizes for 114 of 133 complete genotypes and 200 of 236 alleles. Of the 19 differing genotypes, 16 occurred at TBP and one each at AR, ATXN1 and FXN. Selecting FXN's GAA band is important because its first band depicts an adjacent poly-A repeat. The identical total of 114 in the Figure 4d PCR comparison comes from a different calculation. Use the original per-sample genotype file and exact graph to establish how a figure was generated. [Released figures and annotations](https://github.com/broadinstitute/StrPileups/tree/6902c07af6bc8b3501fb48e298edc767941a5199)

## Orthogonal repeat evidence

The authors' NA12878 assembly table reports sizes in base pairs. Thirty of 36 diploid repeat genotypes agreed exactly with ExpansionHunter, as did 66 of 72 individual allele lengths. Four genotypes differed by one repeat unit and two had larger differences. At the latter two loci, ATXN10 and RFC1, the authors describe read support for a second allele while the assembly reports a homozygote. The FMR1 supplementary table records 44 alleles from 29 Coriell samples and explicitly leaves five allele structures unascertained. The authors report 38 of 44 interruption configurations agreed with laboratory TP-PCR. The supplementary table contains the inferred structures and nominal sizes. An independent reconstruction of the authors' 38 calls would also require per-allele reference interruption assignments. [Original study and supplementary tables](https://pmc.ncbi.nlm.nih.gov/articles/PMC9367089/)

A separate public HG002 PCR-free, paired-end 250-bp assay supplied actual v0.2.7 plots for AR, CACNA1A, CSTB, DMPK, GIPC1 and HTT. The five technical profiles used seeking, streaming, CRAM, a matching 750-bp extension for an alternative graph-alignment run, and a sex-default control. All 66 represented allele sizes across these repeats and settings agreed with both their source genotype and REViewer metrics. The 66 independent depth calculations agreed within 0.005 of the printed metrics. Technical reruns share one individual and targeted reads.

At CACNA1A, CSTB, DMPK and GIPC1, the repeat plus 20 flanking reference bases on either side was completely covered by GIAB tandem-repeat Tier 1. Independently applying the subject's phased PASS variants on each GRCh38 haplotype and counting the longest run of the exact catalog motif yielded all eight displayed sizes. AR lacked complete Tier 1 coverage, and the compound HTT graph fell outside this single-repeat test. This benchmark establishes allele-length agreement within these specific callable intervals. It does not measure pathogenic expansion sensitivity. [Assembly comparison](../../../tools/literature/reviewer/review_truth.py) · [Assay and truth sources](../expansionhunter/ORIGINAL.md)

## Reproduction and restoration

The comparison scripts recover manuscript items by full SHA-256 and the published plots by their pinned archive. `review_acquire.py ROOT --original RESTORED_ORIGINAL_STAGE` selects the published figures and copies the bounded HG002 truth inputs and plot outputs. Use a privately marked feature directory. `review_compare.py ROOT` computes the direct comparison. Adding `--jar JAR` invokes both packaged operations and checks every output field. The cloud receipt supplies the immutable method-article generation and restore command. Private retention includes the input figures, published phenotype classifications, actual HG002 technical plots, all scientific output TSVs and their verification receipts. [Acquisition](../../../tools/literature/reviewer/review_acquire.py) · [Comparison](../../../tools/literature/reviewer/review_compare.py) · [Reference restore](REVIEW-REFERENCES.json) · [Private readback](REVIEW-RETENTION.json)
