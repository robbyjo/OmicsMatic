# HapNe-IBD in the Armenian population study

Hovhannisyan and colleagues used hap-IBD to detect shared haplotype segments, discarded segments shorter than 3 cM, and used HapNe-IBD to infer recent haploid effective population size in four modern Armenian groups. Supplementary Figure S15 displays 100 generations. Figure 3C uses MSMC for a separate timescale. P180 is the only direct HapNe application in the 250 audited full texts. [Paper and methods](https://doi.org/10.1016/j.ajhg.2024.10.022) · [Corpus audit](SOURCE-ROLES.json)

**The original study inputs end at the genotype stage.** The public release contains two biallelic VCFs for 36 sequenced participants and separate PLINK files for 23 chip-genotyped participants. It does not supply the S15 participant roster, statistical phase, hap-IBD segments, arm histograms, HapNe version, configuration, seed or numerical trajectories. The authors describe SHAPEIT5 and the 1000 Genomes Phase 3 reference for other haplotype analyses. We used that phasing approach for a new calculation on the complete sequenced cohort. Use the figure estimates for what the paper reported and the separate source/package comparisons to assess this implementation. [Genotype deposit](https://doi.org/10.6084/m9.figshare.27277578.v1) · [Reference record](STUDY-REFERENCES.json)

## What the figures show

Participants in the study’s collection reported that all four grandparents came from the same region. The authors sequenced 34 people and added two previously published Armenian whole genomes. They analyzed ancient genomes for separate historical questions. Figure S15 identifies four modern populations and gives time in generations. The 25-year generation interval specified for MSMC does not establish a calendar transformation for S15. [Study design](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/)

The published centerlines show little visible change over 100 generations. The Sasun centerline and its shaded interval lie below the three others. We calibrated all four logarithmic vertical axes against their labelled ticks and sampled the blue centerline and light outer band. Each panel has its own scale. These are approximate readings of a 1,269 × 727 pixel raster. The caption calls the centerline an MLE. The archived HapNe plotting function draws the median of bootstrap trajectories and shades its interquartile and 95% intervals. The original plotting code was not deposited. [Figure S15, PDF page 16](https://pmc-oa-opendata.s3.amazonaws.com/PMC11739871.1/mmc1.pdf#page=16) · [Calibration and uncertainty](STUDY-FIGURES.json) · [All 400 readings](STUDY-FIGURE-S15.tsv) · [HapNe plotting source](https://github.com/PalamaraLab/HapNe/blob/1c0d794ff6b733823a5cfce49ebdac039a0534a1/src/hapne/output.py)

## Reanalysis of the original sequenced participants

Table S1 assigned every deposited WGS participant to a group. Eleven were Western, 13 Central, seven Eastern and five Sasun. The separate 23-person SNP array included Western, Central and Eastern participants and had no Sasun participants. We used the 36-person WGS panel consistently across the four groups. The paper specifies adding array data for its allele-sharing analysis but gives no equivalent roster for S15. The denser published WGS VCF contains 855,508 loci and over 9.5 million unphased heterozygous calls, so direct segment detection requires new statistical phase. [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11739871.1/mmc2.xlsx) · [Prior full VCF inventory](../finestructure/P180-PHASE-INVENTORY.json)

Phasing used GRCh37, SHAPEIT 5.1.1, a 2,504-person 1000 Genomes Phase 3 reference, the GRCh37 Beagle genetic map, one thread per chromosome and seed 15052011. We retained biallelic SNPs with at most 1% missingness, Hardy–Weinberg P ≥ 10⁻⁶ and MAF ≥ 0.001, then required matching coordinates and alleles with the reference. Four previously validated chromosome phases were reused. Across all 22 autosomes, 838,427 phased SNPs preserved all 30,183,372 measured diploid dosages. Each population was partitioned into the 39 original GRCh37 chromosome arms with PLINK2 and within-group MAF ≥ 0.01. The original hap-IBD caller used its defaults, followed by the paper's inclusive 3 cM cutoff on reported lengths. Within-person HBD was excluded. The upper edge of the historical histogram is 20.5 cM. [Genotype preparation](../../../tools/literature/hapne_ibd/study_phase.py) · [Segment calculations](../../../tools/literature/hapne_ibd/study_segments.py)

| Population | People | Retained segments ≥3 cM | Pairs sharing ≥1 retained segment | Segments ≥10 cM | Longest, cM | Published S14 center mark, cM |
|---|---:|---:|---:|---:|---:|---:|
| Western | 11 | 123 | 14 of 55 | 15 | 22.216 | 3.727 |
| Central | 13 | 33 | 28 of 78 | 0 | 7.432 | 3.612 |
| Sasun | 5 | 141 | 10 of 10 | 20 | 26.734 | 3.945 |
| Eastern | 7 | 10 | 7 of 21 | 0 | 7.915 | 4.083 |

One Western tract and three Sasun tracts exceeded the histogram’s upper edge. Figure S14 presents box plots and describes bars as standard errors. The underlying averaging units and observations were unavailable. The median lengths of individual recalculated segments were 5.232, 4.363, 5.090 and 4.762 cM for Western, Central, Sasun and Eastern, respectively. Preserve this distinction when comparing the reported distribution with the reanalysis. [Figure S14, PDF page 15](https://pmc-oa-opendata.s3.amazonaws.com/PMC11739871.1/mmc1.pdf#page=15) · [Per-group comparisons](STUDY-COMPARISON.json)

## Demographic estimates

| Population | Figure S15 center at generation 50, approximate | Reanalysis at generation 1 | Reanalysis at generation 50 | Reanalysis at generation 100 |
|---|---:|---:|---:|---:|
| Western | 628,582 | 16,200 | 126,473 | 135,681 |
| Central | 346,223 | 166,883 | 166,879 | 166,885 |
| Sasun | 160,844 | 3,441 | 15,063 | 17,560 |
| Eastern | 345,897 | 160,842 | 160,838 | 160,842 |

**Sasun ranked lowest in both analyses across all 100 generations.** Western had the highest published centerline, while Central had the highest reanalysis median. The published and recalculated 95% bands did not overlap in any of the 400 population–generation comparisons. A single pair contributed 53.0% of retained Sasun cM and 36.6% of Western cM. The difference in trajectories cannot be assigned to a specific factor from the deposited data.

Direct original and packaged-original results agreed byte for byte for the fitted quantile files and bootstrap matrices in all eight runs. This compared 89,200 bootstrap estimates and 3,500 reported quantile values across the two horizon settings.

**Small segment counts limit the demographic comparison.** The original source reported division warnings when estimating variance in sparse or empty arm/bin cells. The new fits used all 39 arms, diploid cohort sizes, HapNe 1.20240807 regularised inference, a minimum modelled length of 0.03 Morgans, seed 25180, and 100 bootstrap replicates. The release default `t_max=125` returns 100 graphable generations. A second fit with `t_max=100` returns 75. The original paper does not state its estimator configuration. [All source and published intervals](STUDY-COMPARISON.tsv) · [Numeric checks and bootstrap comparisons](STUDY-COMPARISON.json)

The packaged Java VCF splitter preserved every phased genotype across 156 study partitions, totaling 27,322,819 calls after population and arm filters. All 6,240 native histogram cells matched an independent count and the packaged original histogram script. The production JAR SHA-256 is `93380a9155d594258c4c250d31c3fced268f3cc564c67498100ffc8a7bd5a1e9`. [Packaged preprocessing](STUDY-PACKAGE-PREP.json)

## Recovery and replay

The exact versioned Figshare DOI declares CC BY 4.0 in DataCite and publicly lists five files. Figshare's API leaves its license field blank. The original measured genotypes and individual genomic results remain on the private research host. The reusable reference receipt identifies the generation and full checksum of each newly selected **1000 Genomes** reference slice. Each contains 2,504 public reference participants and zero study participants. [DataCite rights](https://api.datacite.org/dois/10.6084/m9.figshare.27277578.v1) · [Public recovery](STUDY-REFERENCES.json) · [Private scientific retention](STUDY-PRIVATE-RETENTION.json)

To restore the five Figshare inputs, select the exact filenames under `figshare_files` in the public reference receipt, retrieve each listed `download_url`, and verify the published MD5 and byte size. The prior source comparison gives the SHA-256 for each full file. The private restoration inventory records the previously retained local copies for authorized users. [Original file checksums](../admixtools/P180-COMPARISON.json) · [Versioned file list](STUDY-REFERENCES.json)

Run `study_phase.py` with the denser deposited VCF, the prior fineSTRUCTURE reference receipt at `refs/STUDY-REFERENCES.json`, and the new manifest via `--reference-manifest`. The four earlier phases can be restored from prior private results or regenerated from the primary Phase 3 VCFs. Supply the source arm definition and the qualified hap-IBD JAR to `study_segments.py`. Run `study_fits.py` for the two horizons, then `study_package.py`, `study_figures.py --extract` and `study_results.py`. The figure reader uses the original supplementary PDF. Each script accepts `--help`. [Study scripts](../../../tools/literature/hapne_ibd) · [Previous phasing and public map pins](../finestructure/STUDY-REFERENCES.json)
