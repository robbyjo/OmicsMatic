# Detecting and comparing ancient human relatedness

The catalog records eleven tool uses across three studies. The ancIBD 0.5 pair caller runs through the original software. The Java summary processes supplied segment calls. Both commands have independent comparisons with upstream. The eight other tools below have source-reviewed roles and await implementation or runtime validation. [Commands](NATIVE.md) · [Original HMM controls](ORIGINAL-PAIR.json) · [Native summary controls](NATIVE-SUMMARY-CONTROLS.json) · [Paragraph-level evidence and exclusions](SOURCE-ROLES.json)

## P071 · Kinship in the Shaanxi and Shanxi samples

| Tool | Use and version evidence |
| --- | --- |
| READ | Version 2 estimated the degree of kinship from genome-wide pairwise mismatch proportions normalized within analysis groups. The study used 50-Mbp blocks to estimate uncertainty and 20-Mbp windows to distinguish siblings from parent–offspring pairs. |
| lcMLkin | On a frequency-filtered and LD-pruned SNP panel, the authors called genotype likelihoods using the bundled `SNPbam2vcf.py`. They estimated the probabilities of sharing zero, one or two alleles by descent and calculated the relationship coefficient. The software edition is unspecified. |
| KIN | Its hidden Markov model provided an independent check on relationships through the second degree in Huangchengtai. The edition is unspecified. |
| ancIBD | The authors used chromosome-merged GLIMPSE2 imputed data to check close kinship and investigate extended sharing. They counted and summed segments longer than 12 cM. The Reporting Summary identifies ancIBD 0.5. |

The paper reports genotype posterior probabilities above 0.99, a maximum gap of 0.0075 and blocks with more than 220 SNPs. That last description gives a count without a distance denominator. The original 0.5 summary uses a strict SNP-per-centimorgan density cutoff. The HMM’s IBD-state posterior and the genotype posterior are separate probabilities. These distinctions matter when translating the published description into command settings. The historical P071 segment call requires its original imputed data and parameters. [P071 Methods](https://doi.org/10.1038/s41586-025-09799-x) · [Nature Reporting Summary, page 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12711557.1/41586_2025_9799_MOESM2_ESM.pdf#page=2)

## P078 · An ancient-DNA benchmark and an empirical survey

| Tool | Role |
| --- | --- |
| ancIBD | The authors benchmarked detection on downsampled data, screened imputed ancient genomes and summarized sharing. The runtime paragraph specifies v0.5. Figure 3a plots counts and summed lengths of segments over 12 cM. |
| IBIS | On downsampled diploid data, IBIS screened for segments with few opposing homozygotes. The authors evaluated precision and recall across coverage levels. |
| IBDseq | The benchmark compared calls based on cumulative marker-level IBD likelihood ratios across the downsampled data. |
| GERMLINE | The original caller supplied a phased-data comparison. The Supplementary Notes document its settings and results. |
| GERMLINE 2 | A separate benchmark evaluated the second caller. Some tested settings yielded few or no calls. |
| ped-sim | The authors simulated 100 replicates per degree of relationship for Figure 3b. The empirical observations in Figure 3a came from ancIBD. |

The paper describes the density filter as removing segments below 220 SNPs per cM. The 0.5 summary selects segments strictly above its configured threshold, including at the default of 220. Its separate segment-length thresholds also use strict inequalities. For sample selection, the paper required the maximum genotype posterior to exceed 0.99 at 70% or more of a chromosome 3 panel. The HMM controls and the comparison to the complete deposited segment table cover distinct steps. [P078 paper](https://doi.org/10.1038/s41588-023-01582-w) · [Supplementary comparisons, pages 27–30](https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM1_ESM.pdf#page=27) · [Empirical summary comparison](P078.md)

## P025 · Kinship among ancient specimens

The authors used KIN on 1240k target sites for specimens with coverage above 0.05×. AuthentiCT or hapCon_ROH provided contamination estimates. After merging data from specimens assigned to the same individual, they repeated the KIN analysis. The Methods give no KIN edition. [P025 Methods](https://doi.org/10.1038/s41586-024-08420-x)

## Excluded mentions

P078 discusses KIN’s ability to detect relatives at lower coverage without documenting a KIN run. In P169, READ denotes the TCGA rectum adenocarcinoma cohort. Six further articles use capitalized “Germline” in a biological description, assay title or another workflow name. Each excluded candidate has its own paragraph fingerprint and reason in the source record. [Source census](SOURCE-ROLES.json)
