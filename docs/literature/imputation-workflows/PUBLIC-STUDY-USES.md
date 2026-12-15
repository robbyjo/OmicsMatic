# Genotype imputation in the 250-paper catalog

These studies use two hosted services, two phasing or imputation programs and a genotype-file utility. A reference-panel release identifies the genotypes used for imputation. An estimated imputation R² describes a variant in the resulting cohort. An empirical r² compares imputed dosage with separately observed genotypes. Matching one quantity or release does not establish the other two.

## Michigan Imputation Server

Nine papers contain 12 cataloged uses. P213 describes two stages. R039 describes three cohorts.

| Study | Operation and scope |
|---|---|
| P073 | AIDA submitted 477,889 post-QC variants using the high-coverage GRCh38 1000 Genomes panel, all populations. The study required imputation R² > 0.8 before population-specific filtering. [Methods ¶53](https://doi.org/10.1038/s41588-024-02019-8) |
| P152 | Imputed randomized UK Biobank array batches against TOPMed Freeze 8. After merging batches and selecting participants, the authors required MAC > 5 and MACH r² > 0.3. The local command lets users select hard genotype or dosage for MAC. [Methods ¶35](https://doi.org/10.1038/s41588-024-01930-4) |
| P192 | The KOBS arm removed or aligned mismatched alleles before Eagle 2.4 phasing and Minimac4 imputation against HRC r1.1 2016. The separate METSIM arm used the TOPMed host. [Methods ¶11, ¶13](https://doi.org/10.1016/j.ajhg.2024.10.001) |
| P203 | Imputed East Asian genotypes by chromosome with the 1000 Genomes Phase 3 East Asian panel, then merged and filtered the results. The authors call the subsequent 0.3 threshold “LD R2” and report approximately six million autosomal SNPs. [Methods ¶11](https://doi.org/10.1016/j.ajhg.2024.09.001) |
| P213 | The inherited OneK1K genotype resource used Michigan, Minimac4 and HRC. A separate chromosome X analysis sent non-PAR (PLINK chromosome 23) and PAR (chromosome 25) through separate Michigan/HRC/Minimac4 runs after matching the PAR markers to the reference. Y haplogroups came from observed Y markers. [Methods ¶9, ¶36](https://doi.org/10.1016/j.ajhg.2026.04.003) |
| P219 | TwinsUK combined array data, checked orientations and frequencies, and specified HRC r1.1 2016, EUR, Eagle 2.3 phased output and the service’s QC-and-imputation mode. [Methods ¶15](https://doi.org/10.1016/j.ajhg.2024.07.010) |
| P243 | Three cohorts were imputed separately using European settings, GRCh37 HRC, Eagle 2.4, Minimac4 and a 0.3 rsq filter. One cohort required a prior hg18 conversion. [Methods ¶14](https://doi.org/10.1016/j.ajhg.2024.05.017) |
| R039 | SPARK used Michigan v1.7.3, Eagle 2.5, Minimac4 and TOPMed. The paper required MAF > 0.001 and R² > 0.6. The released examples instead apply 0.005 < ALT frequency < 0.995 at the same quality threshold. ALSPAC used previously imputed HRC data after ShapeIT and kept MAF ≥ 0.01. MCS used previously imputed TOPMed data and retained MAF ≥ 0.01, R² ≥ 0.8 and genotype missingness ≤ 3%. The article calls the MCS service Michigan. The cohort documentation names the TOPMed host. [Methods ¶87, ¶102–103](https://doi.org/10.1038/s41586-025-09542-6) · [SPARK code](https://github.com/vwarrier/SPARK_iWES2_imputation/blob/82941c8d026c322bd1f1c0902c16fc728882e4d0/Postimputation/Readme.md#L2-L28) · [MCS release](https://cls-genetics.github.io/docs/MCS.html) |
| R043 | IBDverse used a TOPMed reference on the Michigan service and removed variants with imputation quality below 0.3. The local filter applies the supplied Minimac Rsq because the article does not specify an archive field. [Methods ¶64–65](https://doi.org/10.1038/s41586-026-10627-z) |

## TOPMed Imputation Server

Eight papers explicitly describe the host or the provenance of a released genotype field. A paper whose only TOPMed connection is a reference panel does not establish a service run. P024 and P104 describe related brain cohorts and overlapping preprocessing.

| Study | Operation and scope |
|---|---|
| P024 | Genotyped frozen brain samples on the Infinium Psych Chip and checked inputs against TOPMed, then phased and imputed on the service. Post-QC European analyses required autosomal biallelic variants, imputation R² > 0.8, HWE P ≥ 10⁻⁶, missingness ≤ 0.02 and an ancestry-specific ALFA MAF ≥ 0.01. [Methods ¶65–66](https://doi.org/10.1038/s41586-025-09573-z) |
| P074 | Imputed Global Screening Array genotypes from aortic-valve transcriptomic donors using the server with TOPMed-r2. Excluded MAF < 0.01 or imputation quality < 0.3. [Methods ¶48](https://doi.org/10.1038/s41588-025-02417-6) |
| P104 | The brain atlas phased and imputed Psych Chip genotypes on the TOPMed host after reference checks. The paper reports 1,384 donors with passing genotype and single-nucleus RNA data and a sample-level missingness cutoff of 0.05. [Methods ¶36](https://doi.org/10.1038/s41588-026-02733-5) |
| P168 | British South Asian proteomics samples used the multi-ancestry TOPMed-r3 hg38 reference. The study selected biallelic autosomes using MAF > 0.01, INFO > 0.7, <10% missingness and HWE QC at 10⁻¹⁵. It treated dosages outside [0,0.1], [0.9,1.1] and [1.9,2] as missing and excluded individuals with >10% missing calls. Its final proteomics/genotype analysis also applied kinship, ancestry and covariate exclusions. [Methods ¶53](https://doi.org/10.1038/s41588-026-02697-6) |
| P192 | METSIM’s 6,738 unrelated participants underwent duplicate and allele review, orientation corrections, Eagle 2.4 phasing and Minimac4 imputation against TOPMed-r2. KOBS used the Michigan/HRC workflow above. [Methods ¶13](https://doi.org/10.1016/j.ajhg.2024.10.001) |
| R015 | The article attributes LIBD imputation to the TOPMed host and an HRC panel. Its separate GTEx arm used IMPUTE2 and 1000 Genomes Phase 1. CMC used HRC with its service unspecified. LIBD genotypes and historical job settings are required to establish the full run. [Methods ¶66](https://doi.org/10.1038/s41588-026-02646-3) |
| R022 | DDD GSA, DDD OmniChip and ALSPAC were imputed separately against TOPMed release r2. The authors retained Minimac4 R² > 0.8 and MAF > 0.01. They do not specify which MAF field supplied the filter. DDD/UKHLS CoreExome used HRC, and GEL supplied sequencing data. [Methods ¶65](https://doi.org/10.1038/s41586-024-08217-y) |
| R042 | The authors selected existing UK Biobank chromosome X genotypes (field 21007) generated using the TOPMed r2 reference. Their autosomal GEL imputation has a distinct origin. [Article and supplementary methods](https://doi.org/10.1038/s41586-026-10532-5) · [UK Biobank field](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=21007) |

## SHAPEIT4, IMPUTE5 and BGENIX

| Study and tool | Operation and scope |
|---|---|
| P019 · SHAPEIT4 | Used MVP Release 4 genotypes previously prephased with SHAPEIT4 4.1.3 and imputed with Minimac4 using TOPMed. These data precede the study’s ancestry and association analyses. [Methods ¶59](https://doi.org/10.1038/s41586-026-10836-6) |
| P123 · SHAPEIT4 | Estimated haplotypes before Minimac4 imputation with a reference of 11,754 Japanese WGS individuals. The article specifies SHAPEIT4 without a patch release. [Methods ¶33](https://doi.org/10.1038/s41588-026-02741-5) |
| R001 · SHAPEIT4 | Phased Denmark and Norway with an international set of 1,041,174 chip-typed participants from 49 countries. The subsequent imputation reference comprised 50,839 sequenced people from 14 countries. [Methods ¶45](https://doi.org/10.1038/s41588-024-01885-6) |
| R040 · SHAPEIT4 | Phased BioBank Japan replication genotypes before Minimac4, then excluded variants with imputation quality < 0.7 or MAF < 0.01. The Reporting Summary identifies 4.1.2. [Methods ¶49](https://doi.org/10.1038/s41586-025-10054-6) · [Reporting Summary, p. 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM2_ESM.pdf) |
| R042 · SHAPEIT4 and IMPUTE5 | The released UK Biobank GEL autosomal genotype data used chromosome-wise SHAPEIT4 4.2.2 phasing without a phasing reference, then IMPUTE5 1.1.4 with genomic chunks, sample batches and 78,195 GEL reference individuals. The study selected existing genotypes. The source of its chromosome X data is listed above. [Supplementary Note 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13391353.1/41586_2026_10532_MOESM1_ESM.pdf) |
| P180 · IMPUTE5 | Masked the Illumina 1M markers in one Armenian genome, compared a GRCh38 1000 Genomes reference with one supplemented by 35 Armenian genomes, and evaluated measured genotype versus imputed ALT dosage using squared Pearson correlation. SHAPEIT5 supplied the reference phasing. The article does not specify an IMPUTE5 release. [Methods ¶32](https://doi.org/10.1016/j.ajhg.2024.10.022) |
| R036 · IMPUTE5 | For the UK Biobank arm, IMPUTE5 1.2.1 separately imputed the paternal and maternal haplotypes against HRC using `--out-ap-field`. AP retains an ALT probability per haplotype. The Estonian replication used SHAPEIT5 and IMPUTE5 with a 2,695-person Estonian WGS reference. That passage gives no separate IMPUTE5 version. [Methods ¶92, ¶116](https://doi.org/10.1038/s41586-025-09357-5) · [Released UK Biobank imputation step](https://github.com/RJHFMSTR/THORIN/blob/b726e12994eff9d61c23be2dc68dcce1e85ee914/pipeline/step4_impute_haplotypes/step2_imputation.sh) |
| R037 · IMPUTE5 | TPMI imputed genotypes using 1,498 sequenced Taiwan Biobank participants and retained INFO > 0.7 and MAF > 0.01. The released script names IMPUTE5 1.1.5 and requests genotype probabilities. SHAPEIT5 provided the preceding phasing. [Methods ¶35](https://doi.org/10.1038/s41586-025-09350-y) · [Pinned TPMI script, lines 9–17](https://github.com/TPMI-Taiwan/tpmi/blob/4095899922ba9a49e1bf6727b55b6558a6ebac51/2.2-Imputation/Imputation.sh#L9-L17) |
| R003 · BGENIX | The authors randomly selected 50,000 non-Finnish Europeans for an LD reference and describe BGENIX 1.1.7 and QCTOOLS 2.0.8 jointly creating the genotype BGENs. BGENIX indexes records and selects variants. Sample subsetting is a separate operation. [Methods ¶56](https://doi.org/10.1038/s41588-024-01884-7) |

## OneK1K chromosome X coordinates and the measured reference

The P213 authors used GRCh37 chromosome X PAR1 at 60,001–2,699,520 and PAR2 at 154,931,044–155,260,560 (one-based, inclusive). Their imputation used two groups, PAR and non-PAR. Their eQTL results distinguish PAR1 and PAR2. The local split and join preserve sample order, chromosome labels, genotype ploidy, annotations and allele strings. They operate before or after a user-managed imputation workflow. [P213 Methods](https://doi.org/10.1016/j.ajhg.2026.04.003) · [Released downstream analysis](https://github.com/ballouzlab/sex_diffs/tree/288aed6bfe9e3e85cdd2956612e4f2db553047d3)

We read Tables S18 and S19 from the deposited workbook. All 269 association rows fell inside the region named in the table. Table S18 has 32 rows across 15 distinct allele keys, including four male PAR1 associations. The article reports five male PAR1 associations. Table S19 has 237 rows across 196 allele keys, with 124 male non-PAR associations and 113 female non-PAR associations across two expression models. These are association rows, so the same allele can recur across cell types and models. [Supplementary workbook in mmc2.zip](https://pmc-oa-opendata.s3.amazonaws.com/PMC13277697.1/mmc2.zip) · [Regional counts](P213-region-checks.tsv)

On a separate public sample, we selected every published lead position and a ±10,000-base window around each of the four PAR endpoints from the 1000 Genomes Phase 3 chromosome X VCF. This preserved all 2,504 donors. Among 211 distinct OneK1K allele keys, 209 occurred with identical coordinate, REF and ALT in this reference. Those corresponded to 267 of 269 study association rows. The two unmatched keys were X:84,211,461 A→G and X:118,707,826 C→T. This comparison measures reference coverage at the published positions. Participant-level OneK1K calls and historical server returns would be needed for imputation or eQTL replication. [Original Phase 3 reference](https://1000genomes.s3.amazonaws.com/release/20130502/ALL.chrX.phase3_shapeit2_mvncall_integrated_v1b.20130502.genotypes.vcf.gz)

| Region | Phase 3 VCF records | Distinct matched study alleles |
|---|---:|---:|
| PAR1 | 934 | 11 |
| PAR2 | 292 | 4 |
| Non-PAR | 660 | 194 |

The real panel contains an exact marker at the inclusive PAR1 end, 2,699,520. For the other endpoints the nearest observed positions were 60,020, 154,930,725 and 155,260,478. A separate 12-record coordinate fixture checks each endpoint and its immediate neighbors using PLINK-style chromosome labels 23 and 25. On the real VCF, positional queries in bcftools and an independent reader returned the same complete records for both partitions. The checker verifies the two packaged partitions against the original fields and verifies that rejoining restores the original header, sample order and all rows. It needs Python 3, Java and a bcftools build that supports indexed HTTPS queries. The supplement must have SHA-256 `ff5ec4ff7c64092080266d8622011c36f60b8f7a5915a199b78b2eb90d58e31d`. [Portable comparison](../../../tools/literature/imputation_p213_check.py)

```sh
python3 tools/literature/imputation_p213_check.py --jar omicsmatic.jar --out p213-check
```

## Measured local QC and accuracy

For a chromosome 22 benchmark, 103 European 1000 Genomes Phase 3 participants supplied measured diploid genotypes and 400 different participants supplied an imputation reference. Of 3,269 selected sites, 116 were presented as array markers and 3,153 were withheld. Original Minimac4 4.1.6 produced the returned dosages. Every local comparison below uses the same 103 participants and the same ordered alleles unless it explicitly selects a subset. These people and this marker set differ from the original study cohorts. [Phase 3](https://www.internationalgenome.org/category/phase-3/) · [Original Minimac4 release](https://github.com/statgen/Minimac4/releases/tag/v4.1.6)

| Local operation | Result on this panel |
|---|---|
| Michigan `result-qc` | Of 3,269 records, SPARK’s paper criteria retained 1,435, the released SPARK script retained 1,314, ALSPAC retained 1,459, MCS retained 924 and IBDverse retained 1,953. |
| Michigan `filter-ukb-array` | The strict P152 thresholds retained 1,103 sites with hard-call MAC and 1,158 with dosage MAC. Both counts used the same 103 diploid participants and the same supplied Minimac R2 field. |
| TOPMed `audit` | With dosage-derived MAF, 924 records passed the R022 study rule. Across the 3,153 withheld sites, 809 passed. Of those, 651 had measured empirical r² greater than 0.8. [R022 study](https://doi.org/10.1038/s41586-024-08217-y) |
| TOPMed `concordance` | Matched 336,707 sample–variant pairs to the measured diploid truth. A separate Python calculation and the archived base R calculation agreed within 1.12 × 10⁻¹⁵ on empirical r², RMSE, dosage frequency and truth frequency. Constant dosage or truth vectors have undefined r². |
| TOPMed `hardcall-p168` on the full benchmark | Applying only the published dosage-to-call and participant rules gave 18,323 missing out of 336,707 calls. 102 of 103 participants had ≤10% missing calls. |
| TOPMed `hardcall-p168` on selected sites | A separate sensitivity selected 1,057 sites using printed Minimac MAF > 0.01, R2 > 0.7, pre-conversion hard-call missingness <10% and HWE P ≥ 10⁻¹⁵. At these sites 7,181 of 108,871 dosages fell outside the allowed intervals, and 89 participants passed the sample rule. The selected quality field is specific to this benchmark. Raw P168 genotypes and its historical QC decisions are required to reproduce the study’s analysis. [P168 Methods](https://doi.org/10.1038/s41588-026-02697-6) |

R022 provides actual cohort-level evidence downstream of its server jobs. Table 14 reports that DDD GSA QC reduced 9,572 participants and 616,543 variants to 9,534 participants and 474,926 variants **before imputation**. Table 17 gives seven final score sizes spanning 640,232–831,015 variants **after cross-cohort and score overlap**. The per-cohort post-imputation yield cannot be recovered from these denominators. Using Table 10’s 20 printed DDD/GEL versus ALSPAC regression coefficients and standard errors, the largest absolute difference in two-sided Wald P was 0.000484 and the largest 95% interval endpoint difference was 0.00000189. [R022 supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC11634775.1/41586_2024_8217_MOESM4_ESM.xlsx) · [Released analysis code](https://github.com/QinqinHuang/NDC_polygenic/tree/ac418268b564f4e7be73a20df4587dac3df6bc19)

**Historical hosted analyses were skipped.** Reproducing them requires a user-authorized service account, eligible inputs, the applicable reference/pipeline releases and original job settings or archived outputs. The local checks reported here used public source files, measured reference genotypes and an archived independent Minimac return.
