# Sex concordance in human genotype QC

A discrepancy is a sample-quality flag. Review the reported field, the genotype evidence and the study’s exclusion rule separately. Preserve the original sample identifiers and recorded values. A genotype-based call by itself does not establish a sample swap.

The [PLINK 1.9 manual](https://www.cog-genomics.org/plink/1.9/basic_stats#check_sex) describes the standard X-based check. Split off the pseudoautosomal regions (PAR), assess linkage disequilibrium and use appropriate allele frequencies. The manual gives default X-only calls of female for *F* < 0.2 and male for *F* > 0.8. Neither threshold can be attributed to a paper merely because it names PLINK.

## Documented PLINK checks

**[P192 · Finnish adipose cohorts](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568758/#sec2.2).** Before imputation in KOBS, the authors dropped monomorphic, unmapped and strand-ambiguous SNPs, sites with Hardy–Weinberg *P* < 10⁻⁶ and sites with >2% missing calls. They compared genetic and reported sex with PLINK 1.9. The article prints `--sex-check`. PLINK documents `--check-sex`. The eight KOBS participants refer to the single-nucleus demultiplexing subset. RYSA and METSIM refer back to this QC procedure. The section gives no X-specific marker list, cutoffs or number of exclusions for sex discordance.

**[P203 · Cross-ancestry brain QTLs](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568756/#sec2.5).** The authors used PLINK to infer sex from SNPs and excluded two discordant East Asian samples from downstream analysis. A separate QTLtools `match` check found no RNA–DNA identity mismatches. The [preceding section](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568756/#sec2.4) reports zero ancestry exclusions and describes imputed autosomal variants.

The [genotype script](https://github.com/liusihan/population-compare-pipeline/blob/7df0eb9112af0860c2ecb3bf7a5c61aed07bc876/Genotype%20QC%20and%20eQTL%20mapping.sh#L4-L22) splits hg19 PAR and runs `--check-sex ycount 0.2 0.8` without explicit Y thresholds. VCFtools then removes the IDs in `Sex_miss.ID` from chromosomes 1–22 and X. The script does not show how the authors selected that list. [Figure S2a,d](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568756.1/mmc1.pdf#page=5) and the [RNA analysis](https://github.com/liusihan/population-compare-pipeline/blob/7df0eb9112af0860c2ecb3bf7a5c61aed07bc876/RNA-seq_processing.r#L63-L73) document an additional check using XIST expression.

**[P019 · Million Veteran Program](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600940/#Sec27).** The study combined PLINK `check-sex` with sex-chromosome aneuploidy assignments from plate intensities when screening for ambiguous sex. The authors do not give the rule for reconciling the two sources. The autosomal variant filters, four-standard-deviation heterozygosity criterion and KING cutoff of 0.0884 address other QC decisions.

## SPARK and associated cohorts

[R039 · SPARK](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/#Sec22) excluded discordant samples after ancestry selection, alongside those with genotyping rate <98% or excess heterozygosity. It also excluded trios with >5% Mendelian errors. The [author-linked pre-imputation workflow](https://github.com/vwarrier/SPARK_iWES2_imputation/blob/82941c8d026c322bd1f1c0902c16fc728882e4d0/Preimputation/Readme.md#L8-L55) documents the following sequence.

1. Keep the European ancestry list, run `--geno 0.05`, then `--me 0.05 0.1` with `--mind 0.02`. Remove the `.irem` list and apply `--hwe 0.000001`.
2. Run `--check-sex` without explicit thresholds and `--het` separately on the same QC4 files. Select all rows with `STATUS` equal to `PROBLEM`. That status can also flag an ambiguous call or a missing reported field.
3. Calculate the observed heterozygote fraction from the `.het` counts and identify absolute standardized deviations above three. Combine the two sets of family and individual ID pairs, deduplicate them and pass the result to `--remove`.

The example names an iWES v2 sequencing fileset. Confirm the release, PAR handling and marker list for each cohort before applying it to the article’s Discovery and Replication groups. The authors [assign RICOPILI to iPSYCH pre-imputation QC and PLINK 2.0 to SPARK meta-analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/#Sec27). [ALSPAC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/#Sec31) and [MCS](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/#Sec32) also excluded mismatches. Their respective >3% and >2% sample missingness cutoffs apply to missing data.

## Distinguish related procedures

**[P019 · ROSMAP validation](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600940/#Sec36).** The initial variant call-rate floor was 0.95. Sample exclusions included call rate <0.98, discordance with recorded sex, an inbreeding criterion printed as |*F*| < 0.2 and pairwise relatedness >0.1875. The unusual direction of the inbreeding inequality needs confirmation from the study code. The paper lists it separately from sex discordance. The later 100-marker, five-step, *r*² = 0.1 pruning concerns ancestry projection.

**[P243 · Frontotemporal dementia](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267522/#sec2.4).** The investigators removed potential mismatches using X heterozygosity in cohorts II and III. Cohort I lacked X genotypes, so this comparison was unavailable there. The four-standard-deviation and `PI_HAT` >0.125 rules concern heterozygosity outliers and relatedness, respectively. The [software list](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267522/#sec2.12) includes PLINK 1.9 but leaves the X-check command and thresholds unspecified.

## A study with explicit X and Y criteria

[P210 · Six-biobank recessive association study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13277689/#sec2.5) calculated *F* on the non-PAR portion of chromosome X. The authors allowed [biobank-specific thresholds](https://pmc.ncbi.nlm.nih.gov/articles/PMC13277689/#sec2.2). Their shared guidelines specify removal if **any** of these conditions holds.

- The phenotype file has unknown sex.
- The reported code is female and *F* ≥ 0.6.
- The reported code is male and *F* < 0.6.
- *F* > 0.6 and fewer than 100 Y calls are present.

At exactly 0.6 the female criterion applies and the low-Y criterion does not. A count of exactly 100 Y calls clears the low-Y criterion. Evaluate the conditions on unrounded values. The section does not name a PLINK invocation for this rule. A missing coefficient or a required but unavailable Y count leaves the corresponding comparison unresolved.
