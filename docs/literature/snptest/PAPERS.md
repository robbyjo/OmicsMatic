# SNPTEST in the 250-paper review

P107 used SNPTEST 2.5.6 for additive, genotype-probability association with clinical Alzheimer’s disease, and for the EADB APOE carrier interaction. This was the only fixed-corpus paper with a SNPTEST mention. We screened the 250 original full texts, including their reference sections, and matched the catalog evidence to Methods paragraph 16. [Paper](https://doi.org/10.1038/s41588-026-02713-9) · [Corpus evidence](SOURCE-ROLES.json) · [Supplementary Tables 1–20](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649558.1/41588_2026_2713_MOESM4_ESM.xlsx)

## Which cohorts used SNPTEST

Supplementary Table 2 identifies eight European cohorts. All primary analyses adjusted for age and sex. The study derived genetic PCs in each full cohort before stratification. The EADB exception for APOE2 is specified in a footnote. A dash denotes an interaction analysis that the source leaves blank or marks with a dash.

| Cohort | Stratified GWAS | Carrier interaction | Additional covariates |
| --- | --- | --- | --- |
| EADB–TOPMed | SNPTEST 2.5.6, except PLINK2 for the ε2 stratum | SNPTEST 2.5.6 | PCs 1–20 and genotyping center |
| EADI | SNPTEST 2.5.6 | — | PCs 1–3 |
| Bonn | SNPTEST 2.5.6 | — | PCs 1–2 and genotyping center |
| FinnGen R11 | REGENIE 2.4.1 | REGENIE 3.3 | PCs 1–10 and genotyping batch |
| UK Biobank | PLINK2 | REGENIE | PCs 1–5 and Townsend score |
| Gr@ce | PLINK2 | PLINK2 | PCs 1–4 |
| GERAD | PLINK2 | — | PCs 2 and 3 |
| ADSP | PLINK2 | REGENIE | PCs 1–5 |

The main analysis included all cases and excluded controls younger than 60. APOE strata came from imputed rs7412 and rs429358. Where direct genotypes existed, the authors excluded participants whose imputed and typed APOE genotypes disagreed. P107 used `newml` with genotype probabilities for SNPTEST. PLINK2 and REGENIE instead used dosages, with Firth fallback in PLINK2 and Firth regression in REGENIE. Cohort-level results went through effect-size, uncertainty and imputation QC before fixed-effect inverse-variance meta-analysis with METAL. Variants required finite beta, standard error and P, |beta| ≤5, INFO ≥0.3, and 2 × min(cases, controls) × MAF × INFO >5. In the ε43+ε44 stratum, Table 5 also names APOE ε4 allele count as a covariate. [Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649558/) · [Source cells and QA](STUDY-COHORTS.json)

## What the released commands establish

The author archive supplies two illustrative SNPTEST calls. Both select frequentist additive mode 1, `newml`, the `GP` genotype field, a minimum predictor count of 1, the selected phenotype, HWE output and exclusion lists. The first illustrates the EADB ε44 sample filter and lists age, sex, center and twenty PCs. The second uses `-interaction e4_interact`; its PC list is abbreviated in the template. The carrier analysis compares ε33 against ε43+ε44, excludes the other strata, and includes the SNP main effect, carrier main effect and their product. Its interaction coefficient is distinct from the paper’s separate comparisons of per-stratum estimates. The archive contains no individual genotypes, phenotypes, stratum membership or covariate rows. It does not identify the underlying format behind its genotype-file placeholder. [Author archive v.1.0](https://doi.org/10.5281/zenodo.21358787) · [Git-tagged source](https://github.com/JesperQT/APOEstratGWAS/tree/v.1.0) · [Archive identity and restoration](STUDY-REFERENCES.json)

## Published cohort evidence

Supplementary Tables 3–6 report post-QC counts and inflation estimates. For ε33, EADB reports 8,082 cases and 10,629 controls, EADI 1,034 and 4,133, and Bonn 256 and 584. For ε43+ε44 the corresponding counts are 10,034/3,768, 1,047/1,080 and 294/198. For ε44, EADB reports 2,203/285 and EADI 217/53; Bonn has no numeric result. EADI’s ε22+ε32 QC row reports 128/779. EADB used PLINK2 in that stratum, and Bonn’s row is empty. There is no dedicated ε43-only QC worksheet in this workbook. [Cohort audit](STUDY-COHORTS.json)

The source contains denominator and labeling discrepancies relevant to reanalysis. EADI’s ε22+ε32 demographic row reports 256/1,558, twice its QC row. UK Biobank ε33 and ε44 counts also differ between the demographic and QC tables. The EADB ε43+ε44 no-age block reverses the primary cases and controls. The ε33 and ε44 no-age worksheet headers both print ε44+ε43. The machine-readable audit preserves the observed cells and the sheet names. [Original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649558.1/41588_2026_2713_MOESM4_ESM.xlsx)

**The original individual-level SNPTEST fits cannot be rerun from these public releases.** A source-matched replay requires authorized cohort genotype probabilities, allele/build mapping, clinical outcomes, sample exclusions/stratum assignments, and covariates including the center mapping. For EADB's interaction fit it also requires the carrier field. Contact the relevant cohort data custodian for approved individual-level access, or use the deposited aggregate estimates for a summary-level analysis. The six GWAS Catalog accessions GCST90861026–GCST90861031 report cross-cohort outputs. The supplement also publishes individual cohort results graphically. [Public data and code availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649558/#data-availability) · [Public cohort-figure check](STUDY-ANALYSIS.md)
