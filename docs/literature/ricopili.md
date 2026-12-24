# RICOPILI pre-imputation screening for iPSYCH

The [R039 autism GWAS](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) refers to [Als et al., 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10839245/) for its iPSYCH pre-imputation QC. The native Java command implements the cited study's ordered autosomal QC rules for one case-control genotyping wave. The GWAS age restriction and subsequent MAF > 1% criterion belong to a later analysis.

## Run one genotyping wave

```text
java -jar omicsmatic-<version>.jar ricopili ipsych --bfile wave1 --sexcheck wave1.sexcheck --out screened1
```

Supply the prefix for SNP-major PLINK 1 `.bed`, `.bim` and `.fam` files. Use a fresh output directory per wave. The Java command reads the packed calls in two passes. It requires no PLINK executable for QC on these files.

* Use just chromosomes 1–22 with positive positions, distinct A/C/G/T alleles and unique SNP IDs. Supply six-column FAM records with both parent fields zero, unique family/individual pairs, sex 0/1/2 and phenotype 1 for controls or 2 for cases. Do not combine genotyping waves or substitute age for case-control status.
* To generate the report locally, run [the native X check](plink-sexcheck.md) with `--mode x` on a separate screened X panel. Check all F values are finite and match the FAM identities. The iPSYCH profile applies its own thresholds to the printed F column.
* For the sex comparison, provide the standard six-column [PLINK 1 sex check](https://www.cog-genomics.org/plink/1.9/basic_stats#check_sex) from matching screened X markers. Each participant must appear once with identical FID, IID and pedigree sex, and a finite F statistic. If no X report is available, omit `--sexcheck`. A warning records that the sex comparison was skipped.
* **Inspect sex flags before using the output.** By default the study profile flags discrepancies for review. Choose `--sex-action exclude` with the report to drop discordant samples before recalculating marker statistics, following the pinned RICOPILI implementation. That choice can alter the set of markers that pass.

## Calculation

| Stage | Decision |
| --- | --- |
| Initial markers | Retain call rate ≥ 95% using all samples. |
| Individuals | Recalculate sample call rate on those markers and retain ≥ 95%. Require FHET within the closed interval [−0.2, 0.2]. Exclude undefined FHET with a warning. |
| Sex flags | For pedigree males, X F below 0.5 is discordant and [0.5, 0.8) is ambiguous. For pedigree females, above 0.5 is discordant and (0.2, 0.5] is ambiguous. Unknown pedigree sex is flagged for review. |
| Final markers | Recalculate with retained individuals. Require call rate ≥ 98%, an absolute case-control missing-rate difference ≤ 0.02 and pooled MAF ≥ 1%. Require two-sided exact Hardy–Weinberg P ≥ 10⁻⁶ in controls and ≥ 10⁻¹⁰ in cases. |

FHET is one minus observed divided by expected heterozygotes. The expectation sums 2p(1−p) over called sites using pooled pre-exclusion allele frequencies. The FHET boundary allows 10⁻¹² for floating-point error. HWE uses the project's exact probability-ordering test on the three genotype counts in each group.

The study profile differs from the [general RICOPILI tutorial](https://sites.google.com/a/broadinstitute.org/ricopili/preimputation-qc), which describes 98% sample call rate. The pinned [preimp_dir](https://github.com/Ripkelab/ricopili/blob/a7a2ce072d50c4609359592a431552d2392353a0/rp_bin/preimp_dir#L53-L63) also defaults to 0 for the MAF threshold. The [QC script](https://github.com/Ripkelab/ricopili/blob/a7a2ce072d50c4609359592a431552d2392353a0/rp_bin/rep_qc2_14#L1185) applies an open FHET interval to PLINK text output, uses [X F for sex discrepancies](https://github.com/Ripkelab/ricopili/blob/a7a2ce072d50c4609359592a431552d2392353a0/rp_bin/rep_qc2_14#L1378-L1412), and rounds log₁₀ HWE P in intermediate files. Java follows the cited study's inclusive thresholds on unrounded statistics. Very near a cutoff, these approaches can disagree. R039 does not identify the installed RICOPILI version.

## Output and failures

* `qc.bed`, `qc.bim` and `qc.fam` contain the retained samples and variants in input order with original allele order and identifiers. Treat them as sensitive genotype data.
* `samples.tsv` gives missing counts after initial marker screening, call rates, FHET, X F, flags and exclusion reasons. `variants.tsv` gives initial and final call rates, case/control missing fractions, their absolute difference, MAF, HWE P values and decisions. NA marks quantities not computed after earlier exclusions.
* **SKIP3** means restore missing input files, including the sex report if a sex action was requested. **FAIL2** means check the reported format, labels, genotype variation and presence of both groups after filtering. Read `WARNINGS.md` and `analysis-status.json` and retry in a new output directory. Failed runs publish no filtered genotypes.

## Reproduce the comparison

Run [verify.py](ricopili/verify.py) using Python 3.11+ with `--java EXE --jar FILE --source DIR --work NEW --receipt NEW.json`. Place the unmodified scripts `preimp_dir` and `rep_qc2_14` from the commit linked above and `plink.exe` from the [pinned PLINK 1.9 Windows archive](https://s3.amazonaws.com/plink1-assets/plink_win64_20260927.zip) in DIR. The verifier checks all three hashes and runs PLINK for missingness, FHET, frequency, HWE, case-control missingness and generation of a filtered comparison fileset.

On a synthetic wave of 220 individuals and 1,002 SNPs, the initial screen retained 1,000 SNPs. With discordance exclusion, Java and the independent PLINK-based comparison agreed on the 200 retained individuals, 994 retained SNPs and every packed genotype byte. The comparison checked 1,996 HWE values at PLINK report precision. The X report is synthetic. The full RICOPILI scheduler, inference of sex from X, relatedness testing, phasing and imputation were outside this comparison. Restricted iPSYCH data were unavailable.
