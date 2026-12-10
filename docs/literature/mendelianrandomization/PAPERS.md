# MendelianRandomization in three papers

Three of the 250 papers have direct evidence of using the R package. P135 reports version 0.7.0 for forearm-fracture MR. Seven P177 simulation scripts call its ordinary inverse-variance-weighted regression as a comparator. P239 names it for an analysis of protein instruments in linkage disequilibrium. A fourth paper, P189, lists the package as a web resource. Its released primary analysis uses TwoSampleMR. The catalog credits three paper–tool uses. [Source roles and immutable script hashes](STUDY-ROLES.json) · [P189 analysis source](https://github.com/Feidani/PCOS_Drug_targets/blob/5269424e435931b583d52d5cc25eb37e9ea2f7ea/2_sample_MR.R) · [P239 study](https://doi.org/10.1016/j.ajhg.2025.06.014)

## P135 forearm fracture

Nethander et al. used two-sample MR to assess 17 traits, taking genome-wide-significant exposure instruments with minor-allele frequency above 1% and pairwise European LD r² below 0.01. Supplementary Table 19 gives instrument counts. Table 20 gives fixed- and random-effects IVW, weighted and penalized median, and Egger estimates. Table 21 adjusts height and BMI together, accounting for correlation among instruments in the multivariable models except the weighted median. It reports analyses before and after MR-PRESSO or MR-LASSO outlier handling. Table 22 compares four UK Biobank fracture outcomes before and after MR-LASSO. MR-PRESSO is a separately named package. The article specifies R 4.2.1 and MendelianRandomization 0.7.0. [Study](https://doi.org/10.1038/s41588-023-01527-3) · [Publisher workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10632131.1/41588_2023_1527_MOESM3_ESM.xlsx)

**The single forearm BMD instrument is recoverable.** Screening the complete 9,955,365-row Zheng et al. forearm BMD release for P < 5 × 10⁻⁸ and 0.01 < EAF < 0.99 leaves 156 candidates. The strongest is rs7776725, C versus T, β = +0.186109 SD (SE 0.017421). The complete 8,383,044-row GCST90281273 forearm-fracture release gives +0.1667 log odds (SE 0.0081) for T versus C. Orienting both effects to T and expressing the exposure as a decrease in BMD gives a Wald OR of 2.449078, CI 2.248826–2.667162, and P = 4.125746 × 10⁻⁹⁴. Table 20 row 10 reports OR 2.45036394, CI 2.25–2.67 and the same P. Rounding the exposure to 0.186 produces the published OR within 10⁻¹². The original analysis input precision is undocumented. The recalculated Wald P uses the outcome β/SE and differs from the association P column of the deposited GWAS. [GEFOS source and format](https://www.nhlbi.nih.gov/grasp/full-results) · [Exposure study](https://doi.org/10.1038/nature14878) · [Outcome GWAS](https://www.ebi.ac.uk/gwas/studies/GCST90281273) · [All fits](STUDY-P135-FITS.tsv)

**Three other BMD panels use the authors’ candidate look-ups.** Of 593 Table 6 rows for femoral neck, lumbar spine and estimated BMD, 591 match the deposited fracture GWAS by rsID and alleles. The checks resolve 305 directly oriented rows and 286 swapped rows. The largest differences are 4.98 × 10⁻¹⁵ in log odds and 2.37 × 10⁻¹⁵ in SE. The two missing rsIDs, rs118115924 and rs72640504, retain the workbook’s reported effects. Outcome SE comes from the printed confidence limits with the full-precision normal quantile. Exposure SE is reconstructed from the reported effect and two-sided P. One estimated BMD row has a printed P of zero, preventing an exact SE reconstruction. [Row counts and discrepancies](STUDY-P135-COVERAGE.tsv)

| BMD panel | Table 6 candidates | Pass published MAF and P cutoffs | Usable SE | Paper Table 20 instruments |
| --- | ---: | ---: | ---: | ---: |
| Femoral neck | 43 | 43 | 43 | 47 |
| Lumbar spine | 38 | 36 | 36 | 45 |
| Estimated BMD | 512 | 445 | 444 | 458 |

The benchmark fits fixed and random IVW, Egger slope and intercept, and weighted and penalized medians to the three usable panels. Each median uses 1,000 bootstrap draws and seed 135. Final study instruments, multivariable input matrices, their signed LD and the study's outlier selections would be needed to reproduce the full MR analysis. The candidate comparisons use the workbook allele orientation and apply its exposure P and frequency cutoffs. They do not reconstruct the authors' clumped instrument selection. Tables 20–22 supply an additional check on 40 reported rows. The fixed and random ORs agree on all 39 rows that give both. Across all rows with heterogeneity data, the largest absolute difference between the recalculated and printed log₁₀ P is 0.00159, using n − 1 df for individual effects and n − 2 for two-exposure models. [Model-level numerical comparisons](STUDY-P135-FITS.tsv) · [Workbook row audit](STUDY-P135-WORKBOOK.tsv)

## P177 simulation comparator

Hou et al. supply seven scripts that call `mr_input` and `mr_ivw` for the target population. The six summary-data scripts pass the second population’s outcome SE as `bxse`. The individual-data script passes the first population's exposure SE. The first-order IVW point estimate and its SE use the target outcome precision. The release also calls median and mode routines from another package. Its clinical TEMR estimates have a separate evidence record. The study reports R 4.3.2 and leaves the MendelianRandomization version unspecified. [P177](https://doi.org/10.1016/j.ajhg.2024.11.006) · [Release commit](https://github.com/hhoulei/TEMR_Simul/tree/b4cccda71ff1d2848184473cfdb2394e8d1dcbf9) · [TEMR application evidence](../temr/PAPERS.md)

We ran the source generators and their original IVW calls on 193 new seeded draws with package 0.9.0. The six two- and four-ancestry summary-data scripts supplied 32 draws each across null and non-null effects. The individual-data source supplied one draw with 1,000 and 50,000 simulated individuals. A separately calculated weighted slope, multiplicative-random SE and two-sided P agreed on every draw, with maximum absolute differences of 6.39 × 10⁻¹⁶, 2.78 × 10⁻¹⁷, and 1.23 × 10⁻¹⁵, respectively. We also matched 12 simulation designs to the original workbook in S1, S2, S3, S5, S6 and S7. The table includes each published aggregate and its independently seeded estimate, using 16 draws per design, with Monte Carlo SE. For example, S5 row 7 reports a mean coefficient of 0.0503045, compared with 0.0509190 on the new draws. Original replicate files and random seeds would be needed to reproduce the authors' actual Monte Carlo averages. [All new draws](STUDY-P177-DRAWS.tsv) · [Published and new simulation means](STUDY-P177-PUBLISHED.tsv) · [Publisher workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11739928.1/mmc2.xlsx)

## Reproduce the comparisons

The following recipe uses the two versioned R libraries, an R executable with the required library dependencies, Java 21, Python 3, and access to the authorized GCS reference prefix. Run it from the project root with a new working directory. The P135 archive holds the unmodified publisher workbook and the two compact GWAS reference slices. Their manifest also records the full-source hashes and row counts. The P177 workbook can be restored from its existing generation or verified against its publisher SHA-256. [P135 reference manifest](STUDY-REFERENCES.json) · [P177 reference manifest](../temr/STUDY-REFERENCES.json) · [Upstream runtime installation](ORIGINAL.md)

```bash
set -eu
: "${WORK:?new absolute directory}" "${JAR:?absolute path to OmicsMatic JAR}"
: "${RSCRIPT:?Rscript path}" "${LIB070:?package 0.7.0 library}" "${LIB090:?package 0.9.0 library}"
mkdir "$WORK"
src="$PWD/tools/literature/mendelianrandomization"
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/mendelianrandomization/p135-bmd-v1/fracture-inputs.zip#1796871659843864' "$WORK/p135.zip"
echo "94396f979f4e2e36740808660170e3740ccbd34705ffa5520a93c6cfe36d7972  $WORK/p135.zip" | sha256sum -c -
python3 -m zipfile -e "$WORK/p135.zip" "$WORK"
curl -fsSL https://pmc-oa-opendata.s3.amazonaws.com/PMC11739928.1/mmc2.xlsx -o "$WORK/p177.xlsx"
echo "917a89ef62319481de2c9f5c149555deb2a5fb84cebd48ae5fc9c5d917fd4e69  $WORK/p177.xlsx" | sha256sum -c -
python3 "$src/study_sources.py" docs/literature/temr/COMPANION-TOOLS.json "$WORK/sources"
"$RSCRIPT" --vanilla "$src/study_fracture.R" "$WORK/fracture.xlsx" "$WORK/fracture-lookup.tsv" "$WORK/forearm-significant.tsv" "$LIB070" "$WORK/fracture-070"
"$RSCRIPT" --vanilla "$src/study_simulation.R" "$WORK/sources" "$LIB090" "$WORK/simulations-090"
"$RSCRIPT" --vanilla "$src/study_simulation_tables.R" "$WORK/p177.xlsx" "$WORK/simulations-090/simulations.tsv" "$WORK/published.tsv"
python3 "$src/study_package.py" --stage "$WORK" --out "$WORK/package" --jar "$JAR" --rscript "$RSCRIPT" --v070 "$LIB070" --v090 "$LIB090"
```

The packaged checks cover 42 runs on five P135 inputs and one input from each of the seven P177 scripts. Native Java supplies 18 of the runs and the original R adapter supplies 24. [Packaged study comparisons](STUDY-PACKAGE.json)

### Study-era R releases

To repeat the historical comparison, set `R421` and `R432` to the respective Rscript executables and `LIB421` and `LIB432` to libraries containing MendelianRandomization 0.7.0 and 0.9.0. The P135 comparison uses both versions reported in the paper. The P177 comparison uses the paper's R version with a compatible package release. Preparing the five workbook sheets once avoids installing the spreadsheet reader in R 4.2.1. The historical check reads the same cells from a serialized copy after verifying the original workbook digest. [Historical comparison](STUDY-HISTORICAL.json)

```bash
: "${R421:?R 4.2.1 Rscript}" "${R432:?R 4.3.2 Rscript}" "${LIB421:?0.7.0 library}" "${LIB432:?0.9.0 library}"
mkdir "$WORK/historical"
"$RSCRIPT" --vanilla "$src/study_sheet_cache.R" "$WORK/fracture.xlsx" "$WORK/historical/workbook.rds"
"$R421" --vanilla "$src/study_fracture.R" "$WORK/historical/workbook.rds" "$WORK/fracture-lookup.tsv" "$WORK/forearm-significant.tsv" "$LIB421" "$WORK/historical/fracture-070"
"$R432" --vanilla "$src/study_simulation.R" "$WORK/sources" "$LIB432" "$WORK/historical/simulations-090"
python3 "$src/study_package.py" --stage "$WORK/historical" --out "$WORK/historical/package" --jar "$JAR" --rscript "$R432" --rscript070 "$R421" --v070 "$LIB421" --v090 "$LIB432"
python3 "$src/study_runtime_report.py" --package "$WORK/historical/package" --draws "$WORK/historical/simulations-090/simulations.tsv" --baseline-draws "$WORK/simulations-090/simulations.tsv" --output "$WORK/historical-comparison.json"
```
