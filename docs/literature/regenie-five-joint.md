# Quantitative variance and gene tests with fixed five-predictor masks

**Check the frequency stratum, assembly and BIM reference allele before interpreting results.** A fixed mask keeps the membership assigned at annotation time even if complete cases have a different allele frequency. An incorrect frequency stratum can put the wrong alleles into every downstream test.

**If you see RANK REDUCTION, check `sbat.tsv` against the original program's `--sbat-verbose` output.** When several masks fit the same linear space, tied QR pivots can give different sets of retained columns. A sign constraint then changes which combinations are possible. Both SBAT and GENE_P can change. Recheck the original program and report sensitive results separately. More draws cannot resolve a pivot tie.

## Choose the masks

1. Generate [five-predictor memberships](missense-five.md) from reviewed annotations. Keep the complete output directory together. Check the transcript, predictor calls, alternate counts and frequency stratum. Resolve unknown membership in the cells you plan to use.
2. Choose one numeric label from `counts.tsv` for the variance tests. Supply the full spelling, for example `LE_0.005` for at most 0.5% or `LT_0.005` for less than 0.5%. The profile must actually provide the chosen label. A singleton category cannot supply the numeric test bin.
3. Use matching autosomal PLINK BED, BIM and FAM files with the same assembly, normalized alleles and reference order. Match the quantitative trait, covariates and [LOCO predictions](regenie-qt.md) by sample. Place each run in a new output directory.

Example for GRCh38 with the last BIM allele as reference. The data owner must confirm the predictor settings and choose a study-appropriate minimum MAC and cutoff. The examples use the P152 Methods profile and synthetic-style file names.

```sh
java -jar omicsmatic.jar missense-votes five --input calls.tsv --build GRCh38 --profile p152-methods --calls dbnsfp --polyphen d --out votes
java -jar omicsmatic.jar regenie-tools --method vc-java --five-votes votes --genome-build b38 --five-vc-bin LE_0.005 --genotypes cohort --phenotypes traits.txt --phenotype-columns Y --loco quantitative.loco --allele-order last --min-mac 5 --vc-tests skat,acatv,skato-acat --vc-mac-thr 10 --out variance
java -jar omicsmatic.jar regenie-tools --method rgc-java --five-votes votes --genome-build b38 --five-vc-bin LE_0.005 --genotypes cohort --phenotypes traits.txt --phenotype-columns Y --loco quantitative.loco --allele-order last --min-mac 5 --vc-mac-thr 10 --seed 17 --sbat-draws 10 --out joint
```

| Option | Effect |
| --- | --- |
| `--five-masks plof,five,plof_five` | Restrict either analysis to these named groups. Default is all seven. |
| `--five-bins SINGLETON,LE_0.005,LE_0.01` | Restrict joint burden tests to the specified bins in that order. Include the variance bin exactly once. Default joint order starts with singletons and then increases the numeric cutoff. |
| `--five-vc-bin LE_0.005` | Use just this bin for [variance tests](regenie-vc.md) in either mode. Omit `--five-bins` in standalone variance mode. |

Keep the fixed membership inputs separate from ordinary annotation, set, mask, AAF and cutoff options. Both modes use additive max masks. For independent quantitative or binary burden tests see [fixed burden tests](regenie-five.md).

## Review the results

- Inspect `WARNINGS.md`, `five-join.tsv` and the manifest first. Confirm each selected allele and BIM row. Sites outside the requested cells do not contribute. Sample-level QC, observed alternate counts for ultra-rare collapse, minor-allele weights and missing dosages still use the analysis sample. No extra analysis-sample singleton enters a fixed bin.
- In standalone mode check `membership.tsv`, `columns.tsv`, `excluded.tsv` and `results.tsv`. In joint mode check both `variance/` and `burden/`. The joint variance manifest records the exact bin. The top-level `components.tsv` shows the contribution of each mask. Inspect `weights.tsv` for numerical weights and `sbat.tsv` for selected and dependent columns.
- The [joint test](regenie-sbat.md) combines burden ACAT, ACATV-ACAT, SKATO-ACAT and SBAT. Lowercase five-predictor labels use the ALL group. No historical subgroup alias is inferred. Check any incomplete group and every exclusion before use. Native SBAT accepts rank 1 to 35 with positive residual degrees of freedom. Use upstream software for larger designs. A 35-column design can have much lower rank.
- **SKIP3** means an input is missing. Restore the named files. **FAIL2** means the run failed. Correct the label, assembly, allele order, matching genotypes, damaged voting artifacts or invalid model. Regenerate inconsistent votes from reviewed inputs and retry in a fresh directory. Failed analyses withhold result tables.

## Scope of the comparison

The [upstream options](https://rgcgithub.github.io/regenie/options/) and [mask implementation](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Masks.cpp) distinguish the variance cutoff from the list of burden bins. In fixed mode the numeric bin must already exist. A new cutoff cannot be inferred from a smaller complete-case sample.

The [P152 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549045/) uses several masks and bins. Its [quantitative script](https://github.com/rgcgithub/ukb_genetic_association_yield/blob/v1.0/3_step2_genebased_qt.sh#L4-L41) takes a caller-supplied cutoff. The [binary script](https://github.com/rgcgithub/ukb_genetic_association_yield/blob/v1.0/3_step2_genebased_bt.sh#L19-L45) specifies 0.01. Confirm the actual quantitative invocation, mask definitions and version before drawing study-specific conclusions. The [P127 analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695653/) uses a different combination of tests. Selecting a P127 membership profile does not reproduce that combination. These checks cover simulated quantitative data in REGENIE 4.1.3. Historical versions, conditional tests, binary joint fits and original cohort associations remain unverified.

## Replay and discrepancies

Run the [comparison script](../../tools/literature/regenie_five_joint/verify.py) with Python 3.10 or later, Java 17 or later, the project JAR and a local original 4.1.3 executable. Its [fixture generator](../../tools/literature/regenie_five/verify.py) creates all inputs locally. Use an unused directory and the usual shared libraries for the chosen binary.

```sh
python tools/literature/regenie_five_joint/verify.py --jar omicsmatic.jar --regenie /path/to/regenie --out check-joint
```

Read [RESULTS.json](regenie-five-joint/RESULTS.json) and the warning printed by the verifier. A successful comparison run can include documented differences. The verifier records the original scores and the separate matched-column calculation.

- Eight standalone comparisons use one independent upstream set per literal gene, mask and bin. The four profiles and both reference orders cover strict and inclusive boundaries, shared alleles, observed singletons, and zero or 17 as the ultra-rare count threshold. The strict P127 zero-only fixtures correctly exclude one empty mask each.
- Four joint comparisons use seven masks and five bins per gene. The upstream AAF file places variants inside their assigned bins and explicitly flags the annotation singletons. This tests the same decisions without relying on floating-point threshold rounding. The second panel adds a single simulated carrier of B and C. Each panel uses both reference orders.
- **818 of 834 primary score rows met tolerance.** All 498 variance rows, all 280 burden rows and 40 of 56 joint rows agreed. All 470 variance membership rows matched. Comparisons use relative tolerance 0.0000051 or absolute tolerance 1e-10. SBAT and GENE_P allow absolute errors of 0.001 for LOG10P and 0.005 for CHISQ.
- **16 rows exceeded tolerance.** The two bases for G1 span the same space but retain one different column. The three SBAT rows and GENE_P differ in each joint case. The largest absolute LOG10P changes were 0.023001 for SBAT including its directions and 0.004166 for GENE_P. In the original rank-10 case, eight candidates tied at the last pivot with exact squared residual norm 614448/1913159. See the [upstream selection](https://github.com/rgcgithub/regenie/blob/v4.1.3/src/Joint_Tests.cpp#L414-L435).
- The verifier uses exact rational arithmetic on the synthetic integer dosages to check the rank and span of both designs. It reconstructs the selected columns in upstream order and reruns the native solver using only these dosages and the original phenotype. All 12 matched-column SBAT scores meet tolerance. Recombining the three initial native ACAT results with this separate SBAT result brings all four G1 gene LOG10P values within tolerance. The original 16 differences remain in the report.
- The 35-column panels have effective G1 ranks 10 and 11. The [Java tests](../../src/test/java/org/jlinalg/cli/RegenieSbatTest.java) separately check rank 35 against binomial and correlated analytic weights, both constrained directions, and rejection of rank 36. Full-rank 35 agreement with an upstream study fit remains unverified.
