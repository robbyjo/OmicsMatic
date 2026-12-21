# Screen SMR and HEIDI results

Use `smr-screen` to select results from a completed analysis or audit a paper's supplementary table. It runs in Java. The [original SMR workflow](SMR_WORKFLOWS.md) remains available for model fitting. The screen uses the reported test statistics and leaves the source files intact.

**Check WARNINGS.md and eligibility.tsv before using selected.tsv.** A missing HEIDI P value is unresolved even when the paper reports the number of SNPs. A passing HEIDI threshold does not establish causality. The R030 BMI paper and its published rows disagree about the direction of this threshold.

## Original SMR output

Choose an admitted `original.smr` or `original.msmr` table with the original 21 or 22 tab-separated columns. Supply one family per run. Each probe must have a unique ID. UTF-8 TSV and gzipped TSV are supported. Replace `omicsmatic.jar` with the executable path and always choose a fresh output directory.

For a small check, save this as `example.msmr`.

```tsv
probeID	ProbeChr	Gene	Probe_bp	topSNP	topSNP_chr	topSNP_bp	A1	A2	Freq	b_GWAS	se_GWAS	p_GWAS	b_eQTL	se_eQTL	p_eQTL	b_SMR	se_SMR	p_SMR	p_SMR_multi	p_HEIDI	nsnp_HEIDI
a	1	G1	120	rs1	1	122	A	C	.2	.3	.05	2e-9	.6	.04	1e-50	.5	.09	3e-8	6.11e-6	.02	4
b	1	G2	250	rs2	1	262	G	T	.3	.3	.05	2e-9	.6	.04	1e-50	.5	.09	3e-8	6.12e-6	.02	8
```

```sh
java -jar omicsmatic.jar smr-screen --profile p107 --input example.msmr --out screen
```

Only a passes. The multi-SNP P value for b equals the printed cutoff. Both single-SNP P values are smaller, but this profile uses the multi-SNP column. For a Bonferroni analysis on an original table, supply `--tests N` with the original family size. Counting rows in a published shortlist can give an incorrect denominator.

## Prepared summaries

Use the exact header below. ID identifies a unique observation. FAMILY identifies the correction group, such as a tissue and cohort pair or a risk locus. PROBE and GENE are carried through. Represent unavailable fields with `NA` or `-`. Never enter a zero to represent missing evidence. Write integer counts. Preserve the precision of the reported P values.

Save this as `cohorts.tsv`.

```tsv
ID	FAMILY	PROBE	GENE	P_SMR	P_MULTI	P_HEIDI	NSNP	TESTS	ADJUSTED	P_EMPIRICAL
r1	brain_A	a	G1	.001	NA	.08	20	49	NA	NA
r2	blood_B	a	G1	.001	NA	.08	20	50	NA	NA
r3	brain_A	b	G2	.0003	NA	NA	20	49	NA	NA
```

```sh
java -jar omicsmatic.jar smr-screen --profile p150 --summary cohorts.tsv --out audit
```

The corrected P values for r1 and r2 are 0.049 and 0.05. Only r1 passes. The command skips r3 because its HEIDI P value is missing. TESTS must be consistent within each family. Supply ADJUSTED only for the profiles that accept a reported correction. The program rejects mixing reported corrections and TESTS within a family.

## Choose the paper and test

In the following table, Bonferroni means multiplying the chosen P value by TESTS, capping at 1 and requiring a result below 0.05. For original tables, single and multi correspond to `p_SMR` and `p_SMR_multi`. In prepared summaries they correspond to P_SMR and P_MULTI. HEIDI uses P_HEIDI. Keep tissue, ancestry, cohort, trait and population definitions consistent with the original analysis.

| Profile and source | SMR rule | HEIDI rule and checks |
|---|---|---|
| [p072](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786718/) | Reused multi-SNP results. Supply the published FDR in ADJUSTED and require <0.05. | ≥0.05. Check the tissue restrictions and 44-gene search list. |
| [p107](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649558/) | Multi <6.12×10⁻⁶. Keep the printed threshold for 8,166 genes. | >0.01 and NSNP >3. Verify the APOE stratum and brain region. |
| [p150](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549047/) | Single, Bonferroni per tissue and cohort. Separate discovery from replication. | >0.05. Check TESTS in the original table. |
| [p169](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525171/) | Single, Bonferroni per risk locus or reported ADJUSTED <0.05. | >0.05. Separate normal and tumor samples. Table 5 mentions both Bonferroni and Benjamini–Hochberg. The workbook check uses its adjusted column. |
| [p183-single and p183-multi](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824624/) | Bonferroni on the requested single or multi-SNP result separately. | >0.01. Verify upstream instrument selection, including the stated 1.57×10⁻⁸ eQTL threshold. OPERA has a separate test. |
| [p189](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639085/) | Nominal single <0.05. | >0.05 as in the Results. Check direction against primary MR estimates separately. |
| [p203](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568756/) | Supply P_EMPIRICAL and TESTS in a summary. Apply Bonferroni separately for each family. | >0.05. An ordinary SMR P value cannot substitute for a documented empirical result. |
| [r030-methods and r030-sensitivity](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179420/) | Single, Bonferroni or reported ADJUSTED <0.05. | Methods specify <0.05. The separate sensitivity profile uses >0.05. Confirm the intended direction, denominator and subsequent LD mapping with the authors. |

For P072, optional `--fdr bh` computes Benjamini–Hochberg adjusted values on a **complete** set of multi-SNP tests per family. Supply each original family size and all its results. Omit ADJUSTED. This option makes the correction method explicit for a sensitivity analysis. Do not recompute FDR on the published hits. Decisions use exact decimal comparisons and rational ranks, even where displayed adjusted values require rounding.

## Interpret output

- **eligibility.tsv** gives separate SMR, HEIDI and COUNT decisions, their reasons, the method, the P value compared to Limit and the supplied evidence. COUNT applies to P107. A known failure gives EXCLUDE even when another field is missing. SKIP indicates an unresolved decision. Review all reasons.
- **selected.tsv** retains the full input header and the INCLUDE rows in input order. Empty results and header-only inputs trigger warnings. Check upstream exclusions. Non-finite source probabilities are unavailable. A printed zero is used as reported and flagged for potential underflow.
- **SKIP3** means restore the missing input file. **FAIL2** means resolve the reported option, format or calculation error. Neither outcome admits a selection table. Inspect `analysis-status.json` and `WARNINGS.md` when available. Retry in a new directory. The manifest identifies the source hash and result counts.

## Verification

With Python 3.10 or newer, Java and internet access, run the [comparison](../../tools/literature/smr_screen/check.py) from the repository root.

```sh
python -B tools/literature/smr_screen/check.py --jar omicsmatic.jar --out checks
```

The comparison checks 3,200 simulated decisions using exact fractions, 226 original result rows from [63 captured tables](../../tools/literature/smr_screen/check_original.py) and 809 decisions on [eight public supplements](../../tools/literature/smr_screen/check_papers.py). It reads the pinned workbooks in memory and writes `comparison.json`. The counts include alternative analyses of the same rows.

The workbook checks include 285 selected, 165 excluded and 359 skipped decisions. All 22 explicit P107 flags agree. P150 has 175 missing HEIDI probabilities, including 170 with SNP counts. The P169 adjusted columns select 94 genes in 54 normal-sample loci and 14 in 12 tumor loci. All 76 R030 rows have HEIDI P above 0.05. The sensitivity check still lacks the original correction denominators. P183 also lacks the required test totals, and P203 does not supply a separately identified empirical P. These checks audit the published fields. They cannot reproduce the original model fitting or fill in missing evidence.
