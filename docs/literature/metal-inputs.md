# Pool signed Z scores and preserve forward-strand alleles

Use `metal-native` with one or both options. They work with individual input files and [cohort refits](metal-sensitivity.md). These are Java input conventions. Running them requires the OmicsMatic JAR and Java 17 or later.

- **`--statistic z`** accepts a signed Z score in the sample-size scheme. Supply a weight for every marker in every contributing cohort. The program cannot infer a weight from Z.
- **`--alleles forward`** accepts pre-normalized, biallelic DNA on the forward strand in either scheme. Align to one reference build and left-normalize insertions and deletions before pooling. Check strand ambiguity and marker identity yourself. This mode performs no strand inference.

**Before pooling**, check phenotype definitions, effect direction, participant overlap and prior genomic control. The default assumes independent cohorts. Keep pooled tables out of their own contributing cohorts. See [overlap correction](metal-native.md#account-for-shared-participants) for the order-dependent fit.

## Try a two-cohort example

Save the following UTF-8 files with tabs between fields. Use the exact column order. Gzip input is supported.

`a.tsv`

```text
MARKER	ALLELE1	ALLELE2	Z	N	FREQ	STRAND
M1	GAC	G	-2	100	.75	+
M2	T	TA	1.5	100	.2	+
```

`b.tsv`

```text
MARKER	ALLELE1	ALLELE2	Z	CASES	CONTROLS	FREQ	STRAND
M1	G	GAC	3	100	300	.5	+
```

```sh
java -jar omicsmatic.jar metal-native --scheme samplesize --statistic z --alleles forward --inputs a.tsv b.tsv --out pooled --no-config --no-log
```

Read `pooled/primary.tsv`. For M1 the first cohort switches to the G allele, so Z becomes +2 and the frequency becomes 0.25. The second cohort contributes effective N = 4 × 100 × 300 / (100 + 300) = 300. The combined Z is (2√100 + 3√300) / √400 ≈ 3.598076. The weighted frequency is 0.4375. M2 has direction `+?` because only the first cohort contributed.

## Choose the input contract

| Input | Required settings | Interpretation |
| --- | --- | --- |
| Signed Z | `--scheme samplesize --statistic z` | Finite signed score for ALLELE1. Use positive N or positive whole CASES and CONTROLS. |
| Effect direction and two-sided P | `--scheme samplesize` | Use the [standard header](metal-native.md#choose-inputs-and-weights). Leave STDERR unused. |
| Effect estimate and standard error | `--scheme stderr` | Use the standard header. Leave PVALUE unused and supply N. |

Choose a single statistic input format per run. For independent cohorts, sample-size pooling uses Σ(√Nᵢ Zᵢ) / √ΣNᵢ after alignment and any requested input correction. Provide FREQ for ALLELE1 on every row or use `-` throughout. A [frequency map](metal-native.md#account-for-shared-participants) uses the same allele mode as the study. A swap reverses the score or effect and maps a supplied frequency to 1 − FREQ. A filled frequency is already aligned.

With `--alleles forward` supply STRAND `+` and two distinct strings of 1–10,000 A/C/G/T bases each. The output uses lowercase lexicographic order. Only the complete pair or its reversal matches. Split multiallelic sites upstream and assign each test its own marker ID. Symbolic alleles, gaps and gene-only rows fail in this mode. By default the command retains its single-base strand handling and separate nonallelic mode for genes.

The primary fit can retain extreme Z values without first converting them into ordinary P values. For example, Z = 45 gives log₁₀ P ≈ −441.47465. The optional `--post-gc` fit uses METAL's printed precision and may lose tiny scores. A printed P exponent below −999 is unsupported. Omit that second pass to keep the primary calculation in a fresh directory.

**SKIP3** means a prerequisite is unavailable. Restore the named input or skip that analysis. **FAIL2** means correct the reported header, weight, allele, duplicate, numeric or output error. Read `WARNINGS.md` and `analysis-status.json` when present. Retry in a new directory. Discard partial results from failed runs.

## Evidence and limits

[Study P077](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807864/) used effective samples and overlap correction. The [published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12807864.1/41588_2025_2397_MOESM4_ESM.xlsx) provides pooled estimates. Checking the 92 distinct `as_metal` loci as one input with artificial N = 1 preserved both indels, rs10631913 (G/GAC) and rs1555565049 (T/TA). Fifty allele orders reversed. Both signed Z and inverse-variance input agreed with the independent β/SE calculation. All 92 reported and recalculated P values were below 5 × 10⁻⁸. The largest absolute log₁₀ P difference was 0.01709 at rs77028842. Keep the reported values. The test cannot recover the original cohort weights, allele map or overlap fit.

[Study P199](https://pmc.ncbi.nlm.nih.gov/articles/PMC12739644/) combined marginal scores for 3,829,633 shared SNPs across three biobanks. The [authors' QC tutorial](https://github.com/borangao/Logica_Analysis/blob/88455b3f7f15e86f26e5972267779f38ad3d5065/analysis/QC_Pipeline.Rmd) starts with combined LDL results. [Table S2, page 39](https://pmc-oa-opendata.s3.amazonaws.com/PMC12739644.2/mmc1.pdf#page=39) lists 361,194 for East Asian PLT and WBC, above the 330,318 maximum in the text. The combined trait totals cannot establish cohort weights. **Historical P199 pooling remains unverified.** Obtain the exact input files, per-marker weights and METAL commands before attempting it.

Run the [independent check](../../tools/literature/metal_native/check_input_modes.py) with Python 3.11 or later. It also compares two synthetic 145-marker fits with and without input genomic control. See [numerical results and source hashes](metal-inputs/VALIDATION.json) for the arithmetic checks and legacy comparison discrepancies.

```sh
python3 -B tools/literature/metal_native/check_input_modes.py --jar omicsmatic.jar --workbook 41588_2025_2397_MOESM4_ESM.xlsx --out input-check
```
