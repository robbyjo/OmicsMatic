# Pool binary SAIGE results across ancestries

Use `metal-native --saige p191` to combine **independent** ancestry-specific binary GWAS summaries. Run it once per phenotype and adjustment model. The Java command prepares each study, checks marker identity and runs [inverse-variance meta-analysis](metal-native.md). It needs the OmicsMatic JAR and local summary files. It does not fit SAIGE or require an installed METAL executable.

**Read `WARNINGS.md`, `analysis-status.json`, `studies.tsv` and `excluded.tsv` before using estimates.** Restore missing files for SKIP3 (exit 3). For FAIL2 (exit 2), correct the identified problem and choose a new output directory. Incomplete analyses yield no primary table. Check cohort independence yourself. A repeated-file check cannot detect overlapping participants in different files.

## Inputs

Use an ordered UTF-8 tab-separated study list with the exact header below. `cases` is the number of cases for the phenotype in that ancestry before marker-level missingness. Relative paths resolve beside the list. Use one distinct uppercase ancestry code per row, starting with a letter. After the first character you may also use digits, hyphens and underscores.

```text
ancestry	cases	file
EUR	600	european.tsv.gz
AFR	120	african.tsv
EAS	19	-
```

The command skips ancestries with fewer than 20 cases and codes containing `OTH` or `MID` before opening their files. This follows the executable tests in cells 7 and 46 (zero-based) of the [authors’ notebook](https://github.com/asgarilab/SDoH-GeneticRisk-Biobank-MCA/blob/1067e192b0fb6182ec2f8f58bf1eb282e0090cfb/i_GWAS.ipynb). Exactly 20 qualifies. Preserve the authors’ processing order to reproduce the direction string.

Provide plain TSV or gzip-compressed TSV (.gz) with unique column names. Additional SAIGE fields are allowed. The required columns can be in any order. One example study row follows.

```text
CHR	POS	MarkerID	Allele1	Allele2	AF_Allele2	BETA	SE	p.value	N_case	N_ctrl
1	123	rs1	C	A	0.2	0.2	0.1	0.0455	598	2500
```

* Use marginal, forward-strand, biallelic A/C/G/T SNPs on a common assembly. Supply consistent chromosome spelling, positive base positions in ordinary integer notation and stable marker IDs. An ID may occur only once per file, ignoring case. Eligible copies across studies must have identical ID spelling, chromosome, position and unordered allele pair. Swapped allele order is allowed. Conflicts fail the analysis. Distinct aliases remain separate.
* [SAIGE Step 2](https://saigegit.github.io/SAIGE-doc/docs/single_step2.html) reports BETA for Allele2. The Java command writes Allele2 first, keeps its BETA and frequency, and supplies a positive SE. The filter is **AF_Allele2 > 0.005** before pooling. A frequency of 0.005 fails and 0.996 passes. Replacing this with a minor-allele-frequency test would change eligibility.
* Use positive integer `N_case` and `N_ctrl` per marker. The former cannot exceed the listed phenotype case count. An optional `N` must equal their sum. The command uses that actual sum for `DeclaredN` and 1/SE² for pooling. The authors computed effective sample size separately. The original positive `p.value` must be at most one. Pooling uses the coefficient and SE, so the prepared file has `PVALUE=-`.
* For audited `saige-tools` results keep both `native_status` and `native_reason`. Only `reportable` rows with an empty reason are eligible. The exclusions file preserves the reason for each `unreportable` row. An incomplete status pair, unknown status, invalid eligible estimate or empty eligible cohort stops the run. For original raw outputs check SAIGE quality and convergence before use.

## Run and inspect

```sh
java -jar omicsmatic.jar metal-native --saige p191 --studies studies.tsv --out pooled
```

`studies.tsv` records retained study order, eligibility, source hashes and row counts. `excluded.tsv` identifies omitted input rows. `study-1.tsv`, `study-2.tsv` and subsequent files hold the exact prepared inputs. Join `positions.tsv` to `primary.tsv` by MarkerID and MarkerName. The pooled table can use a different effect allele from a source table. Read its Allele1, frequency and direction together. A question mark in the direction string means no contribution at that marker from that included study. Check `HetDf` before interpreting heterogeneity. A single cohort provides no between-study evidence. Keep study files and logs private. Memory use grows with the number of distinct retained markers and studies.

## What was checked

[P191](https://pmc.ncbi.nlm.nih.gov/articles/PMC13384252/) used SAIGE 1.3.6 and METAL. Its GWAS summaries were subject to All of Us export restrictions. This operation starts after Step 2. Check the case roster, the upstream MAC threshold of 200 and the Firth settings independently. These example inputs do not enforce the study MAC threshold. This workflow omits the paper’s risk modeling, participant-level tests and downstream plots.

[Comparison results](metal-saige/RESULTS.json) cover the [original METAL 2020-05-05 implementation](https://github.com/statgen/METAL/tree/e2253cc3901df8403a331bd725d4d9fe1edfb19f) and the authors’ allele, position, frequency and heterogeneity settings. The two SAIGE fixtures use **the same demonstration samples twice** with reversed allele coding at all 32 markers. This tests the software only. Never interpret those pooled estimates as biological evidence. A separate seven-row synthetic test filters two rows, retains three markers and checks a missing contribution. All 35 pooled records agree within the original program’s printed precision. The comparison uses `metalLog10HetP` for the historical heterogeneity calculation. See the [precision notes](metal-native.md) for the separate full-precision column.

To repeat on a permitted installation, put the unchanged [Firth example](https://raw.githubusercontent.com/saigegit/SAIGE/b77885915195951308f96128ec858dbb975645cf/extdata/output/genotype_100markers_marker_bgen_Firth.txt) and [other example](https://raw.githubusercontent.com/saigegit/SAIGE/b77885915195951308f96128ec858dbb975645cf/extdata/output/genotype_100markers_marker_bgen.txt) in `examples`. The [verifier](../../tools/literature/metal_native/check_saige.py) checks their SHA-256 digests. Use your own [private METAL runtime](../vignettes/metal-captured-workflow.md) only for this comparison. Skip the original comparison if installation is unavailable.

```sh
python3 tools/literature/metal_native/check_saige.py --java /path/to/java \
  --jar /path/to/omicsmatic.jar --metal /path/to/metal --examples examples --out comparison.json
```
