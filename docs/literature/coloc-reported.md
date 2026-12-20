# Check reported colocalization probabilities

`coloc-signals reported` compares published support for distinct causal signals (H3) and a shared causal signal (H4). It runs entirely in Java. It can use a table containing only PP3 and PP4, or read the original R035 osteoarthritis workbook. Each row stays separate even when several proteins map to one GWAS signal.

**Read WARNINGS.md and analysis-status.json first.** With exit 3, restore the missing file and retry. With exit 2, correct the input, version, column order or settings. Use a new destination for each run. Check stderr if parsing fails before an output directory is created. Failed and skipped analyses publish no partial result tables.

## Compare your own reported pairs

Supply plain UTF-8 or gzip with literal tabs, an exact header and unique comparison IDs. Use an explicit group for each row. Repeating a group is allowed.

```text
ID	GROUP	PP3	PP4
pair-1	region	.12	.84
pair-2	region	0	0
pair-3	other	0	1
pair-4	region	.16001	.80005
pair-5	other	.01	.8
```

```text
java -jar JAR coloc-signals reported --format tsv --summary pairs.tsv --out observed --no-config --no-log
java -jar JAR coloc-signals reported --format tsv --summary pairs.tsv --h4 0.8 --odds 5 --out scenario --no-config --no-log
```

Supply probabilities between zero and one whose sum is at most one. Check the source if a sum exceeds one. The program rejects duplicate IDs, missing fields, nonfinite values and unexpected headers. The ID and group fields cannot be blank or `NA`.

* `reported.tsv` preserves the supplied PP3 and PP4 tokens. SUM and EXCESS use exact decimal arithmetic. DOMINANT labels the larger of the two probabilities or a tie.
* H4_SHARE equals PP4 divided by PP3 + PP4. This is conditional on one of the two hypotheses. A high conditional fraction can occur when both are very small. H4_OVER_H3 gives their odds. When PP3 is zero and PP4 is positive the odds read `Inf`. When both are zero, both ratios read `NA`. Ratios use 34 significant digits with ties rounded to even.
* Without a threshold DECISION is UNSCORED. Choose `--h4 P` to require PP4 strictly above P. Adding `--odds K` also requires PP4 strictly above K times PP3. K must be positive. The program compares the original decimals before rounding any ratios. In the example only pairs 1 and 3 pass. Pair 4 is exactly at the odds cutoff and pair 5 equals the PP4 cutoff.
* `groups.tsv` counts comparisons, dominant hypotheses, ties and decisions per group in first appearance order. It never chooses just the highest row.

These comparisons cannot recover unreported hypotheses, effective priors, SNP membership or the full set of tests. For a change of prior use [sensitivity](coloc-prior-diagnostics.md) or [prior intervals](coloc-intervals.md) with all required inputs. For new fits see [coloc and SuSiE](coloc-signals.md).

## R035 osteoarthritis study

Use the original [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12119359.1/41586_2025_8771_MOESM3_ESM.xlsx) from [Hatzikotoulas et al., Nature (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12119359/). The required SHA-256 is `57a57ed7dad78efd60f002868f2b97a035bc10c546effe91ab4554c350761713`. Re-saving the file in a spreadsheet editor changes its identity.

```text
java -jar JAR coloc-signals reported --format r035 --summary 41586_2025_8771_MOESM3_ESM.xlsx --out published --no-config --no-log
java -jar JAR coloc-signals reported --format r035 --summary 41586_2025_8771_MOESM3_ESM.xlsx --h4 0.8 --odds 5 --out plasma-scenario --no-config --no-log
```

### Table 28 covers plasma proteins

The [plasma analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC12119359/) excluded UK Biobank from the osteoarthritis association summaries and used UK Biobank protein measurements. The paper describes PP3 and PP4 without specifying a numerical plasma selection rule. The first command therefore leaves all 20 decisions unscored. In the second command the **user-selected** example rule passes 19 rows. The HIP KLK11 row exceeds 0.8 using the stored value (about 0.802365) but falls below fivefold odds. Display rounding alone can hide the distinction.

* `source.tsv` retains all 21 data columns from ST28 and the Excel row. The reader carries the sparse phenotype label down and checks it against the signal. Both association column sets and values such as `< 1E-1000` remain intact. The 20 reported rows cover seven phenotypes, ten proteins, eight loci and 17 distinct signal IDs.
* **Three PP3 + PP4 sums exceed one at the precision stored in the workbook.** Rows 8, 21 and 22 exceed by 1 × 10⁻¹⁹, about 4.07 × 10⁻⁸ and about 1.59 × 10⁻⁸. The exact workbook mode preserves these small excesses, records them and warns. Obtain full-precision estimates before inference. The generic TSV mode rejects excess probability.
* `signal-links.tsv` checks each row against 962 Table 3 associations. For matching only, the first `Signal.` prefix in Table 28 maps to `Signal` in Table 3. Both raw IDs are retained. Verify phenotype, locus, variant and allele order before comparing effects. **Six rows reverse the Table 3 allele order** (5, 6, 7, 12, 14 and 20). At rs2638281 the BCAM and KLK11 rows both link to Table 3 row 900 but list opposite orders. Effects remain unchanged. The printed build 38 position and the position embedded in an identifier are separate fields.

### Table 19 covers primary tissues

The [supplementary methods, page 29](https://api.repository.cam.ac.uk/server/api/core/bitstreams/20363322-6ec3-404c-9fc8-a42c4e7e62c0/content#page=29) specify a separate decision for the primary-tissue analysis with coloc.abf 5.2.2. The program checks the reported regional PP4 in column N against the strict 0.8 threshold. For robust evidence it also requires either the GWAS lead in the colocalization credible set or at least one variant overlapping the GWAS fine-mapping credible set. Column O is the conditional probability for one SNP. The test uses the published 95% credible-set overlap indicators in columns P and Q.

`tissues.tsv` keeps all 564 rows and adds SUGGESTIVE, ROBUST and REASON. Both example runs give the same 561 robust rows. Of these, 435 have both forms of support and 126 have overlap alone. **Rows 38, 76 and 483 record exactly 0.8.** They fail the strict comparison on the supplied values. The original unrounded decisions remain unknown. A plasma threshold never changes this table.

### Recheck the released data

Run the [independent comparison](../../tools/literature/coloc_reported/compare.py) with Python 3.11 or later, the Java executable and an unused report path.

```text
python tools/literature/coloc_reported/compare.py --java JAVA --jar JAR --workbook 41586_2025_8771_MOESM3_ESM.xlsx --report verified.json
```

The comparator reads the original Excel XML separately. It checks 420 plasma fields and 9,588 tissue fields per mode, the signal links, decision counts and derived probabilities. This validates the reported tables. Repeating the original fits would require matched regional inputs and analysis settings for both traits.
