# Compare exported Ingenuity Pathway Analysis results

**Supply existing canonical pathway results.** The Java command ranks them within contrasts, checks overlaps and compares reported pathways across contrasts. It runs locally. Generating new IPA enrichment, predicting activation and querying the QIAGEN knowledge base require separate access and are outside this command. If those inputs are unavailable, skip that step. Do not supply raw expression, unadjusted p-values or nominal significance scores here.

## Input and command

Use a UTF-8 TSV with a unique combination of contrast and pathway on each row. Here is a small example.

```tsv
contrast	pathway	neglog10_bh	ratio	z_score	molecules	down	unchanged	up	outside
A	Pathway 1	2	0.2	2	G1,G2	0/10	0/10	2/10	8/10
B	Pathway 1	3	0.2	-2	G1,G3	2/10	0/10	0/10	8/10
B	Pathway 2	1	0.3	NA	G4,G5,G6	NA	NA	NA	NA
```

```sh
java -jar omicsmatic.jar ipa --input pathways.tsv --alpha 0.05 --z 2 --out checked
```

- `neglog10_bh` is the **negative base-10 logarithm of an already BH-adjusted p-value**. Never adjust this score a second time. Higher values rank first within each contrast. Exact ties share the lowest occupied rank.
- `ratio` is the reported fraction from zero to one. Supply distinct comma-separated identifiers in `molecules`. No identifier or pathway name mapping is applied.
- Supply `z_score` as a signed number or one of blank, `NA`, `NaN` or `#NUM!`. Missing values stay unavailable even when the adjusted value passes.
- The four count columns are optional as a group. Supply all four or leave all four missing per row. Each count is a numerator and common denominator, such as `2/10` or `2/10 (20%)`. Printed percentages are descriptive. The program checks the counts directly.

## Read the results

**Check `WARNINGS.md` first.** Exit 3 means supply a missing input and retry. Exit 2 means check the header, scores, duplicated keys, molecule lists, denominators and options. Use a new output directory after a failure.

- `pathways.tsv` reports the original score, rank, reconstructed adjusted value, activation category, significant flag and count checks. The command compares the score directly with `-log10(alpha)` using strict greater-than. Reconstructed values that underflow are shown as `NA`. A rounded export may not resolve a borderline decision. The sign categories use inclusive Z thresholds independently of significance.
- `REVIEW` flags discrepancies. Check whether all four numerators sum to the denominator and whether the first three sum to the molecule count. Their combined fraction must agree with the reported ratio within 0.000500001, allowing three decimals and floating-point rounding. `NO_COUNTS` leaves that check unavailable. All supplied rows remain in the statistics, including rows flagged for review.
- `summary.tsv` counts adjusted values below the cutoff by contrast and splits directional hits by sign. The missing Z count covers every row.
- `comparison.tsv` groups exact pathway names. Unreported contrasts are counted separately. `both_directions` requires at least one significant contrast above the positive Z threshold or at its boundary and another significant contrast at or below the negative threshold. This is a descriptive comparison without a test for differences between contrasts.

## Verify the two skeletal study exports

The [P007 article](https://doi.org/10.1038/s41586-026-11053-x) describes separate analyses for regulatory elements and differential expression. [All six IPA observations](catalog-20261225-r4/README.md) span five papers. Each analysis requires its own background, database release and settings. The P007 example verifies two published exports. It cannot establish that the same thresholds were used in the other papers.

1. Get the [authors’ archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668659.1/41586_2026_11053_MOESM3_ESM.zip). Verify the digest in [RESULTS.json](ipa/RESULTS.json). Keep the source terms with the data.
2. From `2026-01-02293B-s3/`, copy `Supplementary Table 11.xlsx` and `Supplementary Table 12.xlsx` to a local directory named `tables` as `P007-11.xlsx` and `P007-12.xlsx`. The respective worksheet names are `IPA` and `table_ASE_IPA_raw_output`. **The internal captions say Tables 14 and 15.** Use the archive filenames, sheet names and SHA-256 values to identify the two inputs. Table 10 lists inputs and the background.
3. Run the [standard-library Python verifier](../../tools/literature/ipa/p007.py) from the repository root before and after the Java command.

```sh
python tools/literature/ipa/p007.py tables pathways.tsv
java -jar omicsmatic.jar ipa --input pathways.tsv --out checked
python tools/literature/ipa/p007.py tables pathways.tsv --audit checked
```

The verifier checks each export row against the original spreadsheet cells, including tied ranks, the reconstructed BH values, literal missing-score codes, signs, threshold decisions and molecule counts. It also checks every cross-contrast comparison.

| Export | Rows | Adjusted value below 0.05 | Positive hits | Negative hits | Missing Z in all rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| ST11 | 1,122 | 60 | 0 | 3 | 486 |
| ST12 | 1,309 | 217 | 2 | 58 | 358 |

All 1,122 ST11 rows agreed with the supplied counts and ratios. ST12 had no count breakdown. Of 1,354 distinct pathway names, 1,077 occurred in both exports and 29 passed the adjusted cutoff in both. The cutoff and absolute Z threshold of two are choices for this diagnostic check. These comparisons do not independently validate the underlying pathway assignments.
