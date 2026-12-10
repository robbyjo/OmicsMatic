# Native FitHiChIP significance scores and loop merging

P013 used 1-kb mouse Micro-C interactions, broad peaks, coverage-bias regression, a 1-kb to 2-Mb distance window, loose background and a 0.01 FDR threshold. The authors requested all interaction types and enabled loop merging. Run each modeled type as its own family. The paper leaves the exact FitHiChIP revision unspecified. The Java operations below implement the statistical test after expectations have been fitted and the subsequent default merge filter. The April 2024 source snapshot supports selection of a resolution from MCOOL files. [P013 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/) · [FitHiChIP method](https://doi.org/10.1038/s41467-019-11950-y) · [Study-period pipeline](https://github.com/ay-lab/FitHiChIP/blob/0ea1ac21be870908c672316ffbb630189dc6fae2/FitHiChIP_HiCPro.sh)

## Score fitted expectations

```sh
java -jar omicsmatic-0.4.1.jar fit-hichip score-expected \
  --interactions complete-fitted-table.tsv.gz --out scores
```

The headered, whitespace-delimited input supplies six ordered BEDPE coordinates, the observed integer count in column seven and a column named `exp_cc_Bias`. Accepts plain text and gzip. Include **every modeled row** for the intended multiple-testing family before applying any Q cutoff. Supply the expectations from the coverage model; users starting from a raw map can run the original workflow to obtain them. [Original significance calculation](https://github.com/ay-lab/FitHiChIP/blob/0ea1ac21be870908c672316ffbb630189dc6fae2/src/FitHiC_SigInt.r)

The default trial total truncates the sum of the fitted expectations to an integer and uses the source’s equal-occupancy cap of 2,147,483,647. Each contact’s trial probability is its fitted count divided by that total. For observed count *k*, the original evaluates the binomial mass at *k* plus the probability of a larger count. Java uses JDistlib for both terms. Benjamini–Hochberg adjustment uses all finite tests in the supplied family. The output `scored.tsv` retains anchors and count, then `exp_cc_Bias, p_Bias, dbinom_Bias, P-Value_Bias, Q-Value_Bias`.

Input expectations serialized at limited precision can change a reconstructed trial total near an integer boundary. Use `--trials N` when the exact original total is known. To evaluate an earlier table containing its original `p_Bias` values, use `--stored-probability true --trials N`. With a chromosome extract, local BH Q values can differ from published genome-wide Q values. Undefined model probabilities produce `NA` tails and a warning. A reported zero tail can reflect finite-precision underflow.

## Merge nearby significant cis loops

```sh
java -jar omicsmatic-0.4.1.jar fit-hichip merge \
  --interactions scores/scored.tsv --resolution 1000 --fdr 0.01 --out merged
```

The input can also be the original FitHiChIP scored or significant interaction table. The merger reads six BEDPE anchor columns, integer contact count in column seven and P and Q in the final two fields. It uses cis rows with a finite Q strictly less than the threshold. Original terminal `NA` Q values are skipped. Use a positive resolution matching the source data. The command retains the first significant occurrence of each unordered bin pair and reports duplicate counts. As in the source, bin IDs come from the integer quotient of anchor end and resolution. A warning records input intervals for which this reconstructs different coordinates.

On each chromosome, loop pixels form components by eight-neighbor connectivity. Within each component, representatives are considered in order of increasing Q, decreasing contact count, then increasing bin indices. A representative suppresses remaining pixels within two bins on **both** axes, including the boundary. Equal-size components keep the input order of their first pixels. Each output row in `loops.tsv` has the source’s 15 columns. The four `bin*_low/high` columns bound the entire component, and `sumCC` sums counts of its unique pixels. `StrongConn` counts all significant pixels within that rectangle, including pixels from a separate enclosed component, and divides by the rectangle’s area in bin pairs. [Original merge algorithm](https://github.com/ay-lab/FitHiChIP/blob/0ea1ac21be870908c672316ffbb630189dc6fae2/src/CombineNearbyInteraction.py)

## Observed-data comparison

The authors' public human chromosome 16 example contains 275,041 fitted interaction rows at 5 kb. Across two runs of the native scorer, the largest absolute difference from R 4.6.2 was 3.11 × 10⁻¹⁵ for a P value and 1.23 × 10⁻¹⁵ for a Q value. One run recalculated the trial total from the chromosome's expectations. The other used the released `p_Bias` values and 62,392,882 trials, as independently inferred from the published one-count binomial tails. The chromosome-only BH correction yielded 1,919 contacts with Q < 0.01. The deposited whole-analysis Q values yielded 1,930. Feeding these original Q values to the native merger reproduced all 1,094 original representatives in order, with agreement in all 15 output fields. [Final packaged comparison](NATIVE-COMPARISON-FINAL.json) · [Native-only package comparison](NATIVE-COMPARISON.json) · [Source table and exact restore command](NATIVE-REFERENCE.json)

Four fresh, complete original human foregrounds supplied another 120,342 fitted rows. The native scorer and merger were run in sequence. The original and Java workflows agreed on every significance decision, all 152 significant contacts, and the order, coordinates and component summaries of all 110 representatives. The largest absolute P and Q differences were 3.89 × 10⁻¹⁵ and 1.32 × 10⁻¹⁴, respectively. The counts sum four overlapping model families. [Complete foreground comparisons](NATIVE-FOREGROUNDS.json)

**Empty, invalid or unavailable inputs.** A valid table with no eligible loops produces a header-only output and a warning. Missing input gives SKIP3. Invalid records give FAIL2 with the diagnostic in `WARNINGS.md`. Inspect `analysis-status.json`, `manifest.yaml` and the warning file before using a result.
