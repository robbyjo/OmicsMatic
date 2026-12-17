# Plot paired association results and set intersections

`study-plot` takes local tab-separated tables and writes an offline SVG figure plus the numbers behind it. Both modes run entirely in Java. Use your package filename in place of `omicsmatic.jar`. The R packages are only needed when repeating the independent comparisons below.

**Check the exit status before using a plot.** For **SKIP3**, restore the named input or leave the analysis skipped. For **FAIL2**, fix the reported option, header, position, value or identifier. Use a fresh output directory on retry. Inspect `analysis-status.json`, `manifest.yaml` and any `WARNINGS.md`. Even a successful run can have unmatched rows or unavailable LD values.

## Paired associations

Save these tables as `first.tsv` and `second.tsv`. The first includes coordinates, so the output also shows both regional profiles.

```tsv
id	p	chr	pos
a	0.00002	1	12000
b	0.07	1	16000
c	0.12	1	18000
```

```tsv
id	p
c	0.2
b	0.04
a	0.2
```

```sh
java -jar omicsmatic.jar study-plot locus --input first.tsv --second second.tsv --title1 "Study A" --title2 "Study B" --out comparison
```

In `plot.svg`, the first study is on the horizontal axis and the second is on the vertical axis. Both use −log₁₀(P). The highlighted marker is b because 0.07 + 0.04 is the smallest sum. This display does not estimate a posterior probability or demonstrate colocalization.

* Use `id` or `rsid` and `p` or `pval`. Override the headers with `--id1`, `--value1`, `--id2` and `--value2`. Use `--metric1 z` for a two-sided normal score or `--metric1 logp` for an already transformed nonnegative −log₁₀(P). The same choices apply to `--metric2`. A reported P of zero uses the smallest positive normal double for display. Supply log scores to preserve more extreme values.
* Matching is exact. Check `matched.tsv` for the input row indices, scores, positions, color and selection flag. Repeated identifiers create every matching row pair with a warning. The join is capped at one million pairs. `exclusions.tsv` records unmatched rows, literal NA in an ID or score and any position exclusions. Use comparable identifiers and coordinate systems. Conflicting positions fail. Supplying `chr` and `pos` in either file requires a single chromosome among matched points. Coordinates and LD are never queried remotely.
* The default selects the minimum sum of P values with ties in identifier order. If any matched value uses z, logp or zero P, it maximizes the sum of log scores, following [LocusCompareR 1.1.0](https://github.com/boxiangliu/locuscomparer/blob/ad2c687d84ac0e2939f34c9137b0df35ca3451bb/R/locuscompare.R). Use `--lead ID` to specify a shared marker.
* `--profile figure5f` follows the [P073 released plotting code](https://github.com/boxiangliulab/AIDA_phase1_sQTL/blob/81c54ad947c843d78255ba8ac623f79a6863df43/Figures/Figure5/Figure5F.R#L45-L66). It requires raw P values and coordinates, keeps the first matched pair at each position in the first table’s order, and chooses the first minimum P product. The example selects a under this rule. No lead override is allowed. Check warnings for product underflow.
* For coloring by linkage disequilibrium, add `--ld supplied.tsv` with `SNP_A`, `SNP_B`, `R2`. Only rows with the selected lead in SNP_A are used. Each SNP_B must have a single finite value in [0,1]. The five intervals end at 0.2, 0.4, 0.6, 0.8 and 1, inclusive. **Blue also covers unknown LD.** Check the r2 field for NA. The selected marker is a purple diamond.

## Exclusive and inclusive set counts

Save as `membership.tsv`.

```tsv
id	A	B	C
one	1	1	0
two	1	0	1
three	0	1	0
four	1	1	1
```

```sh
java -jar omicsmatic.jar study-plot upset --input membership.tsv --order frequency --out overlap
```

Use unique IDs and 2–30 membership columns containing only 0 or 1. By default all columns after id are sets. To restrict or reorder them use `--sets A,B,C`. Read `sets.tsv` for the exact key order and individual set sizes.

For key 110, `intersections.tsv` reports an exclusive count of 1, an inclusive intersection of 2 and an inclusive union of 4. Only the first row belongs to A and B alone. Two rows contain both A and B. All four contain at least one. The chart shows **exclusive counts**. Only observed, nonempty combinations get rows. All-zero memberships remain in `members.tsv` as exclusions. That file also distinguishes displayed combinations from those omitted by the display limit.

* `--order frequency` sorts by descending count and `--order degree` by ascending number of sets. Both break ties by ascending binary key. `--limit` defaults to 40 and applies to the figure only.
* For R030 use `--order ggupset-degree-reverse --limit 77` with the released row order. This sorts by descending degree, then ascending frequency, then reverse first appearance. Automatic set order follows decreasing membership totals. Ties use first appearance, then Java string order, which may differ from locale sorting. The 77 combinations appear in two panels on one scale.

## Evidence and limitations

| Source | What was checked |
| --- | --- |
| [P072](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786718/) | Nine published chromosome 11 pairs from Tables 3 and 6 compare random effects with MR-MEGA. The highlighted identifier is rs1944734. The study's original eQTL comparison requires different inputs. |
| [P073](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631754/) | Table 11 provides 148 paired lead summaries. Their row keys distinguish repeated markers. The original Figure 5f merged and LD files are referenced locally in the script. A separate numerical fixture checks that script's selection rules. |
| [P074](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807872/) | Reports LocusCompareR 1.0.0 for visual checking. Supplementary Table 9 does not supply the regional association pairs. |
| [P102](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549052/) | Table 18 provides 278 selected pairs across 99 distinct structural variants. This is a scatterplot check across loci. The paper names version 0.2.1, which was not tested. |
| [R030](https://pmc.ncbi.nlm.nih.gov/articles/PMC11179420/) | The paper credits UpSetR. The [released script](https://github.com/LoosTeam/Hemerich_BMI_gene_prioritization/blob/b2e7d742d8df70385c1599ba79f0a0e7066bfed1/UpSet_plot/UpSet_BMI.R#L4-L16) loads it and draws through ggplot2 and ggupset. All eight set totals and all 77 bar positions and counts matched on 2,778 released rows. **Table S9 has 2,777 rows, one fewer singleton.** One plot-file label contains a non-UTF-8 byte. The verifier keeps labels opaque and checks the entire ASCII membership column. |
| [P013](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/) | All eight sheets of Supplementary Table 1 give 152 exclusive bins in total. The check expands them to anonymous memberships. These counts are separate from the paper's differential-expression plots, whose original memberships were unavailable. |
| [P054](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/) and [P085](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631771/) | These papers report set overlap displays. The validation checks package counting conventions. It does not recreate the original study memberships. |

The R comparison uses [LocusCompareR 1.0.0](https://github.com/boxiangliu/locuscomparer/blob/bef6594628f4f3e6b67cd23ad81366fe9c524723/R/locuscompare.R) and 1.1.0 on the package example tables. Both produced 4,872 paired rows for 4,851 distinct identifiers, with the same highlighted marker rs9349379. The maximum absolute difference across 19,488 log scores was below 5 × 10⁻¹⁴. The color fixture checks matched IDs in sorted order. Java always maps the lead by identifier.

The [R reference](study-plot/reference.R) also uses [UpSetR](https://cran.r-project.org/package=UpSetR) 1.4.1, [ComplexUpset](https://cran.r-project.org/package=ComplexUpset) 1.3.3, [ggupset](https://cran.r-project.org/package=ggupset) 0.4.1 and ggplot2 4.0.5 on R 4.6.1. It compares exclusive counts and inclusive intersections and unions for R030 and the BSGM48hr_open sheet from P013. Python checks all eight sheets. The Java SVG layout is independent.

### Repeat the comparisons

Use Python 3.11 or later and R with the packages above. To see the required public files, run this command from the repository root.

```sh
python -B -c "import sys; sys.path.insert(0,'docs/literature/study-plot'); import verify; print(verify.sources())"
```

Save each file in one folder using its listed local name. The [verifier](study-plot/verify.py) checks all digests before loading the two R releases. It reads the remaining inputs as data. If the files or optional packages are unavailable, skip the comparison until they can be supplied.

```sh
python -B docs/literature/study-plot/verify.py --source sources --jar omicsmatic.jar --java /path/to/java --rscript /path/to/Rscript --out verification.json
```
