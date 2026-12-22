# Compare SuSiE fine-mapping resolution across panels

Use `susie-tools resolution` to compare **existing credible sets** by the frequency of the lead variant. It reports the number of members, the physical span and the distribution of member posterior inclusion probabilities (PIPs). It runs in Java on plain or gzip-compressed TSV. To fit a model first, see [the SuSiE workflow](../vignettes/susie-tools.md).

**Before comparing panels**, check the populations, lead selection, coverage, credible levels and variant coordinates. The distributions describe the sets observed in each panel. They do not match the same loci between panels or estimate the effect of changing imputation methods on a fixed set of loci.

## Try a small panel

Save this example as `members.tsv` with tab separators.

```tsv
Set	trait	loci	Component	CS_SNP	PIP	maf_loci
A	001	1:500:C:T	L1	1:40:C:T	0.4	0.08
B	001	1:500:C:T	L1	1:40:C:T	0.99	0.08
A	001	1:500:C:T	L1	1:1540:A:G	0.6	0.08
A	002	1:880:C:T	NA	NA	NA	0.002
```

```sh
java -jar omicsmatic.jar susie-tools resolution --input members.tsv --out comparison
```

Panel A has one two-member set spanning 1,500 bp for trait 001. Panel B has one singleton spanning 0 bp. Panel A has no returned set for trait 002. Review the fit for that locus before interpreting the comparison.

- Supply one row per member. `Set` names the source panel. Keep exact trait and locus identifiers, including leading zeros. Use chromosome:position:ref:alt for the lead (`loci`) and member (`CS_SNP`). Members must be on the lead chromosome.
- Identify a set by panel, trait, locus and `Component`. A member may recur in different components. Repeated members within one set fail validation. The grouping is independent of row order.
- Supply the marginal `PIP` in [0, 1] from the fitted analysis. PIPs can sum to more than one in a set. The program leaves the original values unchanged. Use the separate conditioning command for within-effect probabilities.
- Supply the **lead** minor allele frequency `maf_loci` in [0, 0.5]. Rare means below 0.01, Common means above 0.01 and Boundary means exactly 0.01. If supplied, `variant_loci` must agree. Keep the same frequency for each panel, trait and locus.
- For a locus with no set, supply one record with literal `NA` in all three of `Component`, `CS_SNP` and `PIP`. Never combine it with a returned set at the same panel, trait and lead. Unlisted loci cannot be counted.

## Read the output

| File | Interpretation |
| --- | --- |
| `sets.tsv` | One row per component or explicit NO_CS record. Span in bp is maximum minus minimum member position. Multiple alleles can share one position. |
| `summary.tsv` | Loci, no-set counts, real sets, memberships, singletons, multiple alleles at one position and median member PIP, by panel and lead group. |
| `distribution.tsv` | Counts and fractions of **returned sets** in each size and span bin. A group with no returned sets has undefined fractions. |
| `quantiles.tsv` | All 981 probabilities from 0.010 through 0.990 in steps of 0.001 for each nonempty group. The type 7 sample quantile interpolates between adjacent sorted PIPs at zero-based index (n − 1) × q. Match rows by group and quantile to draw a Q–Q plot with imputation on x and sequencing on y. |

Size bins are 1, 2, 3–5, 6–10, 11–50 and >50. Distance bins are 0, (0, 1), [1, 10), [10, 100) and ≥100 kb. The positive boundary convention is explicit here because the R038 data contain no spans of exactly 1, 10 or 100 kb. Quantiles weight every membership equally, so larger sets contribute more observations.

**Check `WARNINGS.md`, `analysis-status.json` and `manifest.yaml`.** Restore missing inputs after SKIP3. For FAIL2 correct the named format, identifier, frequency, probability or grouping problem. Use a new output directory for every retry. A successful run can include NO_CS and Boundary records.

## Reproduce Extended Data Figure 6 of R038

[Wainschtein et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851931/) compared 95% credible sets across whole-genome sequencing (WGS), HRC + UK10K and TOPMed imputation. The [member table](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM4_ESM.gz) uses UK10K for HRC + UK10K. The [figure archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM13_ESM.zip) uses HRC+UK10K. The verifier applies this name mapping only during comparison.

| Panel | Common sets | Rare sets | No set | Common singletons | Rare singletons |
| --- | ---: | ---: | ---: | ---: | ---: |
| WGS | 25,011 | 5,048 | 355 | 7,291 | 2,964 |
| HRC + UK10K | 23,783 | 3,785 | 317 | 6,066 | 1,990 |
| TOPMed | 24,475 | 4,617 | 282 | 6,624 | 2,377 |

The 1,373,141 input rows cover 34 traits. The 31,957 distinct lead strings appear in 35,496 panel–trait–lead combinations. This count uses literal IDs without coordinate conversion. The 86,719 real sets contain 1,372,187 member records. Five multi-member sets have zero physical span.

**The published size and span tables use different denominators.** Panel c contains 87,673 rows. Its size-one bin includes 954 placeholders along with 27,312 real singletons. Panel d includes only the 86,719 returned sets. The Java output keeps NO_CS separate. The verifier counts each placeholder once in the size-one bin only when reconstructing panel c.

From the repository root, use Python 3.10+, Java 17+ and base R. Select executables with `--java` and `--rscript` if needed.

```sh
python -B tools/literature/susie-resolution/check.py --jar build/cli/omicsmatic-0.4.1.jar --out r038
```

The [verifier](../../tools/literature/susie-resolution/check.py) retrieves the two original files, checks their size and SHA-256, runs Java and writes `comparison.json`. For an offline check, supply `--source-dir` containing both files under their original names. [Base R](../../tools/literature/susie-resolution/verify.R) independently checks membership counts, spans and all 5,886 quantiles. The verifier compares the 7,848 PIP values in panels a and b, including the repeated WGS series, and the complete multisets of bin rows in panels c and d. The figure tables lack component IDs, so the comparisons preserve repeated rows within each panel, trait and lead.

This check uses released aggregate estimates. Reproducing the original model fits would require the matching study inputs, including the LD and association data.
