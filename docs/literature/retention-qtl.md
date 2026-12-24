# Map intron retention QTLs in one tissue

[Screen QTL markers against GWAS associations](ld-screen.md) after matching panel identifiers. Direct marker overlaps and LD estimates are reported separately.

Use `study-stats retention-qtl` for [Park and Xing, AJHG, P193](https://pmc.ncbi.nlm.nih.gov/articles/PMC12808957/). Here PI is the fraction of transcripts retaining an intron. The molecular trait differs from the transcript isoform ratios reviewed elsewhere under the same abbreviation. Run each tissue separately. Keep individual genotypes, alignments, covariates and PI measurements private.

**Check the status before reading the results.** Each command requires a fresh output directory. Exit 3 (SKIP3) means a required file or eligible donor roster is unavailable. Restore it and retry. Exit 2 (FAIL2) indicates an invalid input or computation failure. Check column names, sample membership and coordinates. Neither failure publishes partial tables. Even after exit 0, inspect `WARNINGS.md`, `manifest.yaml`, fit status and excluded records. A missing estimate does not establish absence of an effect.

## Choose the analysis

Build the Java CLI locally with `./gradlew executableJar` or `gradlew.bat executableJar`. The commands below use the resulting JAR. The statistical implementation runs in Java. R is required only for independent verification.

### Check one reported regression

For the [authors' figure deposit](https://zenodo.org/records/15653211), supply one of the original two-column tables, such as `z77-zenodo2/fig1c/input.txt`. A prepared TSV with headers `pi` and `snp` in either order also works. Supply fractions in [0,1], diploid ALT counts of 0, 1 or 2 and `NA` for missing observations.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar study-stats retention-qtl --source pairs --input z77-zenodo2/fig1c/input.txt --out xab2 --no-config --no-log
```

`fits.tsv` reports the complete-case regression with an intercept. This mode assumes the input variant and samples have already been selected. The thyroid XAB2 example has 573 observations, slope 0.12385724 and a two-sided p-value of approximately 1.747 × 10⁻²⁴³.

### Scan a tissue from SIRI output

Use [SIRI](siri.md) to prepare one tissue's `intron.PI.txt` and corresponding `samples.tsv`. The U-only table is also accepted. Retain the original sample order and fractions. Use one donor per column and at least 70 genotyped donors. Provide the matched assembly for every file, with identical contig spelling. Plain or gzip-compressed TSVs are accepted.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar study-stats retention-qtl --source siri --input tissue/intron.PI.txt --samples tissue/samples.tsv --measure junction --indels annotated-indels.bed --genotypes calls.tsv.gz --covariates covariates.tsv --out scan --no-config --no-log
```

| File | Required fields and conventions |
|---|---|
| `--samples` | `column`, `sample`. Contiguous 1-based matrix positions in order, with unique donor IDs. Use the genotyped tissue subset when constructing the SIRI matrix. |
| `--genotypes` | Begin with `chrom`, `pos`, `id`, `ref`, `alt`, then one column for each donor in any order. Sort by 1-based position in one block per chromosome. Use unique, informative variant IDs and uppercase biallelic SNVs with diploid ALT counts 0, 1, 2 or `NA`. |
| `--indels` | Tab-separated BED with 0-based start and exclusive end. Supply the annotated indel intervals, including your chosen representation of insertion sites. The code flags overlaps against 1-based inclusive introns. For a verified empty mask, use a comment line beginning with #. |
| `--covariates` | Optional. Unique `sample` and one or more numeric columns. Match exactly the same donors in any order. Encode categorical variables with reference levels, omit an intercept, and use `NA` for missing values. |

The primary model estimates the change in raw PI per additional ALT allele. Optional covariates add a separate sensitivity fit to each tested pair. They never change primary sample membership or select the lead. P193 used five genotype PCs, 15 existing PEER factors, platform, protocol and sex. Supply those columns if available. This operation does not estimate PEER factors.

1. Choose `--measure junction` for `PI_Junction` and junction inclusion counts or `--measure body` for `PI_JunctionIntron` and inclusion counts with intron-body support. Both use SIRI skipping counts. The reader checks the vector widths and validates each PI against its length-normalized counts. Zero support requires `NA`.
2. Retain U introns without annotated indel overlap. Across the full roster, require mean inclusion and skipping support of at least 2 each and mean combined support of at least 10. Require a difference of at least 0.10 between the 90th and 10th percentiles of finite PI values, using R type 7 interpolation.
3. Compute MAF among called genotypes across the tissue. Require at least 5%. Test SNVs within 200,000 bases of the exact intron midpoint, inclusive. For each pair use donors with at least 20 total supporting reads, finite PI and a genotype. Omit donors with missing covariates only in the adjusted fit.
4. Fit PI on genotype with an intercept, without a logit transformation. Report slope, standard error, residual degrees of freedom, t statistic, two-sided p-value and its natural logarithm. Use the smallest primary log p, breaking exact ties by midpoint distance and then variant ID. Mark p ≤ 10⁻⁵. This nominal threshold has no additional multiple-testing correction.

**Interpretation choices.** The paper specifies these thresholds but leaves some implementation details open. The GTEx PI column, the precise donor set for MAF and quantiles, the order of filtering and the rule for equal distances are uncertain. The choices above are explicit so users can check sensitivity. The raw scan restricts genotypes to SNVs. The summary archive mode below preserves the authors' other variant types.

Review `filter.tsv` for all introns, including failures and per-intron support. `fits.tsv` contains each tested pair. `adj_` columns refer to the sensitivity fit. Constant, singular, numerically perfect and underdetermined fits have a status and no estimates. `leads.tsv` lists the retained introns, including those without a valid test. Primary failures can leave a provisional lead. The scan holds passing introns and a set of all variant IDs in memory. It reads genotype rows sequentially and rejects reused IDs even across chromosomes. Allow space for potentially large pair-level output.

### Review published summary archives

Supply a single tissue archive directly from [Zenodo record 15201526](https://zenodo.org/records/15201526). No extraction or participant-level data are required.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar study-stats retention-qtl --source zenodo --input Brain_Amygdala.tar.gz --out amygdala --no-config --no-log
```

The reader checks the tissue, chromosome and intron path, then reads variant ID, p-value and MAF. For this deposit the interval check uses the floor of the midpoint, consistent with observed left-edge records half a base outside an exact centered window. Ranking still uses exact midpoint distance. Zero p-values retain negative infinity for `log_p`. Published rounding can prevent recovery of the original ordering.

**Do not interpret partial leads without checking the archive.** `rejected.tsv` records the original malformed or ineligible lines. A `partial` lead is based only on usable records. The `below_cutoff` flag is descriptive. Request corrected rows before calling such leads definitive. Empty files and introns with no valid tests receive no lead estimate. No missing p-value is inferred from [Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/mmc2.xlsx).

## Verification and discrepancies

The [measured results](retention-qtl/RESULTS.json) retain the following comparisons and all four lead discrepancies.

| Tissue | Table S1 leads | Same variant and printed p-value | Rejected archive lines |
|---|---:|---:|---:|
| Brain amygdala | 179 | 178 | 2,142 |
| Heart left ventricle | 414 | 412 | 3,676 |
| Thyroid | 1,524 | 1,523 | 4,424 |

The **2,113 matches** include 109 introns with rejected rows. The other 2,004 matches have no rejected lines. The four differences involve WASH2P, FRG1CP, CCDC22 and NATD1. For CCDC22 the usable lead misses the cutoff. For NATD1 the p-value agrees but the variant differs. In WASH2P the reported variant occurs as a second ID in a malformed row. Keep these cases unresolved.

**Which thyroid count applies?** The article reports 1,494 thyroid events. Table S1 contains 1,524. Limiting Table S1 to the keys present in Figure S4 removes 30 thyroid rows and five left-ventricle rows with comma-separated strands. All amygdala rows remain. On that roster the archive leads match 1,493 of 1,494 in thyroid, 407 of 409 in left ventricle and 178 of 179 in amygdala. The four discrepancies persist. The thyroid row with a printed zero p-value remains in both rosters. The key comparison establishes which records differ, but the authors' reason for the exclusion is unknown.

The five released PI regressions agree with [R lm](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html). Four reproduce published leads and one evaluates a shared ABO variant across introns. Across 49 tissues, the 30,872 paired p-values reproduce the Figure S1 correlation of 0.953838 after the authors' transformation. The 163 missing adjusted values remain missing. The 30,565 single-strand-token records exactly match the Figure S4 keys, with two gene-label differences between SEPT3 and 45903. Table S1 cells C4590 and C18431 store the numeric value 45903 with [Excel date format 16](https://learn.microsoft.com/en-us/dotnet/api/documentformat.openxml.spreadsheet.numberingformat?view=openxml-3.0.1). This is consistent with a spreadsheet date conversion. Preserve both source labels and join on tissue, intron and variant. These results do not reproduce all 49 scans from controlled GTEx data.

For independent checks use Python 3.11 or later with assertions enabled and R with its standard packages. Put the original workbook under `P193-mmc2.xlsx`, the figure archive under `irQTL.figs.tar.gz` and the three archives `Brain_Amygdala.tar.gz`, `Heart_Left_Ventricle.tar.gz` and `Thyroid.tar.gz` in `references`. Use fresh destinations.

```sh
python3 tools/literature/retention_qtl/verify.py references Rscript java build/cli/omicsmatic-0.4.1.jar checks
python3 tools/literature/retention_qtl/chain.py java build/cli/omicsmatic-0.4.1.jar chain.json
```

The first check also compares 499 synthetic variant–intron pairs and their adjusted fits against R and tests failure handling. The second generates 90 synthetic donors, measures PI from 3,240 SAM alignments, reverses genotype column order and verifies the nearest member of a tied pair. It also checks that duplicate variant IDs at different positions on the same or another chromosome trigger FAIL2 without publishing estimates.
