# Sample heterozygosity from PLINK hard calls

Use `plink-tools --task het` for diploid human autosomes. This Java command reads a variant-major BED/BIM/FAM prefix. It requires no PLINK installation. It reports observed heterozygosity, an inbreeding coefficient and optional two-sided outlier flags. It leaves samples and markers untouched.

**Before running**, define the eligible cohort, missingness filters, allele-frequency threshold and marker panel. Review ancestry and linkage disequilibrium. Use the [PLINK 1.9 guidance](https://www.cog-genomics.org/plink/1.9/basic_stats#het) to assess whether sample frequencies are appropriate. This command estimates frequencies within the retained cohort only. External frequencies, sex chromosomes, dosages, `--ibc` and automatic LD pruning are outside its scope. Protect all individual-level reports.

## Examples

Replace `panel` with your filtered prefix and choose a fresh output folder each time.

```sh
java -jar omicsmatic.jar plink-tools --task het --bfile panel --out baseline
java -jar omicsmatic.jar plink-tools --task het --bfile panel --small-sample true --sd sample --cutoff 3 --boundary strict --out checked
java -jar omicsmatic.jar plink-tools --task het --bfile panel --groups groups.tsv --sd population --cutoff 3 --boundary inclusive --out grouped
```

The second example asks for the small-sample correction and a pooled screen. The third illustrates a different SD and boundary convention. These are explicit choices for comparison. Select conventions in advance.

* Supply `--keep FILE` for two whitespace-separated fields FID and IID, without a header. Pairs must be unique. Matching is exact and case sensitive, with results in FAM order. Absent pairs are reported. A FAM founder has both parent fields set to 0.
* Use six-column BIM rows with chromosomes 1 through 22 and nonnegative positions. Rows are counted in file order, including repeated IDs. A missing allele label generates a warning. The calculation uses raw genotype codes. Remove duplicate markers upstream if required.
* To screen by group, supply an exact tab-separated header `FID`, `IID`, `GROUP` and one matching row per retained sample in any order. Use predetermined groups. Without this option the screen pools retained samples. Groups affect the screen only. For group-specific allele frequencies run each cohort separately with `--keep`.

## Calculations and output

The [PLINK 1.9 implementation](https://github.com/chrchang/plink-ng/blob/bceae81647e473639d6a4a99be8d23821ae3566f/1.9/plink_misc.c#L3887-L4052) provides the comparison target.

| Field in `het.tsv` | Interpretation |
| --- | --- |
| FID, IID | Sample pair in FAM order |
| N(NM) | Number N of informative markers called for this person |
| O(HOM) | Observed homozygote count O |
| E(HOM) | Sum E of expected homozygosities over the same called sites |
| F | Method-of-moments inbreeding coefficient (O − E) / (N − E) |
| HET_RATE | Observed heterozygosity fraction (N − O) / N, the quantity used for the optional screen |
| STATUS | OK or NO_CALLS. With no calls, F and HET_RATE are NA |

Allele frequencies use retained founders by default. `--nonfounders true` includes all retained samples for ordinary frequencies. Skip sites with no calls or a monomorphic frequency reference. If a site has calls only in nonfounders, the ordinary founder calculation uses p = 0.5 with a warning. Per-site expected homozygosity is 1 − 2p(1 − p). The `--small-sample true` calculation multiplies the heterozygosity term by n / (n − 1) for n called founder **alleles**. It skips sites lacking founder calls and uses founders even if both switches are true. Missing genotypes contribute to neither count. The output retains double precision.

For a screen, supply both `--sd sample` (divisor N − 1) or `--sd population` (divisor N) and a positive `--cutoff` in SD units. N here counts usable people in a group. The default `--boundary strict` flags absolute Z above the cutoff. `inclusive` includes equality. Decisions use squared deviations calculated from decimal rate values before rounding Z.

**Review `WARNINGS.md` first.** `screen.tsv` records mean, SD, Z and the decision. Investigate REVIEW rows before excluding anyone. KEEP means only that this screen passed. NO_CALLS rows are omitted from group statistics. Groups with fewer than two usable rates or zero SD have no outlier decision for usable rows (UNRESOLVED). Check group counts and status in `groups.tsv`. Check input hashes and variant counts in the session manifest.

**SKIP3** means a required file is missing, no sample pairs overlap or no markers are informative. Restore inputs, review the retained founders and panel or skip this step. **FAIL2** means invalid input, settings or another failure. Correct the specific error, check the FID/IID mapping, BED dimensions and chromosome codes, then use a new directory. A failed or skipped analysis publishes no partial heterozygosity table.

## Links to the catalog

| Study | Reported use and limits |
| --- | --- |
| [P175](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504339/) | Screened heterozygosity rates more than 3 SD from a population mean. Also applied a 3% sample missingness criterion separately. |
| [P176](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824618/) | The 163-sample genome-wide study reports PLINK 1.9.0, up to 2% genotype and sample missingness, MAF at least 1% and a two-sided 3 SD screen. It reports 443,059 passing variants. Its separate exome QC used PLINK 2 with different thresholds. The GWAS SD divisor, boundary, exact statistic and filtering order remain unspecified. |
| [P191](https://pmc.ncbi.nlm.nih.gov/articles/PMC13384252/) | Used ancestry-specific means and a strict 3 SD cutoff. Supply the actual group assignments. The workflow does not infer ancestry. |

These examples implement compatible decisions on supplied panels. Exact historical commands, cohort-level genotypes and removal lists are still needed to reproduce those studies.

## Independent checks

The [offline verifier](../../tools/literature/plink_het/verify.py) uses Python 3.11 or newer. Restore the six [pinned inputs](../../tools/literature/plink_het/references.json) by filename and verify their SHA-256 values. If permitted, use [the project installer](../../tools/literature/install_plink.py) with `--home NEW_PRIVATE_HOME --allow-install`, adding `--allow-download` for approved downloads. The [version lock](../../tools/literature/plink-runtime-lock.json) lists the two official Windows builds. Skip the independent comparison if either binary is unavailable.

```sh
python -B tools/literature/plink_het/verify.py --refs INPUTS --jar omicsmatic.jar --java PATH_TO_JAVA --plink PRIVATE_HOME/plink1/plink.exe --plink2 PRIVATE_HOME/plink2/plink2.exe --work NEW_PRIVATE_DIR
```

The September 2026 PLINK 1.9.0 build serves as a compatibility control and postdates P176. PLINK 2 converts the public GEUVADIS chromosome 18 panel to BED. The verifier matches all 445 people across 367,759 markers in both ordinary and corrected runs. It checks sample order and integer counts exactly, E and F within PLINK's four-significant-digit output precision, and the rate screen against independent Python statistics. The pooled strict 3 sample SD check flags one row in each run. This unpruned single-chromosome example tests arithmetic only. No study exclusions or biological findings follow from it.

Synthetic controls cover relatives, absent founder calls, missingness, eligibility, ties and group decisions. Their 61 original PLINK rows check 107 Java rows across repeated settings. Another 69 screen rows check decisions. The verifier also exercises skips and failures. Keep individual-level files private and use the aggregate `comparison.json` for review.
