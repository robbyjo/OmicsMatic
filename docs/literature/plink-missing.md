# Differential genotype missingness in PLINK panels

`plink-tools --task test-missing` tests whether genotype call availability differs between cases and controls. It runs offline in Java on a variant-major BED/BIM/FAM set. Imputed dosages, phenotype association, covariate models and permutations are outside this command.

**Check the sample ledger and excluded rows before using a filtered panel.** Unknown sex and missing phenotypes can change the tested counts. A completely missing marker has no variation in missingness and cannot be tested. It remains in the optional output. Use [call-rate, frequency and HWE filters](plink-native-qc.md) separately.

## Example

```sh
java -jar omicsmatic.jar plink-tools --task test-missing --bfile cohort --min-missingness-p 1e-5 --out inspection
```

Supply a prefix for three matching local files. Inspect `inspection/variants.tsv` and `inspection/samples.tsv`. To produce a separate panel after deciding on the rule, repeat with a new destination and `--write-bed true`.

- The FAM phenotype column defaults to control 1 and case 2, with 0, −9 and NA missing. `--binary-coding 0/1` changes control to 0 and case to 1, leaving −9 and NA as missing. Supply integer tokens. Unknown sex (0) is excluded unless `--allow-no-sex true`. Nonfounders participate.
- Human autosomes, chromosome 0, XY and MT use the stored diploid missing code. Male heterozygotes on X and Y count as missing. Y uses only males. Check chromosome labels and move pseudoautosomal loci to XY first. No assembly or sex is inferred.
- `--midp true` gives half weight to **all** conditional tables tied with the observed table. The ordinary probability-ordered two-sided Fisher test is the default. This is a comparison of missing and called counts between groups. [Dominant and recessive genotype tests](plink-fisher.md) use different tables.
- `--pfilter P` limits only the five-column `plink.missing` report to unadjusted P **at or below** the threshold. It cannot filter a genotype panel.
- `--min-missingness-p P` excludes a tested variant when its P is **strictly below** the cutoff. With `--bonferroni-tests N` this uses the smaller of 1 and N times the raw P. Specify the full testing family explicitly. Changing the report threshold leaves this family unchanged.
- `--max-missingness-gap FRACTION` excludes a variant when the absolute difference between the two missing rates **exceeds** the fraction. Comparison uses integer cross products and the supplied decimal threshold. When both exclusion rules are set, failing either one excludes the marker.
- `--write-bed true` requires an exclusion threshold. The output `filtered.bed`, `filtered.bim` and `filtered.fam` preserves packed calls, BIM order and **all** original participants, including those excluded from the test. Protect the output as genotype data. The scan neither recodes haploids in the written panel nor removes participants.

## Compare the paper rules

The commands below isolate the differential missingness step. Apply study-specific sample, ancestry, frequency, relatedness, call-rate and other QC restrictions in their original order.

| Paper | Rule to evaluate | Interpretation |
|---|---|---|
| [R022, Nature](https://doi.org/10.1038/s41586-024-08217-y) | `--min-missingness-p 1e-5` | The GEL study compared 3,618 cases with 13,667 controls. The authors also specify MAF ≥ 1%, overall missingness ≤ 2% and HWE P ≥ 10⁻⁵. |
| [P243, AJHG](https://doi.org/10.1016/j.ajhg.2024.05.017) | `--min-missingness-p 0.1 --bonferroni-tests N` | Use the actual test count N for each of the three separately processed cohorts. The authors first excluded palindromic markers and call missingness above 5%. They do not provide N. |
| [R048, AJHG](https://doi.org/10.1016/j.ajhg.2024.04.009) | `--min-missingness-p 1e-4` | The IBD analysis used a raw call-rate difference P threshold. For the separate population-frequency screen, use the unadjusted P as `diff_p` only after checking the cohort, marker alignment and intended test. Never fill an untested value with zero. |
| [R039, Nature](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/) | `--max-missingness-gap 0.02` | The [cited iPSYCH procedure](https://pmc.ncbi.nlm.nih.gov/articles/PMC10839245/) requires at most two percentage points of difference. The separate [RICOPILI command](ricopili.md) includes the ordered QC stages. |

The papers describe their selection rules with different levels of detail. They do not establish that the same PLINK executable, exact-test option or command was used for each missingness calculation. The catalog associations are context for these controls. They should not be read as new software citations.

## Reading the reports

`plink.missing` uses PLINK's five columns in BIM order. F_MISS_A and F_MISS_U are fractions among eligible cases and controls. This tab-separated report uses Java double precision instead of the four significant digits in the original text. The [PLINK association manual](https://www.cog-genomics.org/plink/1.9/assoc#test_missing), [test loop](https://github.com/chrchang/plink-ng/blob/54279f68b0cb40cfa9c9f0441dd2416f5eb62d0c/1.9/plink_assoc.c#L10147-L10225) and [Fisher implementation](https://github.com/chrchang/plink-ng/blob/54279f68b0cb40cfa9c9f0441dd2416f5eb62d0c/1.9/plink_stats.c#L768-L864) define the reference behavior.

Use `variants.tsv` for the full per-row record. BIM_ROW is one-based so repeated IDs remain distinguishable. CASE_MISSING, CASE_TOTAL, CONTROL_MISSING and CONTROL_TOTAL give both denominators. ADJUSTED_P equals P when no multiplier is supplied. ABS_GAP is a fraction. FAIL_P and FAIL_GAP identify the rule behind EXCLUDE.

| Status | Required action |
|---|---|
| OK | Check the two counts and rates alongside the unrounded P. |
| UNDERFLOW | Use natural LOG_P. A printed zero is a floating-point limit. |
| NO_MISSING | Both groups have complete calls. No Fisher test is needed. |
| ALL_MISSING | Remove uncalled markers during overall call-rate QC. |
| NO_GROUP | Check the sex-specific denominator. Do not interpret an unavailable comparison as a pass. |

**SKIP3** means the panel or an eligible case or control group is missing. Restore the file or check phenotype coding and sex. **FAIL2** means the request or input is invalid, or a requested filtered dataset would be empty. Read the console and `WARNINGS.md`. Retry with a new output directory after correcting the cause. A failed or skipped run does not publish partial genotype files.

## Independent checks

Both packaged builds were compared on 13 deterministic panels with PLINK 1.90b7.1 (18 October 2023), PLINK 1.9.0 (27 September 2026) and exact conditional enumeration using integer binomial coefficients. The checks cover each reported rate and probability, tested and untested marker identities, strict cutoff decisions, alternative coding, sex chromosomes, missing phenotypes, unknown sex, underflow, filtering and the retained packed genotypes. See [results and source hashes](plink-missing/RESULTS.json).

**All calls in the comparison are simulated.** R022 and P243 use published sample sizes. The P243 panels use post-QC counts with a hypothetical 100,000-test family. The second R022 cohort reuses the GEL rule as a sensitivity check. R048 and R039 use illustrative sample sizes. The comparison does not establish participant-level findings, original software settings or the variants excluded by the studies.

For example, at the R022 GEL sample sizes, eight missing case calls with all controls called give a two-sided P below 10⁻⁵. Seven missing case calls do not. These numbers apply only to those group sizes and zero missing controls.

To reproduce on Windows, run from the project root with Python 3.11 or newer and the executable JAR. The download step is optional and for validation only. Use it only when installation is permitted. Without a permitted environment, skip the upstream comparison and run Java alone.

```powershell
python tools/literature/plink_missing/prepare.py --out originals
python tools/literature/plink_missing/verify.py --java "$env:JAVA_HOME/bin/java.exe" --jar omicsmatic.jar --plink originals --out comparison
```

The comparison scripts use fresh output paths and verify both executables against the repository's pinned hashes. No original runtime or participant data are bundled.
