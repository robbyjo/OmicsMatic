# Autosomal genotype quality control in Java

**Check `WARNINGS.md` when present and inspect `final-threshold-violations.tsv` before using a cohort.** Filtering changes the denominators of earlier tests. Use `--final-check fail` to withhold genotypes if any final check fails.

## Example

Supply a variant-major biallelic BED fileset with matching BIM and FAM, contiguous chromosome blocks and unique marker IDs. The TSV has four tab-separated columns headed `fid`, `iid`, `include`, `group`. Name each FAM pair once. Choose `yes` or `no`, then `control`, `case` or `unassigned`. The table defines control status independently of FAM phenotype.

```sh
java -jar omicsmatic.jar plink-tools --task qc --engine native \
  --bfile input/panel --samples input/samples.tsv --out qc-new \
  --chromosome-scope autosomes --genome-build unspecified --unresolved-alleles exclude \
  --qc-order samples-then-variants --maximum-sample-missing 0.10 \
  --maximum-chromosome-sample-missing 0.50 --maximum-variant-missing 0.05 \
  --minimum-maf 0.01 --minimum-mac 0 --frequency-population founders \
  --hwe-mode exact --hwe-p 1e-6 --hwe-population all --hwe-founders founders \
  --hwe-unreportable exclude --final-check fail --no-config
```

The thresholds illustrate [P238](https://doi.org/10.1016/j.ajhg.2024.06.001). The study specifies the overall and chromosome-specific limits but leaves the full filtering order unspecified. Here samples go first, founders supply frequencies and exact HWE, and the included autosomal panel defines both sample checks. These are explicit analysis choices. Confirm the assembly, typed panel and populations for your data.

Native Java requires no PLINK runtime. To run the original engines, choose `plink1` or `plink2`, supply a verified `--home` and omit the native comparison, upper MAF and chromosome-specific options. PLINK 2 requires explicit `--hwe-k` and `--hwe-keep-fewhet` when HWE is enabled. See the [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/filter) and [PLINK 2](https://www.cog-genomics.org/plink/2.0/filter) filtering manuals. Java mode rejects external runtime, thread and memory options. See `plink-tools --task qc --help` for input and report limits.

## Choose which side of a cutoff to keep

The native QC command accepts independent comparisons. Apply them to the existing threshold options in the example above. Both the decision pass and the final check use these settings. All six new options require `--engine native`. A PLINK executable still applies its own rules.

| Threshold | Optional comparison | Default | Strict |
| --- | --- | --- | --- |
| `--minimum-maf` | `--maf-comparison` | `ge` (≥) | `gt` (>) |
| `--maximum-maf` (optional, 0 to 0.5) | `--maximum-maf-comparison` | `le` (≤) | `lt` (<) |
| `--hwe-p` with `exact` or `midp` | `--hwe-comparison` | `ge` (≥) | `gt` (>) |
| `--maximum-sample-missing` | `--sample-missing-comparison` | `le` (≤) | `lt` (<) |
| `--maximum-variant-missing` | `--variant-missing-comparison` | `le` (≤) | `lt` (<) |

For example, a minor allele observed twice among 200 called alleles has frequency 0.01. An inclusive 1% minimum retains the marker. A strict 1% minimum and a strict 1% maximum each exclude it. Specify a nonzero MAC or a strict zero minimum to exclude monomorphic markers. Any upper bound or strict lower bound requires observed alleles. MAC and chromosome-specific missingness stay inclusive.

These are **option replacements** for separate analyses. Supply the remaining inputs, populations and order explicitly. Each row covers only the indicated filters.

| Panel | Options to use |
| --- | --- |
| [P243 ancestry screen](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267522/) | `--minimum-maf 0.01 --maf-comparison ge --hwe-mode midp --hwe-p 1e-10 --hwe-comparison ge` |
| [P243 association screen](https://pmc.ncbi.nlm.nih.gov/articles/PMC11267522/) | `--minimum-maf 0.01 --maf-comparison gt --hwe-mode midp --hwe-p 1e-4 --hwe-comparison gt` |
| [P176 exome, common](https://doi.org/10.1016/j.ajhg.2025.12.002) | `--minimum-maf 0.01 --maf-comparison ge --maximum-sample-missing 0.1 --maximum-variant-missing 0.05` |
| [P176 exome, rare](https://doi.org/10.1016/j.ajhg.2025.12.002) | `--minimum-maf 0 --maximum-maf 0.01 --maximum-maf-comparison lt --maximum-sample-missing 0.1 --maximum-variant-missing 0.05` |
| [R039 SPARK](https://pmc.ncbi.nlm.nih.gov/articles/PMC12571882/#Sec22) | `--minimum-maf 0.01 --maf-comparison gt --maximum-variant-missing 0.05 --variant-missing-comparison lt --hwe-p 1e-6 --hwe-comparison gt` |

P243 does not identify the HWE testing population. P176 describes a 1e−6 HWE threshold for common exome SNVs and separate genome-wide QC. R039 gives a strict call-rate requirement above 95%. Choose the HWE method and population where unspecified. The studies do not establish the exact command lines or imply that every analysis used a BED file. Do not apply an imputation-quality threshold to hard-call counts.

### What happens at equality

* With an explicit count-based comparison, Java compares the integer count against the decimal cutoff times its denominator. An upper MAF also enables decimal comparison of the lower MAF. Use bounded decimal notation, including scientific notation, with at most 128 characters and scale between −400 and 400. Leaving these options out preserves the earlier floating-point comparisons.
* With an explicit HWE comparison and k = 0, a near tie in log probability (absolute difference at most 1e−10, or 1 for subnormal thresholds) triggers integer enumeration. Each heterozygote count h contributes C(n,h) × 2^h × C(n−h,(r−h)/2) possible allocations of r minor copies. Exact P counts weights at most as large as the observed weight. Mid-P halves all tied weights. The comparison uses the requested decimal cutoff. The trigger never rounds a near miss into a tie. A displayed floating-point P may differ slightly from this exact decision.
* **If a close HWE comparison exceeds 4,096 minor copies**, the run stops with exit 2 and names the marker. Check its counts and compare independently before repeating. With positive k, comparisons use the scaled log threshold in double precision. An enabled keep-fewhet exemption and the explicit zero-call policy take precedence.
* Inspect `session.yaml` for effective operators and arithmetic. `MAF_OR_MAC` includes upper and lower MAF failures. If no marker survives, check the exclusion reasons and counts in `variant-decisions.tsv`. Never use genotype files from a failed run.

[Boundary checks](plink-native-qc/BOUNDARIES.json) include synthetic controls, study references and regression comparisons. Both packages agreed with independent counts for all 5,151 genotype count tables with 100 called individuals. Three further markers had 4, 5 or 6 missing calls out of 100. Only the 4% marker passed the strict 5% rule. Across all 5,154 markers, 3,076 passed, 2 failed missingness, 8 failed MAF and 2,068 failed HWE. The grid uses all samples for exact HWE as an explicit test choice.

On a separate panel of 101 synthetic individuals, loss of one sample put three previously retained markers at the MAF cutoff, the mid-P cutoff or both. The fixture uses a mid-P cutoff of 0.5 to make equality easy to check. To rerun the independent check, use a new report path in a writable directory. Only Python 3 and Java are needed.

```sh
python tools/literature/plink_native_qc/boundaries.py --java java --jar "$JAR" --report boundaries-new.json
```

## Reading the results

1. Check initial sample exclusions, nonautosomal markers and unresolved alleles in `sample-decisions.tsv` and `variant-decisions.tsv`.
2. Choose `samples-then-variants` or `variants-then-samples`. Sample checks use all selected markers and optionally each represented chromosome. Equality passes by default. One failing chromosome excludes a sample even if overall missingness passes. Review decision and final counts in `chromosome-missingness.tsv`.
3. Variant filters apply missingness, then minor allele frequency and count, then optional HWE. Frequencies use called diploid alleles. An inclusive zero disables the corresponding minimum. Founders have both FAM parent IDs zero. Select `--hwe-population controls` for a control-only test. Reference subsets affect marker tests. Cases and nonfounders may still be exported.
4. Choose `exact`, `midp` or `off`. Mid-P halves the tied probability mass. Java defaults to `--hwe-k 0 --hwe-keep-fewhet no` for enabled tests. The threshold is p × 10^(−n k), with n called individuals in the HWE subset. The optional keep-fewhet setting limits HWE rejection to excess heterozygosity. Review counts and natural log probabilities in `hwe-native.tsv`. Use log P for underflow. A zero-call P of 1 is a placeholder for an unreportable test. A monomorphic marker cannot establish equilibrium.
5. Every retained sample and marker is checked again. `--final-check warn` records violations and permits export. No automatic iteration occurs. The exporter verifies retained calls against the source and restores original IDs, parental fields, sex and phenotype. Java retains allele order. Protect all reports containing identifiers.

**Skipped (exit 3).** Supply the complete fileset and sample file. If an original engine is unavailable, install the locked version where allowed or skip the analysis. No automatic substitution occurs.

**Failed (exit 2).** Correct the named input, policy, resource limit or population. Check affected IDs before repeating in a new directory. Do not use partial results.

## Paper coverage and validation

The 250-paper catalog contains 104 PLINK and PLINK 2 mentions in 82 distinct papers, including other operations. Additional study choices inform the filters above.

| Study | Documented distinction |
| --- | --- |
| [P019](https://doi.org/10.1038/s41586-026-10836-6) | Marker call rate 95% before sample call rate 98%. Preserve the order. |
| [P097](https://doi.org/10.1038/s41588-025-02413-w) | The PLINK 2 screen included MAC 10, MAF 0.05 and HWE 1e−15, with stricter filtering later. Keep those stages separate. |
| [P176](https://doi.org/10.1016/j.ajhg.2025.12.002) | Sample and marker missingness limits 0.10 and 0.05 with MAF 0.01 and HWE 1e−6. |
| [P191](https://doi.org/10.1016/j.ajhg.2026.05.014) | MAF 0.05 and HWE 1e−11 alongside sample and marker missingness. |
| [P192](https://doi.org/10.1016/j.ajhg.2024.10.001) | KOBS used a marker missingness cutoff of 0.02 and HWE 1e−6 among other exclusions. |
| [P243](https://doi.org/10.1016/j.ajhg.2024.05.017) | Mid-P thresholds differed by stage. Use gt for both the later HWE and MAF screens. |
| [R045](https://doi.org/10.1038/s41586-025-09083-y) | A 5% sample missingness cutoff was part of a larger QC procedure. |

[Comparison results](plink-native-qc/RESULTS.json) include source identifiers and method paragraph hashes. The comparisons use synthetic calls. No participant cohort, imputed dosage, sex chromosome, population structure or downstream association analysis was reproduced here.

To repeat on Windows x86_64, set `JAR` to the built executable and `PRIVATE_HOME` to a new private location. Use the installer only when permitted.

```sh
python tools/literature/install_plink.py --home "$PRIVATE_HOME" --allow-download --allow-install
python tools/literature/plink_native_qc/compare.py --java java --jar "$JAR" --home "$PRIVATE_HOME" --report comparison-new.json
python tools/literature/plink_native_qc/hwe_policies.py --java java --jar "$JAR" --home "$PRIVATE_HOME" --report hwe-new.json
python tools/literature/plink_native_qc/stress.py java "$JAR" new-synthetic-run
```

The verifier checks both pinned executables, independent integer genotype counts, conditional HWE probabilities, retained IDs and every retained hard call. A separate two-chromosome panel checks missing counts from chromosome-specific runs. Other numerical boundaries and filtering configurations can differ between versions.

In the order comparison all three engines kept 124 of 128 samples with samples first and 125 with variants first. The independent chromosome check retained 9 of 12 people and verified 42 decision and final rows. The HWE policy comparison varied the number called from 32 to 128 across 164 markers with the same allele frequency. PLINK 2, Java and the integer reference agreed on all three masks. At p = 0.001, exact HWE retained 59 markers with k = 0 and 67 with k = 0.01. Mid-P with k = 0.01 and keep-fewhet retained 116. These counts describe the test panel only.

The optional stress test creates a new synthetic fileset under the last argument. It uses a 192 MiB Java heap and checks 8,194,000 retained hard calls across 20 chromosomes. It tests equality at both missingness boundaries, combined failure reasons and a probability below the representable range of a double. The independent integer calculation agrees with the reported natural log P to within 1e−9. Delete the synthetic run directory after reviewing the results.
