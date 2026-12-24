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

Native Java requires no PLINK runtime. To run the original engines, choose `plink1` or `plink2`, supply a verified `--home` and omit the chromosome-specific option. PLINK 2 requires explicit `--hwe-k` and `--hwe-keep-fewhet` when HWE is enabled. See the [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/filter) and [PLINK 2](https://www.cog-genomics.org/plink/2.0/filter) filtering manuals. Java mode rejects external runtime, thread and memory options. See `plink-tools --task qc --help` for input and report limits.

## Reading the results

1. Check initial sample exclusions, nonautosomal markers and unresolved alleles in `sample-decisions.tsv` and `variant-decisions.tsv`.
2. Choose `samples-then-variants` or `variants-then-samples`. Sample checks use all selected markers and optionally each represented chromosome. Equality passes. One failing chromosome excludes a sample even if overall missingness passes. Review decision and final counts in `chromosome-missingness.tsv`.
3. Variant filters apply missingness, then minor allele frequency and count, then optional HWE. Frequencies use called diploid alleles. Zero disables the corresponding minimum. Founders have both FAM parent IDs zero. Select `--hwe-population controls` for a control-only test. Reference subsets affect marker tests. Cases and nonfounders may still be exported.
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
| [P243](https://doi.org/10.1016/j.ajhg.2024.05.017) | Mid-P thresholds differed by stage. The later strict inequalities for HWE and MAF require checking exact boundary cases separately. |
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
