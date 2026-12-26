# Gene-level CNV meta-analysis

[Chen et al., Nature Genetics (P114)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649597/) combined gene-level copy number associations in East Asian and European cohorts. The [study archive](https://doi.org/10.5281/zenodo.20802211) runs METAL with sample-size weights. These commands run in Java. For other METAL models see [the general command](metal-native.md).

**Check the inputs before interpreting a result.** The same gene can have both a deletion and a duplication test. Keep the two rows distinct. Match genome builds, event definitions and phenotype directions across independent cohorts. Provide explicit sample counts. Carrier counts and inverse variances do not supply these weights.

## Pool two cohorts

```sh
java -jar omicsmatic.jar metal-native --cnv p114 --eas east.tsv --eur europe.tsv --out pooled
```

Use tab-separated text or gzip files with a .gz suffix. Use a new directory for each run. This example uses artificial identifiers and measurements.

`east.tsv`

```text
GENE	CNV_type	BETA	SE	P	N
ENSG00000000001	del	0.8	0.1	0.05	100
ENSG00000000001	dup	-0.4	0.12	0.02	100
ENSG00000000002	del	1	0.3	0.00002	120
```

`europe.tsv`

```text
GENE	CNV_type	BETA	SE	P	N
ENSG00000000003	dup	0.9	0.2	0.01	100
ENSG00000000001	del	-0.02	0.6	0.05	100
ENSG00000000001	dup	-0.6	0.3	0.003	400
```

Use an unversioned human Ensembl gene ID (ENSG and eleven digits) and either `del` or `dup`. Each pair must be unique within a cohort. Give a finite beta, positive SE, two-sided P in (0,1] and a positive integer N per test. A zero beta with P below one has no direction and fails validation.

For cohort i, the command obtains Zᵢ from the upper normal quantile at Pᵢ/2 and the sign of BETA. It pools the signed scores as Σ(√Nᵢ Zᵢ) / √ΣNᵢ. The published P can come from a test that differs from a Wald test, so the program checks SE and uses the supplied P. It computes Cochran’s Q on Zᵢ/√Nᵢ with weight Nᵢ. See the [METAL heterogeneity convention](metal-native.md) for very small Q.

Inspect `genes.tsv`. The first two directions are EAS then EUR. A question mark marks an absent cohort. The example retains four tests. The two deletion effects for the first gene cancel. Single-cohort rows retain their own P and have zero heterogeneity degrees of freedom. Use `log10P` when P underflows to `NA`. The flag `below_cutoff` uses the strict P114 comparison P < 3.17 × 10⁻⁵. Other studies need their own calibration.

## Audit the public summary files

Download the [two Zenodo exports](https://doi.org/10.5281/zenodo.19057959) and keep the original headers.

```sh
java -jar omicsmatic.jar metal-native --cnv audit --eas gene_assoc_EAS_final.txt --meta gene_assoc_META.txt --out review
```

The command checks identifiers, event types, coordinates, chromosome and symbol before writing `audit.tsv`. All EAS tests must be present in the combined table. It computes EAS_Z from EAS_BETA and EAS_P and preserves the reported combined P and Z. `META_ONLY` means the EAS input lacks the record. No European estimate is inferred.

| Source | Deletion tests | Duplication tests | Both types for one gene | Distinct genes |
|---|---:|---:|---:|---:|
| East Asian export | 1,121 | 1,062 | 253 | 1,930 |
| Combined export | 1,506 | 1,907 | 556 | 2,857 |

**Study check.** All 155 tests below the published threshold matched Supplementary Table 15 by gene, event, P and Z. These include 102 deletion and 53 duplication tests. Multiple genes can be in the same locus. Do not interpret 155 as a count of independent associations.

## Check the permutation threshold

```sh
java -jar omicsmatic.jar metal-native --cnv permutations --permutations null.tsv --out thresholds
```

Supply tab-separated columns `PERM GENE CNV_type P`. Use one row for each test in every permutation, with consecutive permutation IDs from 1. Verify that the labels were permuted jointly for the intended family of tests. The command requires the same panel in every permutation, at least two permutations and 20 total rows. Maximum sizes are 100,000 permutations, 200,000 tests per panel and 10 million rows.

Review `minima.tsv` and both rows of `thresholds.tsv`. The tests column counts tests per permutation. Both comparisons use linear interpolation between adjacent ordered values at zero-based position 0.05 × (n − 1).

* **MIN_PER_PERMUTATION** follows the paper's description. Take the minimum P from each permutation and then the fifth percentile of those minima. This compares the most extreme test in each null replicate.
* **POOLED_LOWEST_FIVE_PERCENT** checks the archived `04_permute_threshold.py` calculation. Sort all P values, take the first floor(n/20), then calculate their fifth percentile. It ignores replicate boundaries. Do not use it as a family-wise threshold.

**Unresolved study discrepancy.** The archive's note names `04_permute_threshold_v2.py`, which is absent from that archive. The original permutation results are unavailable. Neither control establishes which implementation produced the reported threshold.

## Repeat the numerical checks

Use the [verifier](../../tools/literature/metal_native/check_cnv.py), Python 3.11+, the two Zenodo files and the [published workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13649597.1/41588_2026_2732_MOESM4_ESM.xlsx). The verifier checks source digests before using them.

```sh
python tools/literature/metal_native/check_cnv.py --jar omicsmatic.jar --eas gene_assoc_EAS_final.txt --meta gene_assoc_META.txt --workbook 41588_2026_2732_MOESM4_ESM.xlsx --out comparison
```

Read the [comparison record](metal-cnv/P114.json) and inspect the following outputs.

* `excluded.tsv` records 24 of 236 Table 14 rows. Three have invalid ID lengths and 21 lack an exact match in the two exported tables. No identifier was repaired.
* `comparison-34257.tsv` uses the EAS export and Table 14 EUR input with 44,161 and 34,257 participants from Table 1. Of 212 rows, 167 Z scores were within 0.0005 of the published value. Nine differed by more than 0.1. The largest difference was 0.588. All 212 cutoff decisions agreed.
* `comparison-34256.tsv` changes the EUR weight to the value in the permutation input script. All 212 decisions still agreed. The one-person difference cannot account for the larger discrepancies.
* `comparison-st14.tsv` uses both cohorts as printed in Table 14. One EAS beta was printed as zero despite P below one. That row stays unscored. All 211 comparable cutoff decisions agreed, yet the largest absolute Z difference was 2.287. The EAS export and Table 14 can report different values for the same key. Check both inputs before interpreting a discrepancy.

The original full EUR file, primary per-test weights, historical METAL 2011 executable and permutation statistics were unavailable for this comparison. Independent numerical tests also cover 128 synthetic gene–event associations and 100 complete synthetic permutations.

**Warnings and recovery.** Inspect `analysis-status.json` and `WARNINGS.md`. **SKIP3** means restore a missing input or provide read access if permitted. Otherwise skip this analysis. **FAIL2** means correct the reported issue, including header order, duplicate keys, mismatched annotations, invalid probabilities or an incomplete permutation panel. Use a new output directory for each retry. Do not fill missing associations with zero.
