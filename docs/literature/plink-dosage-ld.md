# Dosage LD and clumping in Java

Use a diploid, biallelic **founder-only** panel on autosomes 1–22. Match the study population and genome build, retain unique IDs and check allele labels. Java uses every sample and rejects Oxford sample files with parent columns. For a pedigree, observed phase or PGEN input, use the [PLINK 2 adapter](plink-dosage.md) with a verified runtime.

## Choose the LD statistic

* `--ld-mode unphased` measures correlation of dosage vectors. This is the default for a square matrix. For clumping always choose the mode explicitly.
* `--ld-mode haplotype` estimates haplotype frequencies from unphased dosages by maximum likelihood. This is the statistic used by [PLINK 2 clumping by default](https://www.cog-genomics.org/plink/2.0/postproc#clump). It can select different signals even with the same panel and cutoff. In four samples with ALT dosages (0, 0, 2, 2) and (0, 1, 1, 2), dosage r² is 0.5 and haplotype r² is 0.25. A cutoff of 0.375 groups this pair only in dosage mode.
* **Observed phase requires the original engine.** Native estimation rejects phased GT, FORMAT/HDS, AP1 or AP2 and phased BGEN blocks. Preserve the original phase in an appropriate panel, such as a verified phased PGEN, and select `--engine plink2 --home SEALED_HOME`. If the runtime is unavailable, restore it or skip the analysis. Do not discard phase to force a run.

## Run a small example

Save the following tab-separated files as `example.vcf` and `association.tsv`. The fourth variant is constant. The third sits exactly 1,000 bases from the first.

```text
##fileformat=VCFv4.2
##FORMAT=<ID=DS,Number=1,Type=Float,Description="ALT dosage">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	a	b	c	d	e	f
1	100	x	A	G	.	PASS	.	DS	0	0.5	1.5	2	2	.
1	1099	y	A	G	.	PASS	.	DS	0	0.5	1.5	2	2	.
1	1100	z	A	G	.	PASS	.	DS	0	0.5	1.5	2	2	.
1	1200	fixed	A	G	.	PASS	.	DS	0	0	0	0	0	0
```

```text
ID	A1	P
z	G	1e-6
y	A	0.01
x	G	1e-9
```

```sh
java -jar omicsmatic.jar plink-tools --task dosage --operation ld --engine native --vcf example.vcf --dosage DS --stat r --allele-order ref --out matrix
java -jar omicsmatic.jar plink-tools --task dosage --operation clump --engine native --vcf example.vcf --dosage DS --association association.tsv --ld-mode unphased --clump-kb 1 --out signals
```

Expect a 4 by 4 matrix with seven undefined cells. The two leads are x and z. Variant y joins x with five overlapping calls and r² of 1. It appears in SP2 at the default reporting cutoff. Each invocation requires a fresh output path.

**Check the status before using any result.** Read `analysis-status.json` and `WARNINGS.md` when present. Exit 3 means a missing prerequisite. Restore the named input or configure the original runtime if requested. Exit 2 means failure. Correct options, sample metadata, panel IDs or allele mismatches and retry in a new directory. Neither path publishes partial analyses. Exit 0 can still mean zero candidates, zero leads or undefined LD. Review exclusions and missingness before interpreting the result.

## Panel and matrix conventions

* Replace the panel flags with `--vcf FILE --dosage GP` or `--bgen FILE --ref-mode ref-first|ref-last [--sample FILE]` as appropriate. The [native dosage reader](plink-dosage-native.md) uses the requested FORMAT field with called GT fallback for missing values. It quantizes ALT dosage to steps of 1/16384. Use unphased BGEN with the correct reference order. Omit runtime flags, including `--home`, on the Java route.
* The default statistic is signed Pearson r with reference alleles. `--stat r2` squares the correlation. Both use only founders called at both sites. Fewer than two overlapping calls or zero variance on either side gives NaN, even on the diagonal. `--allele-order major` selects each site's major allele using all calls at that site, keeping REF for ties. Check this choice before harmonizing signs.
* Read `panel.unphased.vcor1.bin` for r or `panel.unphased.vcor2.bin` for r² as a square, row-major array of little-endian doubles. The appended `.vars` file and `markers.tsv` define both axes in panel order. `panel.acount` gives ALT dosage sums and observed allele counts. `panel.vmiss` separates missing dosages from unavailable hard calls, which include dosages farther than 0.1 from an integer after quantization.
* Work by locus. The square output costs 8 × variants² bytes and every pair requires a sample scan. Java computes one triangle in tiles and mirrors it. It caches a prefix of the panel up to the smaller of 256 MiB and a quarter of maximum heap. Excess rows require temporary space at two bytes per sample per variant. Use a private location with sufficient storage. The temporary file closes and is deleted before the output is finalized.

## Estimate haplotype LD

Using the same files, run both commands in fresh directories.

```sh
java -jar omicsmatic.jar plink-tools --task dosage --operation ld --engine native --vcf example.vcf --dosage DS --ld-mode haplotype --stat r2 --out hap-matrix
java -jar omicsmatic.jar plink-tools --task dosage --operation clump --engine native --vcf example.vcf --dosage DS --association association.tsv --ld-mode haplotype --clump-kb 1 --out hap-signals
```

The clump example assigns y to x using five shared calls. Its r² is 1 up to floating-point rounding. The ledger retains the calculation at full precision, so an exact match can display as 1.0000000000000002.

For each jointly observed sample with dosages u and v, the possible joint ALT copies range from max(0, u + v − 2) to min(u, v). Summing the lower bounds and widths determines the known and unresolved counts. Java splits the unresolved mass by solving the cubic likelihood equation in monotone intervals and comparing the feasible solutions. See [PLINK 2's frequency calculation](https://github.com/chrchang/plink-ng/blob/cc2c95e61c509d49aaf884d2ec0956a921770745/2.0/plink2_ld.cc#L5534-L5657).

* Use `panel.phased.vcor1.bin` for signed r or `panel.phased.vcor2.bin` for r². Here “phased” names the statistic. The Java input is unphased. No overlap or a monomorphic allele margin gives NaN. A constant vector of heterozygotes has two alleles and may yield a defined estimate. Check sample counts, especially for sparse pairs.
* **Check `phase-ties.tsv` before interpreting signs.** For symmetric counts, opposite signs can maximize the same likelihood, even on the diagonal for all heterozygotes. Java uses the lower root and reports each affected pair once. PLINK can select the other sign. Use r² for grouping or resolve phase independently before using signed LD.
* **Check missingness.** In a six-sample synthetic control, the pinned PLINK 2 b.1.2 reported reference r = 0.5 for a pair alone and about 0.354 with an additional preceding fractional marker. Java uses the four jointly observed samples in both cases. Recheck critical pairs in isolation and compare shared sample counts. The [validation report](plink-dosage-native/HAPLOTYPE.json) retains both outcomes separately from the main panel checks.

## Clumping rules

Supply one association per panel ID of interest, with a matching A1 allele and P in [0,1]. Choose `--ld-mode unphased` or `--ld-mode haplotype` explicitly. Standard defaults are `--clump-p1 0.0001 --clump-p2 0.01 --clump-r2 0.5 --clump-kb 250`. Java preserves decimal P values and uses inclusive p1 and p2 comparisons. Differences are possible at floating-point rounding boundaries in the upstream log-P calculation.

1. Process unassigned leads at P ≤ p1 in ascending P order. Resolve ties by panel order.
2. Examine other unassigned associations on the same chromosome in the window. The PLINK-style distance bound is the integer base count minus one. For 250 kb the last included distance is 249,999 bp. A member must have defined r² strictly above the cutoff, with the small PLINK numerical tolerance at equality.
3. Count all assigned secondary associations in TOTAL. Only members at P ≤ p2 appear in SP2, in panel order. The remaining summary columns partition members at strict P cutoffs of 0.05, 0.01, 0.001 and 0.0001. Check `clump-members.tsv` for each assignment, distance, shared sample count, r² and SP2 inclusion. The summary is `result.clumps`. Review `candidate-audit.tsv` and `candidates.tsv` even if no lead was reported.

## Paper scope

[P107](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649558/) uses dosage LD to group significant Alzheimer’s disease associations. For each locus and stratum separately, add an INFO column to the association file and select `--profile p107`. This retains P < 2.5 × 10⁻⁸ and INFO > 0.8 **before** clumping, then uses p1 = 2.5 × 10⁻⁸, p2 = 1, r² > 0.01 and 500 kb. The profile fixes these settings. Region merging, phase, ancestry and the original participant panel still require study-specific confirmation.

[P088](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631763/) selects cis-expression and protein QTL instruments for Mendelian randomization. Its reported P < 5 × 10⁻⁸, retained r² < 0.0005 and 10 Mb windows require separate eligibility filtering and confirmation of phase, equality and radius conventions. Use the standard controls only after resolving those choices. [Paper-specific notes](plink-dosage-papers.tsv) document the differences. These synthetic checks do not reproduce either cohort.

## Recheck

See the [pinned comparison report](plink-dosage-native/LD-CHECKS.json), [PLINK LD reference](https://www.cog-genomics.org/plink/2.0/ld) and [clumping reference](https://www.cog-genomics.org/plink/2.0/postproc#clump). With the locked Windows PLINK 2 profile, Python 3.11+ and the packaged JAR, run from the project root with a fresh work directory and report path.

```sh
python -B tools/literature/plink_dosage/check_native_ld.py --java JAVA_EXE --jar JAR --home SEALED_HOME --work NEW --out NEW.json
python -B tools/literature/plink_dosage/check_haplotype.py --java JAVA_EXE --jar JAR --home SEALED_HOME --work NEW_HAP --out NEW_HAP.json
```
