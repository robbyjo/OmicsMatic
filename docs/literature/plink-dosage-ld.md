# Unphased dosage LD and clumping in Java

Use a diploid, biallelic **founder-only** panel on autosomes 1–22. Match the study population and genome build, retain unique IDs and check allele labels. Java uses every sample and rejects Oxford sample files with parent columns. For a pedigree, phased clumping or PGEN input, use the [PLINK 2 adapter](plink-dosage.md) with a verified runtime.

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

## Clumping rules

Supply one association per panel ID of interest, with a matching A1 allele and P in [0,1]. Provide `--ld-mode unphased` explicitly. Standard defaults are `--clump-p1 0.0001 --clump-p2 0.01 --clump-r2 0.5 --clump-kb 250`. Java preserves decimal P values and uses inclusive p1 and p2 comparisons. Differences are possible at floating-point rounding boundaries in the upstream log-P calculation.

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
```
