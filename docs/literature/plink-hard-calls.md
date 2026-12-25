# Convert BGEN or VCF dosages to PLINK BED in Java

**Check the allele order before you run.** For BGEN, read the panel's provenance and supply `ref-first` or `ref-last`. The wrong setting can reverse the homozygous calls and swap the BIM alleles while leaving a readable fileset. Confirm known marker alleles and sample identities before using the panel. **Keep genotypes, IDs, rosters and reports private.**

[Study R003](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387196/) used PLINK 2 to convert BGEN reference genotypes for [GCTA-COJO](gcta-cojo.md). This command covers the autosomal conversion. It does not reconstruct the authors' 50,000-person reference, choose participants, apply the GWAS summary filters or process chromosome X.

## Select one source

The first example assumes the first allele is reference. Use a new destination each time. No PLINK installation is needed for the Java conversion.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar plink-tools --task make-bed --bgen reference.bgen --sample reference.sample --ref-mode ref-first --genome-build GRCh37 --out imported
java -jar build/cli/omicsmatic-0.4.1.jar plink-tools --task make-bed --vcf cohort.vcf.gz --dosage DS --hard-call-threshold 0.1 --genome-build GRCh38 --out from-ds
```

* **BGEN** uses layout 2 diploid biallelic probabilities and the rsID field. With embedded sample names, omit `--sample` to use each full name as the IID. For Oxford input, supply `ID_1 ID_2` and type codes `0 0` as the first two columns. Their order must agree with embedded names when present. Only the two ID columns are carried into FAM. Avoid inferring the allele order from the filename. PLINK 2 [export conventions](https://www.cog-genomics.org/plink/2.0/data#export) matter when exchanging panels.
* **VCF** requires a declared DS or GP field and the selected key in each autosomal row. Choose `--dosage GP` to use normalized genotype probabilities even if DS is present. A missing value may fall back to a called diploid GT. An explicit zero-mass GP triple is missing. A present dosage takes precedence over GT, even if it produces a missing hard call. Without `--dosage`, the existing [GT import](plink-make-bed.md) applies. Pre-filter VCF sites and genotypes separately. Dosage import ignores FILTER, DP and GQ and rejects the GT filter options.
* **Both** require a declared GRCh37 or GRCh38 assembly, at least two input samples with unique IIDs, unique marker names, sorted autosomes 1–22 and distinct uppercase A/C/G/T/N allele sequences. Other contigs are skipped with a warning. Symbolic alleles, duplicate marker IDs and out-of-order coordinates fail the import. The build is a declaration, with checks for conflicting VCF metadata. There is no liftover.
* **Optional selection** uses `--keep IIDS.txt` with one distinct IID per line and no header. Source sample order is preserved. Single names map to FID 0 unless `--sample-id double-id` is requested. Omit that option with an Oxford file. Use `--duplicate-positions exclude-all` to drop every member of a repeated position. The default keeps them.

## Review the conversion

Following [PLINK 2 hard calls](https://www.cog-genomics.org/plink/2.0/input#hard_call_threshold), the importer rounds ALT dosage to units of 1/16,384. It calls the nearest integer when the distance is within the threshold, otherwise the call is missing. The default 0.1 admits a distance of 1,638 units and rejects 1,639. The threshold can be zero and must be below 0.5. Exact half-integers are always missing. A GP distribution split equally between the two homozygotes can yield a heterozygous call because its expectation is one. Keep the original file for [dosage-aware analyses](plink-dosage-native.md).

**Read `WARNINGS.md` and `analysis-status.json` first.** Exit 3 means an input is unavailable. Restore it and retry. Exit 2 indicates invalid inputs or a failed conversion. Fix the reported error and rerun in a new directory. Never send a failed or skipped output to COJO.

* `panel.bed`, `panel.bim`, `panel.fam` use variant-major calls, A1 ALT and A2 REF. Parents and sex are 0, phenotype is -9. Rejoin required metadata yourself and check the QC and PCA rosters. Pass `--bfile imported/panel` downstream only after checking allele matches, ancestry, relatedness, build, frequencies and missingness.
* In `sites.tsv.gz`, line means the one-based autosomal record number for dosage input. Chromosomes are normalized and FILTER is recorded as a dot. Check retained markers, missing and ALT counts, including any all-missing markers. Warning totals for selected samples precede repeated-position removal. Reader-level dosage and GT fallback totals describe the entire input sample roster. BED discards probabilities, phase and uncertainty.

## Reproduce the checks

Use Python 3.11 or later with openpyxl 3.1.5 for the existing COJO fixture, Java 17+ and the Windows PLINK 2 executable pinned in [the runtime lock](../../tools/literature/plink-runtime-lock.json). The verifier checks its SHA-256 before execution. It generates synthetic panels locally. Set the executable paths for your installation.

```sh
python -B tools/literature/plink_dosage/check_hard_calls.py --java /path/to/java --jar build/cli/omicsmatic-0.4.1.jar --plink /path/to/plink2.exe --out new-checks
```

[Recorded checks](plink-hard-calls/RESULTS.json) compare all BED bytes, the six BIM fields and both FAM IDs across 20 cases and 296,533 genotype cells per build. The larger sweep covers every diploid dosage unit in VCF and checks 8-bit and 16-bit BGEN exports. The small controls cover both reference orders, GT fallback, GP selection, missing data, sample selection and threshold boundaries. The synthetic COJO round trip also preserves all five Java output tables. This compares conversion with PLINK 2 and downstream continuity with Java COJO. It includes no new GCTA execution or study-level association results.
