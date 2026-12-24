# Sex-aware LD pruning on autosomes and X

Use the native Java profile for the pruning step in [R051, AJHG 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256796/). The pruning step selects variants for analyses of sex differences. It uses [PLINK 1.9 pairwise pruning](https://www.cog-genomics.org/plink/1.9/ld#indep) with windows of 50 selected markers, a step of 5 and an r² cutoff of 0.1. No PLINK installation is needed to run Java.

**Start with a prefiltered, authorized panel.** Before using any IDs, confirm ancestry, exclusions, relatedness, consent, withdrawals, assembly and the recorded FAM sex codes. The article describes removing the MHC and applying filters for missingness above 1%, MAF below 1% and Hardy–Weinberg P below 10⁻⁷. Check the original cohort definitions, sex-specific filter logic and MHC coordinates before preparing the panel. This command does none of that filtering. Do not treat the example assembly or grouping of PARs as a recovered author command.

```sh
java -jar omicsmatic-0.4.1.jar plink-tools --task prune --engine native \
  --chromosome-scope r051 --genome-build GRCh37 --bfile prepared --out by-end
```

Supply a variant-major BED, BIM and FAM prefix. Optional `--keep` takes one FID and IID pair per line and `--extract` takes one variant ID per line, both without headers. Use unique IDs, contiguous chromosome blocks and positive, nondecreasing positions within each block. Use one-based GRCh37 or GRCh38 coordinates. The code does no liftover. Keep each chromosome intact when partitioning large inputs. Reducing the selected panel or splitting a chromosome can change pruning.

## Who contributes to each comparison

Only founders with both parent IDs equal to zero contribute. This profile excludes sex code 0 throughout and reports how many were removed. It does not infer sex. The following boundaries use the inclusive [PLINK split-X convention](https://www.cog-genomics.org/plink/1.9/data#split_x).

| Region | GRCh37 | GRCh38 | FAM sex codes |
| --- | --- | --- | --- |
| AUTOSOME | Chromosomes 1–22 | Chromosomes 1–22 | 1 and 2 |
| PAR1 | 1–2,699,520 | 1–2,781,479 | 1 and 2 |
| X_NONPAR | 2,699,521–154,931,043 | 2,781,480–155,701,382 | 2 only |
| PAR2 | 154,931,044–155,270,560 | 155,701,383–156,040,895 | 1 and 2 |

X may be coded X or 23. A previously split panel may use XY or 25 for both PARs. The program rejects XY outside the PARs and mixtures of split and unsplit PAR calls. Y, mitochondrial and unplaced rows are omitted with a warning. Each selected region needs at least two eligible founders. A single recorded sex in the pooled panel triggers a warning. These minima allow a calculation and do not establish sufficient precision.

**Check both PAR choices when the distinction matters.** The article leaves their grouping unspecified. `r051` separates the two ends to prevent a count window from spanning opposite ends of X. Repeat with `--chromosome-scope r051-joined-par` and a fresh output directory to emulate a single XY block. Neither mode compares PAR with non-PAR X. Omitting the scope retains the separate [autosomal PLINK 2 implementation](plink-native-pruning.md) and its original options.

## Before using the output

Read `WARNINGS.md`, `analysis-status.json` and `manifest.yaml`. Missing requested input gives **SKIP3**. Restore the files and retry in a new directory. For **FAIL2** correct the reported option, coding, selection or input error and rerun. Do not reuse partial results. Check founder counts, assembly and the applied PAR policy even on success.

* `prune.in` and `prune.out` list retained and removed IDs in selected BIM order. Genotypes are unchanged. Extract retained IDs separately.
* `decisions.tsv` reports chromosome, position, region, eligible founders, observed calls, MAF and disposition. For LD removals it includes the conflicting marker, pairwise call count and r². The conflicting marker can itself be removed later.
* Within a block, windows advance on selected markers including those subsequently removed. The forward search compares unphased diploid counts on shared observed calls. Conflicts above the threshold, allowing PLINK's floating-point tolerance, remove the lower-MAF marker. Each MAF uses that marker's own observed calls. Ties favor the earlier marker.
* Review `KEEP_ISOLATED` separately. A singleton block has no comparison, even for missing calls. In larger blocks constant and unobserved markers are removed. Undefined comparisons provide no evidence of independence. Windowed pruning cannot establish independence across the genome.

## What was checked

[Aggregate results and source checksums](plink-x-pruning/RESULTS.json) cover two Java packages. Each matched all 28 ordered lists across 14 synthetic cases and 50 direct PLINK 1.9 runs. The verifier constructed the eligible sample sets separately and ran PLINK on autosomes, female X and diploid XY panels. It also checked 3,876 marker decisions and recomputed pairwise statistics for 1,541 LD removals per package. Controls cover both assemblies, missing calls, the exact cutoff, MAF ties, filtering, overlapping windows and the PAR split. Combining the PARs changed one retained marker in each small unfiltered panel. This is a synthetic sensitivity check.

**The released files do not establish a study replication.** The [paper](https://doi.org/10.1016/j.ajhg.2025.04.004) reports 152,091 autosomal and 4,380 X variants. The [released list](https://github.com/yufugen/DC_GWAS/blob/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/sex_bias_analysis/data/full_chr_qc_ld_table_noMHC.txt) contains 155,845 distinct IDs, 626 fewer than the combined count. All 151,418 IDs in the [autosomal mapping](https://github.com/yufugen/DC_GWAS/blob/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/sex_bias_analysis/data/chr1-22_noMHC_variant_rsid_pos_info_LDgroup.txt) appear in the list. The remaining 4,427 IDs lack chromosome labels. Do not assign them all to X.

The [preparation script](https://github.com/yufugen/DC_GWAS/blob/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/sex_bias_analysis/01_prep_gwas_input_STAN.R) includes further frequency and duplicate handling. The [sampling code](https://github.com/yufugen/DC_GWAS/blob/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/sex_bias_analysis/02_STAN_sex_bias_autosome_sample.R) takes up to six from each group. Seven of 1,693 released groups have fewer than six entries. This allows at most 10,137 selections before trait-specific matching, 21 below the reported 10,158. These files describe different stages. The differences cannot be attributed to pruning. No individual UK Biobank data were used and no downstream models were fitted.

## Repeat the checks

Use Python 3.11 or later. For the synthetic comparison supply the Windows x64 PLINK 1.9 executable recorded in the [runtime lock](../../tools/literature/plink-runtime-lock.json) and a Java 17+ executable. The [upstream pruning source](https://github.com/chrchang/plink-ng/blob/dbd3497a95bd5502baf2899bec88e0516df3c072/1.9/plink_ld.c) informed the implementation. The executable checksum identifies the actual comparison build. For the independent paper audit restore the three inputs named under `paper.sources` in the results from their recorded URLs with their original bytes.

```sh
python tools/literature/plink_x_pruning/verify.py --java java --jar build/cli/omicsmatic-0.4.1.jar --plink PLINK_HOME/plink1/plink.exe --out comparison
python tools/literature/plink_x_pruning/source.py --source public-files --out inventory.json
```

Use fresh destinations. If an input or runtime is unavailable, skip that check and restore the exact dependency before trying again. The inventory audit warns on the known differences even when parsing succeeds.
