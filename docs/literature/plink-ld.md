# PLINK LD for hard calls in Java

**Regional matrices.** [Compare population-specific LD](plink-ld-regions.md) with explicit regions, strict within-panel MAF filters, marker lists and allele alignment.

**Population comparisons.** [Estimate LD decay directly in Java](plink-ld-decay.md) with separate founder panels, unfiltered r² and distance bins. Review both P180 bin descriptions before selecting a width.

**P235 block lengths.** [Call or review PLINK 1.9 blocks](plink-blocks.md) and compare regional maxima. All 15 regional runs matched direct PLINK. The paper’s autosome-wide percentiles remain unresolved.

**Check dosage retention and fit status.** The [PLINK 2 workflow](plink-dosage.md) runs dosage regression, clumping and LD, with separate Java cohort screening. Review [16 study records](plink-dosage-papers.tsv) before choosing a model or reference panel.

Use `plink-tools --task ld` for unphased, pairwise-complete allele-count correlations in a human autosomal PLINK 1 BED fileset. This command runs in Java. It uses the existing [hard-call kernel](FUMA_LD_CORE.md). It supports [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/ld) square matrices and window reports, and adds explicit variant-pair requests with a decision table.

**Before using a signed matrix, match every row in `markers.tsv` to your effect allele and variant order.** The default counts BIM A1, as with PLINK's `--keep-allele-order`. Changing the counted allele at just one marker reverses the sign of its correlations. The r² values stay the same.

## Compare candidate pairs

Provide `panel.bed`, `panel.bim` and `panel.fam`. Use a tab-separated `pairs.tsv` with header `SNP_A` and `SNP_B`, followed by one pair of BIM IDs per row. These two examples exercise separate study rules.

```text
java -jar omicsmatic.jar plink-tools --task ld --bfile panel --pairs pairs.tsv --ld-window-kb 500 --ld-window-r2 0.5 --r2-rule ge --out nearby --no-config --no-log

java -jar omicsmatic.jar plink-tools --task ld --bfile panel --pairs pairs.tsv --ld-window-r2 0.8 --r2-rule gt --out overlap --no-config --no-log
```

- [P212](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) screened muscle eQTL and GWAS leads using a European UK Biobank reference before colocalization. The first example uses a distance at most 500,000 bp and r² ≥ 0.5. The LD screen alone cannot determine colocalization.
- [P092](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649587/) assessed caQTL and GWAS overlap using merged study and European 1000 Genomes data. The second example excludes equality at 0.8. Use the corresponding panel and candidate list for each analysis.

The [paper cross-reference](plink-ld-papers.tsv) identifies 13 uses in 12 studies and separates direct fits from adjacent operations. The [source review](plink-source-review/CROSSWALK.md) records missing estimator settings. The examples show how to apply reported criteria on prepared hard calls. They do not establish the authors' exact flags, historical builds, sample selections or results.

## Export a matrix or query a lead

Supply one marker ID per line in `locus.txt`. The second command assumes the example lead ID is `index`. Substitute the actual BIM ID and choose new directories.

```text
java -jar omicsmatic.jar plink-tools --task ld --bfile panel --extract locus.txt --format square --stat r --allele-order bim --encoding bin --out locus --no-config --no-log

java -jar omicsmatic.jar plink-tools --task ld --bfile panel --ld-snp index --ld-window 99999 --ld-window-kb 500 --ld-window-r2 0 --out lead --no-config --no-log
```

| Setting | Behavior |
| --- | --- |
| `--bfile` | Variant-major BED with six-column BIM and FAM. Keep markers together by chromosome, in nondecreasing bp order. Use canonical human autosomes 1 through 22. Recognized sex, mitochondrial and unplaced chromosomes are skipped with a warning. |
| `--keep`, `--extract` | Optional headerless FID and IID pairs, or one marker ID per line. Select at least two founders with both FAM parent IDs equal to zero. IDs are case sensitive. Duplicate or unknown filter keys fail. Selection preserves FAM and BIM order. |
| `--stat r2` or `--stat r` | Squared correlation by default, or signed correlation. The table cutoff always uses r². Each estimate uses founders called at both markers. |
| `--allele-order bim` or `minor` | Use BIM A1 by default. The other option counts the minor allele across all selected founders separately for each marker. A1 wins ties. |
| `--format square` | All selected markers, including the diagonal and cross-chromosome comparisons. No table filters. Time and output grow quadratically. Select a locus first. |
| `--encoding text` or `bin` | Default text output is tab separated. Binary square output uses little-endian 64-bit doubles in row-major order. Both matrices are headerless. |
| `--format table` | Default within-chromosome report. Emit each eligible pair once in BIM order. Default `--ld-window 10` requires rank difference below 10 after selection. Default `--ld-window-kb 1000` allows distance through 1,000,000 bp. |
| `--ld-snp` or `--ld-snp-list` | Restrict the first member to a lead or a list of leads, one ID per line. Order follows BIM. Eligible self-pairs and both directions can occur. |
| `--pairs` | Preserve the request order. Only supplied distance and rank limits apply. Cross-chromosome pairs receive a separate audit status. Choose one of the three lead or pair selectors. |
| `--ld-window-r2`, `--r2-rule` | Default 0.2 and `ge` for ≥. Use `gt` for >. Near the boundary the exact integer covariance and variance products are compared with the decimal threshold. Avoid filtering on rounded printouts. |

## Interpret results

- **`markers.tsv`** records the one-based matrix index, both BIM alleles, counted allele, called founders and frequency. Preserve it with the matrix.
- **`plink.ld` or `plink.ld.bin`** holds the selected statistic. Text tables use PLINK's seven column names and retain full precision. `paired-n.tsv` gives the same shape and order as the square matrix, with the number of founders contributing to each cell.
- **`pair-audit.tsv`** records the paired count, r, r² and outcome for each evaluated table pair. In explicit pair mode it also records window exclusions with unavailable statistics. Use it to distinguish filtered pairs from undefined estimates. The manifest records input hashes and selection counts.

**Warnings and recovery**

- **NaN** means too few paired calls or zero variation on the paired subset, including at a diagonal entry. Such cells stay undefined. The table omits them and the audit gives the reason. Check founder selection and call counts. Pairwise missingness can yield a matrix that is not positive semidefinite. Review that property before fine-mapping. Never substitute zero for an undefined entry.
- **SKIP3** means a required file is unavailable. Restore the named input and retry in a new directory.
- **FAIL2** means invalid input, a conflicting option or another failure. Inspect the console and `WARNINGS.md` when present. Correct the reported problem and choose a fresh directory. No partial LD report is published.
- Use the exact genotype representation required by the study. This operation excludes imputed dosage correlations, phased haplotype estimates, D′, Gabriel blocks, LD scores and sex-chromosome models. See [PLINK clumping](plink-clump/README.md) for index-variant selection.

## Reproduce the comparisons

The [saved controls](fuma-ld-core/controls.zip) contain original PLINK results. With Python 3.11 or later, pass the paths to Java 17 or later and the built JAR. The signed and panel checks also require the genetics PLINK executable. On Windows use the full executable path to avoid selecting PuTTY's unrelated program.

```text
python tools/literature/plink_ld/check_controls.py --java JAVA --jar JAR --archive docs/literature/fuma-ld-core/controls.zip --report controls.json
python tools/literature/plink_ld/check_signed.py --java JAVA --jar JAR --plink PLINK --report signed.json
python tools/literature/plink_ld/check_bridge.py --java JAVA --jar JAR --plink PLINK --archive BridgePRS-0.1.zip --report bridge.json
```

The 13 saved panels reproduced all 7,601 r² entries, including 3,327 undefined positions, and all 26 filtered rows. Signed checks on a synthetic family panel used PLINK 1.90b6.21, 1.9.0 and 1.9.2. Each compared 162 signed cells under two allele conventions, their paired counts, 14 lead rows and the two threshold examples. A negative correlation reversed sign when only one counted allele changed.

The panel check pins [BridgePRS 0.1](https://zenodo.org/records/8385984) and the [PLINK 1.9.2 Windows x64 archive](https://github.com/chrchang/plink-ng/releases/download/v1.9.2/plink_win64.zip) by SHA-256. It uses the archive's `data/1000G_sample` files and two supplied keep lists. Each panel has 1,000 founders and 19,734 autosomal markers. All defined pairs within 500 kb were compared in order at a zero r² floor. The largest difference from PLINK's rounded table output was below 5 × 10⁻⁷. On chromosome 1, the reversed extraction list still produced BIM order. Each signed 1,554 × 1,554 matrix matched the original binary output within 1.12 × 10⁻¹⁶ at finite positions.

| Example panel | Defined pairs | Undefined pairs | Undefined matrix cells |
| --- | ---: | ---: | ---: |
| AFR | 99,277 | 1,390 | 34,067 |
| EUR | 100,306 | 361 | 6,212 |

These panels test reporting and numerical behavior. The original P092, P212 and fine-mapping study cohorts were outside this comparison.
