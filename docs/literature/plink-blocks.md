# PLINK 1.9 haplotype blocks and Java length comparisons

Use `plink-tools --task blocks` to call Gabriel-style blocks with [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/ld#blocks) or review its [two reports](https://www.cog-genomics.org/plink/1.9/formats#blocks) in Java. The review operation works without PLINK. For pairwise correlations see [LD from hard calls](plink-ld.md). For the separate D′ plot in P235 see [LDBlockShow](ldblockshow/P235.md).

**Check the exit code and WARNINGS.md before interpreting results.** Keep individual data, logs and paths private. Always give a new output directory.

| Exit | Meaning | What to do |
|---|---|---|
| 0 | Completed with a reminder about the denominator | Read `analysis-status.json` and warnings. Confirm the population, filters, coverage and sample frame before reporting any rank. |
| 3 | Skipped | Restore missing files or a supported, sealed PLINK home. If PLINK skipped calling because of phenotypes, verify the phenotype coding. Choose `ignore` only if scientifically justified. |
| 2 | Invalid request, inconsistent reports or execution failure | Read stderr and any `result.log` or `blocks.stderr`. Correct the parameters, input order or membership and rerun in a new directory. |

If a dependency cannot be installed, skip calling. Where allowed, run `python tools/literature/install_plink.py --home NEW_PRIVATE_HOME --allow-install` and add `--allow-download` for permitted downloads. Use a new private directory on Windows x64. Point `--home` or `JLINALG_PLINK_HOME` to the result. The [lock](../../tools/literature/plink-runtime-lock.json) pins the exact runtime. Preserve an altered home for investigation.

## Call blocks for one population

```text
java -jar JAR plink-tools --task blocks --operation call --home HOME --bfile panel --keep population.keep --phenotype ignore --region 11:1117952-1272172 --out blocks-run --no-config --no-log
```

Supply a SNP-major BED/BIM/FAM prefix. Use grouped chromosomes and nondecreasing positive coordinates, unique IDs without vertical bars, and explicit parental IDs in FAM. The analysis covers human autosomes 1–22. Check who qualifies as a founder. FAM parent codes of zero for everyone do not establish unrelatedness. Use plain headerless files for `--keep` (FID IID) and `--extract` (one variant ID per line). The Java preflight requires at least two selected founders and limits selected markers to one million with a 256 MiB retained-memory estimate. Review existing genome-wide reports directly if the input exceeds the calling limits. Splitting through a putative block can change the result.

Choose `--phenotype require` for the standard PLINK phenotype rule or `--phenotype ignore` for `no-pheno-req`. The standard profile delegates the block parameters to PLINK. See `plink-tools --task blocks --help` for confidence bounds, MAF, span and resource settings. The option `--small-span unlimited` removes PLINK's special small-block span limit. The general maximum span remains in force.

For the [P235 methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/), start with biallelic SNPs and use `--profile p235 --phenotype ignore --hwe 1e-6` for one sensitivity run. Repeat with a separate destination for each population and cutoff. Java checks uppercase A/C/G/T alleles, at least 75% called among selected founders, and MAF strictly above 5% among calls. Three AMR records fell exactly at 5% in the full regional sample and were excluded. See `screen.tsv` for the first failing criterion. The passing `screened.ids` precede the PLINK HWE test on founders with `include-nonctrl`. The paper gives no numeric HWE threshold. Both example cutoffs below are analysis choices.

## Review a matched pair of reports

```text
java -jar JAR plink-tools --task blocks --operation review --reports blocks-run/result --bim panel.bim --region 11:1117952-1272172 --targets targets.tsv --out reviewed --no-config --no-log
```

Give the common prefix for `.blocks` and `.blocks.det`, plus the corresponding six-column BIM. Review checks the two reports against the map in marker order, including endpoints, member counts and rounded PLINK kilobases. Intervening unreported markers are allowed. A valid empty membership file and header-only details file give zero blocks and undefined fractions. Missing reports trigger a skip for supplied inputs. Failed or skipped analyses do not publish partial tables.

* `blocks.tsv` preserves the identifiers and uses inclusive base pairs (last minus first plus one). The raw outputs remain available after calling.
* `lengths.tsv` gives counts below, tied and above each length, and both inclusive tail fractions. Keep blocks over 100 kb even when the plot hides them.
* Optional `targets.tsv` has the two tab-separated columns `TARGET` and `LENGTH_BP`. Use distinct labels and positive integer lengths. In `target-lengths.tsv`, GT counts strictly longer blocks and GE includes ties. Each flag checks whether its count is at most 5% of all supplied blocks. Targets do not change that denominator.
* `region.tsv` reports overlap and full containment separately, including all longest ties, their upper tails, the overall mean and the nearest-rank 95th percentile at rank ceil(0.95 × N). Missing matches have no maximum. The region selects blocks for comparison after calling. It leaves the distribution intact.

**A regional panel cannot establish an autosome-wide percentile.** Confirm that the reference includes the complete eligible autosomal set from the same population. A chromosome count alone cannot establish coverage. The 5% flags describe empirical fractions and carry no test of significance.

## What the public checks establish

Each comparison runs PLINK directly and via OmicsMatic. It checks the two raw reports byte for byte, then verifies member order, endpoints, inclusive lengths, counts and empirical fractions independently. The [BridgePRS check](../../tools/literature/plink_ld/check_blocks.py) uses 19,734 markers across all 22 autosomes and 1,000 founders per panel. The AFR and EUR example panels yielded 99 and 295 blocks under defaults. A 500 kb cap, removal of the special small-block span limit and minimum MAF 0.10 yielded 43 and 230. These four comparisons cover 667 rows. They are controls for the software.

### P235 and the largest regional block

[Plender et al., Figure 4B](https://pmc.ncbi.nlm.nih.gov/articles/PMC11344006/#fig4) compares the largest local block with the corresponding population's autosomal distribution. The [regional check](../../tools/literature/plink_ld/check_p235.py) uses the Figure 4A interval on GRCh38 as a diagnostic. It contains 5,801 records, including 5,084 biallelic SNPs at 4,999 distinct positions. Separate SNPs at shared positions retain separate IDs. There were no missing genotypes. The selected SNP IDs matched an independent read of the VCF in all 15 runs. All 288 block rows matched direct PLINK.

| Population | Sample sizes, full / reduced | Figure maximum, approx. kb | Full, HWE 1e-6, bp | Full, HWE 0.05, bp | Reduced, HWE 1e-6, bp |
|---|---:|---:|---:|---:|---:|
| AFR | 893 / 692 | 16.0 | 15,612 | 15,612 | 13,085 |
| AMR | 490 / 353 | 48.2 | 49,508 | 46,250 | 47,061 |
| EAS | 585 / 513 | 61.9 | 60,256 | 62,175 | 58,129 |
| EUR | 633 / 526 | 48.2 | 48,019 | 29,806 | 47,584 |
| SAS | 601 / 516 | 33.7 | 38,533 | 42,229 | 35,595 |

**The historical result remains unresolved.** The [figure reader](../../tools/literature/plink_ld/figure4b.py) estimates plotted positions from the PDF at three resolutions. The EUR cutoff is obscured. The full roster uses all 3,202 people and the reduced roster excludes 602 complete-trio children. The latter matches the sum of the reported Methods counts. Both checks import selected samples without parental links. Neither establishes the original membership. In EUR the HWE choice alone changes the maximum by 18,213 bp. In SAS all three estimates exceed the plotted value. Keep each comparison separate.

A complete reproduction needs the precise cohort, filtering threshold, locus boundaries, original PLINK settings and all eligible autosomal blocks. Regional extraction can truncate blocks crossing the boundaries. This check cannot establish the reported upper-tail assignments for AMR and EAS. VNTR tagging, selection statistics and Tajima’s D are separate analyses.

### Repeat the comparisons

Restore [BridgePRS 0.1](https://zenodo.org/records/8385984) from the [reference inventory](bridgeprs/ORIGINAL-REFERENCES.json) and the three [P235 files](ldblockshow/P235-block-inputs.json) using the recorded versions and checksums. Use the pinned regional extract or recreate it from the indexed chromosome 11 source with `bcftools view --no-version -r chr11:1117952-1272172 -Oz -o P235-region.vcf.gz SOURCE`. Check the exact digest because different compression or header versions can change it. Place `igsr2013.ped`, `pedigree.txt` and the regional VCF in a private input directory and run `python tools/literature/ldblockshow_p235_rosters.py INPUT NEW_ROSTERS counts.json`. Supply the resulting `NEW_ROSTERS/panel.tsv`. Use fresh paths and keep the sample lists private. The PDF reader uses Pillow and Poppler's `pdftoppm`.

```text
python tools/literature/plink_ld/check_blocks.py --java JAVA --jar JAR --home HOME --archive BridgePRS-0.1.zip --report bridge.json
python tools/literature/plink_ld/check_p235.py --java JAVA --jar JAR --home HOME --vcf P235-region.vcf.gz --panel NEW_ROSTERS/panel.tsv --report regional.json
python tools/literature/plink_ld/figure4b.py --pdf PMC11344006.1.pdf --report figure.json
```
