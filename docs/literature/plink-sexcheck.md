# Screen genotype and recorded sex for concordance

`plink-tools --task check-sex` calculates PLINK 1.9 sample QC statistics in Java from SNP-major BED, BIM and FAM files. No external executable is required. It writes reports in original FAM order. It never removes people or changes their recorded values.

**A flag needs review.** A PLINK `PROBLEM` may indicate a missing recorded code, an unresolved estimate or a discordant result. Review assay coverage, marker quality, ancestry, metadata and sample tracking. A flag alone cannot establish a swap, determine gender identity or diagnose an aneuploidy. Keep inputs and individual reports private.

## Run the example

Build with `./gradlew executableJar` or `gradlew.bat executableJar`. From the project root, run the following commands with fresh output paths. The first command uses Python 3.11+ to create synthetic genotypes for 96 people. On real data, supply your own screened prefix.

```sh
python tools/literature/plink_sexcheck/verify.py --example --out sexcheck-data
java -jar build/cli/omicsmatic-0.4.1.jar plink-tools --task check-sex --bfile sexcheck-data/cohort --genome-build GRCh37 --mode x --out check-x --no-config --no-log
java -jar build/cli/omicsmatic-0.4.1.jar plink-tools --task check-sex --bfile sexcheck-data/cohort --genome-build GRCh37 --mode ycount --female-max-f 0.2 --male-min-f 0.8 --p210-sex sexcheck-data/phenotype.tsv --out check-xy --no-config --no-log
java -jar build/cli/omicsmatic-0.4.1.jar plink-tools --task check-sex --bfile sexcheck-data/cohort --mode y-only --female-max-y 1 --male-min-y 99 --out check-y --no-config --no-log
```

The high rate of unresolved X results in this example is intentional. The cohort includes unknown codes, missing calls and raw heterozygous haploid calls. The second command using genotype data illustrates two independent reviews on the same inputs. The authors of P203 and P210 used different cohorts.

## Choose the inputs

Use six-field FAM records with unique FID/IID pairs, parent IDs and literal PEDSEX codes 0 (unknown), 1 (male) or 2 (female). Supply a six-field BIM using human chromosome codes. The command recognizes X/23, Y/24 and XY/25. It ignores autosomal and mitochondrial markers. Use an explicit genome build for comparisons using X. The [PLINK split-X boundaries](https://www.cog-genomics.org/plink/1.9/data#split_x) apply in memory. Only positions strictly inside the following intervals contribute.

| `--genome-build` | Lower excluded endpoint | Upper excluded endpoint |
| --- | ---: | ---: |
| NCBI36 | 2,709,521 | 154,584,237 |
| GRCh37 | 2,699,520 | 154,931,044 |
| GRCh38 | 2,781,479 | 155,701,383 |

Select `split` only if non-PAR X markers have already been separated from PAR. XY markers are always excluded. The Y count uses the selected raw Y markers. Check Y coverage and site selection separately.

- Supply `--extract FILE` for an explicit marker mask, one distinct BIM ID per line. Include the intended Y markers for Y counts. Missing or ambiguous requested IDs fail. Perform LD pruning and cohort selection upstream.
- The reference defaults to founders with both parent fields equal to zero. The flag `--nonfounders true` includes all participants for allele counts. Code 1 contributes one copy per homozygous X genotype to the reference. Codes 0 and 2 contribute two copies per called genotype. A male-coded heterozygous X genotype contributes to the sample F statistic on a retained marker and contributes no reference allele copies.
- For a small or heterogeneous sample, review reference ancestry and consider `--read-freq FILE` with a matching uncompressed PLINK 1 `.frq` header `CHR SNP A1 A2 MAF NCHROBS`. Use unique X IDs and finite frequencies. The reader matches either allele order without strand guessing. Unmatched X sites retain local estimates and trigger a warning. An entirely unmatched reference fails. Check every `frequency_source`.
- `--maf-succ true` adds one copy per allele to local estimates. With no reference copies PLINK uses 0.5. `--keep-allele-order true` preserves BIM A2 frequency for calculation. The default orients to the more frequent allele. The program skips all-missing sites and frequencies outside [10⁻⁸, 1−10⁻⁸].
- The scan reads one packed genotype row at a time. The work limit defaults to `--maximum-cells 5000000000` for selected markers times people. Limits also apply to heap, up to one million people, 50 million BIM rows, one million selected IDs and 128 MiB per optional table. Review your panel before raising a work limit.

## Read the reports

For each participant, let *H* be the observed number of heterozygous calls at usable X sites and *D* the sum of 2*p*(1−*p*) over the sites called for that participant. F equals (*D*−*H*) / *D*. The implementation reproduces the upstream summation order using the sum of expected homozygosity and offsets for missing calls. Use full precision for decisions. A person with no usable calls has undefined F.

| Mode | Decision |
| --- | --- |
| `x` (default) | F below `--female-max-f` (0.2) yields 2. F above `--male-min-f` (0.8) yields 1. Equality, intermediate values and missing F yield 0. |
| `ycount` | Apply the X conditions and require Y count ≤ `--female-max-y` (0) for 2 or ≥ `--male-min-y` (0) for 1. With no Y markers, PLINK uses zero counts and warns. |
| `y-only` | Use Y counts alone. Default maximum for 2 is zero and minimum for 1 is one. A gap gives code 0. At least one Y marker is required. |

The Y count includes all nonmissing Y calls, even heterozygotes and calls for participants coded 0 or 2. A low count on a sparse or poorly covered panel can reflect assay design.

- `plink.sexcheck` gives FID, IID, PEDSEX, SNPSEX and STATUS plus the applicable F and YCOUNT columns. It uses whitespace-delimited fields and four significant digits for F. Only a match of two nonzero codes is OK.
- `samples.tsv` adds unrounded F, X counts, expected heterozygosity and the reason for each decision. `variants.tsv` identifies the scanned X/Y sites and excluded PAR rows by their original BIM row. The manifest records inputs, options, counts and checksums.
- For [RICOPILI iPSYCH](ricopili.md), provide the six-column X-only report to `ricopili ipsych --sexcheck check-x/plink.sexcheck` alongside a separate matching autosomal BED prefix. Check that every F is finite. The iPSYCH screen applies its own thresholds to printed F.

## Study-specific review

See the [six study notes and author scripts](plink-sexcheck/PAPERS.md) before choosing a rule. The screens use different inputs and thresholds.

- **P203** uses GRCh37 with PAR separated, `--mode ycount`, and F thresholds of 0.2 and 0.8. Use the same filtered markers and samples for a study comparison.
- **SPARK (R039)** uses X mode with default thresholds. Add `--spark-het cohort.het` using the autosomal PLINK 1 six-column report or the native eight-column `het.tsv`. Supply exactly the same FID/IID pairs, once each. For each row, the heterozygosity rate is (N(NM) − O(HOM)) / N(NM). Standardize across the full roster with the sample standard deviation. A zero call count, unavailable SD or zero variance leaves the heterozygosity screen unresolved. Check `spark-review.tsv` and the warnings for such cases. The flagged list starts with strict |Z| > 3 outliers in heterozygosity file order, then adds distinct PROBLEM pairs in FAM order. `spark-flagged.tsv` has a header. Review original ID formatting and both reasons before any downstream exclusion.
- **P210** requires `--mode ycount`, actual Y markers and `--p210-sex phenotype.tsv`. Supply a tab-delimited header `FID IID SEX` with literal codes 0, 1 or 2 for every FAM pair. The separate `p210-review.tsv` flags unknown phenotype sex, code 2 with F ≥ 0.6, code 1 with F < 0.6, or F > 0.6 with fewer than 100 Y calls. The comparison uses unrounded F. When F is unavailable, the decision is unresolved unless the unknown phenotype code already requires a flag. The phenotype roster leaves FAM codes and frequency estimation unchanged. This applies the paper's criteria to PLINK-style measurements. The authors did not specify PLINK for this step.

**If the analysis stops**, check the terminal and `WARNINGS.md` in the requested output directory when available. Exit 3 means a required input is unavailable. Restore the missing file or correct its path. Exit 2 means the run failed. Check the build, marker set, input sizes, rosters, thresholds and output location. Retry in a new directory. Do not use partial output or treat a skipped analysis as a negative result.

## Verification

The [aggregate comparisons](plink-sexcheck/RESULTS.json) cover 13 runs against [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/basic_stats#check_sex) on two builds. Each matched all 8,243 fields across 1,333 report rows, including repeated runs on the same people. Five negative controls checked missing input, the work limit, inverted bounds, absent Y markers and an incomplete roster. The comparison tests whitespace-delimited values, including printed precision. It does not require identical column spacing.

| Input | What the control checked |
| --- | --- |
| Nine synthetic configurations, 96 people each | Defaults, the P203 settings, Y bounds and gaps, nonfounders, allele order, pseudocounts and supplied frequencies. An independent R check found 2 heterozygosity outliers and 72 PLINK flags with 1 overlap. All 73 distinct SPARK pairs agreed in order. The P210 control deliberately changed four phenotype codes relative to FAM and left one person without X calls. It yielded 47 flags, 48 unflagged rows and one unresolved result. |
| [GENESIS 2.42.0](https://bioconductor.org/packages/3.23/bioc/src/contrib/GENESIS_2.42.0.tar.gz) 1000 Genomes X subset | Verified 95,000 calls from 100 people. Of 950 sites, 939 contributed. There were 75 matches and 25 unresolved results. |
| [European X panel](https://github.com/yufugen/DC_GWAS/tree/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/LD_partition/data) | For 263 people, 473,331 of 532,407 sites contributed. There were 259 matches, 2 unresolved and 2 discordant results. |
| [1000 Genomes phase 3 Y calls](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz) matched to X | For 53 overlapping people there were 60,505 Y sites and 5,129 missing genotypes. All 53 matched under combined X/Y settings. A separate Y-only sensitivity test at 60,400 calls gave 32 matches and 21 unresolved results. |

These are software controls. They do not estimate clinical accuracy or reproduce the six historical cohorts. The Y-only sensitivity threshold was chosen for this panel.

For a full independent comparison, use Python 3.11+ with assertions enabled, Java 21, Rscript, the pinned PLINK 1.9.0 Windows executable dated 27 Sep 2026, and the files linked above. Point `--eur` at the BED prefix. Keep the comparison directory private. The verifier checks input hashes and requires a fresh output path.

```sh
python tools/literature/plink_sexcheck/verify.py --java java --jar build/cli/omicsmatic-0.4.1.jar --rscript "C:/Program Files/R/R-4.6.1/bin/Rscript.exe" --plink private/plink.exe --genesis references/GENESIS_2.42.0.tar.gz --eur references/1000G_EUR_full_female_chrX --chr-y references/ALL.chrY.phase3_integrated_v2b.20130502.genotypes.vcf.gz --out check-private
```
