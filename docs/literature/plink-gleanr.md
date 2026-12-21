# Prioritize cross-trait GWAS signals for PLINK clumping

`plink-clump --gleanr-studies` implements the 137-trait Pan-UKBB selection stage of [GLEANR, P244](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461026/). The Java command takes a study roster, variant tables and an ancestry-matched PLINK 1 binary panel. The same calculation works for a smaller roster. Optional comparison requires a genetics PLINK 1.9 executable.

**Read this first.** In this mode `P` in the priority and clump reports is a ranking score. Do not use it or the clump bins as evidence of significance. Compare `min_p` and `hit_studies` in `leads.tsv` with the original reports. Equal scores can produce different leads across PLINK builds. Check `differences.tsv` before using any comparison. The [standard clump guide](plink-clump/README.md) covers the underlying LD calculation and panel limitations.

## Inputs

Use tab-separated tables with headers. Plain text, gzip, `.bgz` and `.bgzf` are supported for text tables. Use matching GRCh37 coordinates and allele encodings throughout.

| Argument | Required content |
| --- | --- |
| `--gleanr-studies` | `trait`, `file`. Use unique trait IDs and a different report per trait. Relative paths resolve from the roster. Include every study in the denominator, including reports with no hits. At least two nonempty reports are required. |
| Each report | Exactly one of `SNP` or `variant` containing rsIDs, plus untransformed `P` in [0,1]. Optional `FRQ` in [0,1]. Include extra fields for source comparison. The Python script skips rows with fewer than four fields. Java also accepts compact reports. |
| `--variant-qc` | Raw Pan-UKBB fields `chrom pos ref alt rsid high_quality af_EUR info`. Use numeric autosomes. Keep all records for duplicate checks. |
| `--hapmap3` | HapMap3 rsIDs in column `ID`. |
| `--reference-ids` | Headerless text, one `chromosome:position:ref:alt` per line, e.g. `1:102:A:C`. Either allele order matches. |
| `--bfile` | Prefix of a variant-major BED/BIM/FAM panel with BIM IDs like `1:102`. Supply the European reference for P244. Check coordinates and alleles. Use `--keep` for a two-column FID/IID subset if necessary. |

## Run and check

Use a fresh output directory per run. Replace the executable in the second command with the actual path. The third command replays the scored table without repeating nomination.

```sh
java -jar omicsmatic.jar plink-clump --bfile panel --gleanr-studies studies.tsv --variant-qc qc.tsv --hapmap3 hm.tsv --reference-ids reference.txt --out priority
java -jar omicsmatic.jar plink-clump --bfile panel --gleanr-studies studies.tsv --variant-qc qc.tsv --hapmap3 hm.tsv --reference-ids reference.txt --compare-plink genetics-plink.exe --out checked
java -jar omicsmatic.jar plink-clump --bfile panel --input priority/priority.tsv --p1 1 --p2 1 --r2 0.2 --kb 250 --out replay
```

1. The [nomination script](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/src/unionVariants.py#L95-L129) counts reports with `P < 1e-5` and, when present, `FRQ >= .01`. This frequency is used as reported. The score is `1 − hits / (number of studies + 1)`, following the calculation in the script. Its console description omits the added one. Java warns where the original stops for interactive review of rs28463616. Resolve repeated qualifying rows within a study before running. They can inflate the original counts. Inspect `studies.tsv` for denominators, missing FRQ and per-report hashes.
2. The [QC script](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/manuscript_analyses/PanUKBB_analysis/src/download_and_filter_scripts/quick_filter.R#L4-L11) requires high-quality single-base alleles with folded European MAF above .01. It removes every repeated rsID before applying INFO above .9. The [mapping script](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/manuscript_analyses/PanUKBB_analysis/src/snp_filtering_pre_pruning.R#L33-L89) intersects HapMap3 and reference alleles, excludes the interior of chr6 (28477796,33448354) and removes repeated positions. Palindromic alleles remain. Review `candidates.tsv` for the first exclusion reason, allele order and palindrome flag.
3. The [workflow](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/manuscript_analyses/PanUKBB_analysis/README.md#L122-L153) clumps the lexically sorted `priority.tsv` with p1 and p2 set to 1, r² above .2 and a 250 kb window. In the controlled comparison a marker exactly 250,000 bp away remains a separate lead. Java breaks ties in BIM order. Inspect `clumped.tsv`, `members.tsv` and `missing-index.tsv`. Use `leads.tsv` for nominated IDs. The authors' position-only mapping can return additional high-quality IDs. Check every `false` row in `mapped-rsids.tsv` before any downstream analysis.

**If an analysis fails or is skipped**, read `WARNINGS.md` and `analysis-status.json`. Restore missing files or the requested executable for SKIP3. Correct malformed data, mismatched alleles or conflicting options for FAIL2. Retry in a new directory. An empty eligible set produces an explicit no-result warning. Check the roster, filters, reference build and missing IDs. No clump comparison can run in that case.

## Evidence and limits

The [supplement, page 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC12461026.2/NIHMS2111310-supplement-Supplemental_material.pdf#page=5) describes 309,191 candidates. The paper reports 41,260 clumped SNPs, including 20,137 hitting one trait and 1,455 hitting at least ten. One SNP was subsequently dropped for missingness above 70%. [Table S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12461026.2/NIHMS2111310-supplement-Data_tables.xlsx) contains the same 41,259 distinct rsIDs as the deposited loadings, in a different order. Its coordinates are hg38. Do not substitute them for the GRCh37 panel.

The published membership check is independent of the **synthetic** genotype and GWAS comparison. The original study reports, variant selection intermediates and exact LD panel are required to reproduce the leads. The separate 42-trait PLINK 2 pruning analysis and GLEANR fit are outside this command.

The [verifier](../../tools/literature/gleanr_clump/verify.py) runs pinned Python and R calculations with local file paths and explicit package loading. Using all 137 published trait names and 80 simulated founders, 21 nominated IDs produced ten eligible scores and seven leads. Maximum absolute score difference was below 5 × 10⁻¹⁶. R returned eight position mappings, including one extra rsID. Java matched every reported clump field at printed precision in the captured Linux PLINK 1.90b6.4 control. Windows 1.9.0 and 1.9.2 matched. Windows 1.90b6.7 and 1.90b6.21 selected `2:102` where Java selected `2:101` and reordered tied rows. Both differences are preserved. The [historical comparator](https://github.com/chrchang/plink-ng/blob/4dd53255c4cf9037ea6394648c8c4ddc338f6405/1.9/plink_common.c#L5375-L5386) does not impose a portable secondary key.

### Recheck locally

Use Python 3.11+ with NumPy, SciPy, openpyxl and pypdf, R with data.table, dplyr and magrittr, and a built JAR. Use a disposable environment for the third-party scripts. Skip this comparison if these dependencies cannot be installed. The Java analysis runs independently. The [source manifest](../../tools/literature/gleanr_clump/references.json) lists URLs, hashes, the historical control, and optional Windows executables.

```sh
python tools/literature/gleanr_clump/verify.py --jar omicsmatic.jar --references references --fetch --fixture-dir fixture --out comparison.json
```

Omit `--fetch` for restored files. Repeat `--plink PATH` for each pinned executable to compare live. Without it the verifier reports the live checks as skipped. Omit `--fixture-dir` to discard generated inputs. To rebuild the historical control on Linux, use the [pinned source tarball](https://codeload.github.com/chrchang/plink-ng/tar.gz/4dd53255c4cf9037ea6394648c8c4ddc338f6405), GNU Make, g++, BLAS, LAPACK and zlib development files. Keep the fixture from the preceding command. Compare the resulting report to `historical.report` in the manifest.

```sh
python tools/literature/gleanr_clump/historical.py upstream.tar.gz fixture
```
