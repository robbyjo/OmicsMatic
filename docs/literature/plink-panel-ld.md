# Clump GWAS signals across reference populations

Use `plink-clump --ld-panels` for a standard clump report. Use `plink-clump leads --ld-panels` to group signals by trait, repeat selection at several LD thresholds or merge adjacent signals into loci. Both run in Java. The existing single-reference `--bfile` commands still work.

**Check your references first.** Match genome build, human autosomes, marker IDs, positions and unordered biallelic allele sets across panels. Use representative founders for each population. Check the sample lists and inspect missing markers before interpreting results. Genotypes from different panels are never pooled. This procedure tests whether *any* chosen panel passes, so an extra panel can change the assignments.

## Supply panels

Save this header and one row per reference as a tab-separated file. Paths are relative to the manifest unless absolute. Replace these example names with your own.

```tsv
panel	bfile	keep	pairs
EUR	reference/phase3	lists/eur.txt	NA
AFR	reference/phase3	lists/afr.txt	NA
EAS	reference/eas	NA	ld/eas.vcor.gz
```

* `panel` is a unique label. Start with an ASCII letter or digit and use up to 64 letters, digits, dots, underscores or hyphens.
* `bfile` is a PLINK prefix without the suffix. Every row needs a BIM. All compared markers must be present. An allele swap is fine for squared LD. Resolve strand, ID or build differences before running.
* `pairs=NA` uses the BED and FAM and computes haplotype r² from founder genotypes. Supply a two-column FID and IID file in `keep` to select a subset, or `NA` for all founders.
* A pair table fixes the sample selection. Use `keep=NA` and supply the BIM matching that table. BED and FAM are unnecessary for this row. Plain or gzip-compressed tables may be mixed with BED panels.

Supply each unordered pair once, covering the whole tested window. Recognized whitespace-separated headers are shown below. The last two forms are default columns from [PLINK 1.9 LD](https://www.cog-genomics.org/plink/1.9/ld) with `--r2 dprime` and [PLINK 2 LD](https://www.cog-genomics.org/plink/2.0/ld#r) with `--r2-phased`.

```text
SNP_A SNP_B HAP_R2
CHR_A BP_A SNP_A CHR_B BP_B SNP_B R2 DP
#CHROM_A POS_A ID_A CHROM_B POS_B ID_B PHASED_R2
```

Use the first form only for known haplotype r². The command rejects ambiguous plain R2 tables. Disable minimum-r² filtering on export and set the marker count and distance limits high enough to include each needed pair. Fixed markers or missing data may cause upstream software to omit pairs. Use the BED panel when coverage is uncertain. Split large tables by chromosome or increase the Java heap. Recheck rounded values near a cutoff with original genotypes.

## Produce a standard report

```sh
java -Xmx4g -jar omicsmatic.jar plink-clump --input associations.tsv --ld-panels panels.tsv --p1 0.0001 --p2 0.01 --kb 250 --r2 0.5 --out new-clumps
```

Start with SNP and P columns or set `--snp-field` and `--p-field`. The [PLINK 1.9 report](https://www.cog-genomics.org/plink/1.9/postproc#clump) uses separate criteria for index eligibility and secondary reporting. Review `clumped.tsv`, `members.tsv` and `missing-index.tsv`. The first BIM supplies marker order for tied P values. Use `--compare-plink` only with a single `--bfile`. Omit global `--keep`, `--bfile`, `--timeout-seconds` and `--compare-plink` when supplying a manifest.

## Select signals and merge loci

[R033, a Nature study of type 2 diabetes](https://pmc.ncbi.nlm.nih.gov/articles/PMC10937372/), used five continental populations from the October 2014 release of 1000 Genomes phase 3. To apply its selection rule, provide all five matching panels and a tab-separated hit table containing trait, chr, pos, id and p. Use a different output directory on each run.

```sh
java -Xmx4g -jar omicsmatic.jar plink-clump leads --input hits.tsv --scope trait --genome-build GRCh37 --ld-panels five.tsv --kb 5000 --r2-list 0.05 --boundary strict --cutoff 5e-8 --merge-bp 1000000 --gap lt --locus-pad-bp 500000 --locus-min-bp 0 --out new-loci
```

Eligible variants have P < 5 × 10⁻⁸. Greedy assignment uses increasing P, distance < 5 Mb and r² > 0.05 in at least one panel. Adjacent index positions separated by less than 1 Mb merge transitively. Only then are the two endpoints padded by 500 kb. The explicit floor of zero matches the printed table. The default floor is one. Check coordinate conventions before exporting intervals.

If the index variants are already known, use columns trait, chr, pos and id and request geometry alone.

```sh
java -jar omicsmatic.jar plink-clump leads --input indexes.tsv --metric preselected --scope trait --genome-build GRCh37 --merge-bp 1000000 --gap lt --locus-pad-bp 500000 --locus-min-bp 0 --out new-intervals
```

This mode preserves all supplied indexes. Leave off ranking, selection and LD flags. Sentinel and score fields are NA. Inspect `loci.tsv` and `membership.tsv` for endpoints and index membership.

## Warnings and recovery

* **SKIP3** indicates a missing prerequisite. Restore the named file or executable and rerun in a new directory. If installation is prohibited, skip the dependent comparison. Native Java clumping does not require a PLINK installation.
* **FAIL2** indicates invalid inputs or a failed run. Check the manifest, marker coordinates, allele sets and table coverage. A missing required LD pair stops the run. Never insert a zero to complete a table.
* **Undefined LD** is recorded as NA. In a custom pair file, use NA only for a confirmed undefined comparison. The maximum finite r² determines membership with a strict threshold. If all panels are undefined the pair stays unassigned and independence is unresolved.
* Read `WARNINGS.md` and `ld-evidence.tsv` for each tested pair, panel, cutoff, passing value and maximum. The evidence is keyed by marker pair and threshold. Identical comparisons across traits can repeat. Check trait-specific assignments in `membership.tsv`. For [two-stage selection](gwas-groups.md), inspect `panel-counts.tsv` for per-panel founder counts and minor allele counts. These are unavailable from pair tables.

## Reproduce the checks

[Results and source hashes](plink-panel-ld/RESULTS.json) cover the two builds and the 17 catalog papers mentioning PLINK clumping. Their methods vary. Only the R033 interval reconstruction was checked against study results. The [workbook checker](../../tools/literature/plink-clump/r033.py) matched all 611 intervals from 1,289 supplied index variants in Supplementary Table 4. Five P values were printed as zero. No ranks were inferred and the original five-panel candidate selection remains unverified.

The [software comparison](../../tools/literature/plink-clump/panels.py) uses the separate [BridgePRS 0.1 example](https://zenodo.org/records/8385984). Of 19,711 EUR association rows, 19,564 variants were polymorphic in both 1,000-person panels. The two single-panel reports matched PLINK 1.9. A separate greedy implementation using PLINK LD checked 910 leads, 2,537 assignments and 30,286 panel comparisons in each of four modes. BED, PLINK 1.9 tables, PLINK 2 tables and mixed inputs gave identical clump reports. The example exercises the software only and contributes no additional paper to the catalog.

Run with Python 3.11 or later. Use fresh private work directories. The first command retrieves the pinned public supplement unless you pass `--workbook PATH`. The second uses local files only.

```sh
python tools/literature/plink-clump/r033.py --java /path/to/java --jar omicsmatic.jar --work new-r033 --out r033.json
python tools/literature/plink-clump/panels.py --java /path/to/java --jar omicsmatic.jar --plink1 /path/to/plink --plink2 /path/to/plink2 --archive BridgePRS-0.1.zip --work new-example --out example.json
```
