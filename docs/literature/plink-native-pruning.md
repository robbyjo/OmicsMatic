# Native Java LD pruning for PLINK 2 hard calls

[Prune autosomes and chromosome X for R051](plink-x-pruning.md) with `--chromosome-scope r051` and an explicit assembly. Verify upstream QC and FAM sex codes first. Compare separate and joined PAR windows when needed.

[Filter by founder frequency before pruning](plink-maf-prune.md) for R047, R009 and P116.

Use `plink-tools --task prune --engine native` to select markers from an autosomal BED/BIM/FAM panel. Java produces two ID lists and an audit of the first removal decision for each variant. It does not launch PLINK or change the genotype files. The existing `--engine plink1` and `--engine plink2` adapters have separate requirements. Use `plink-tools --task prune --help` to see both interfaces.

## Before running

Use a biallelic variant-major BED panel with unique marker IDs, positive coordinates, contiguous chromosome groups and sorted positions. Check the reference population and genome build. Use the exact QC and ancestry subset for your analysis. At least 50 selected FAM founders are required. Founder status alone does not ensure unrelatedness.

Supply one headerless FID IID pair per line in `--keep` and one headerless SNP ID per line in `--extract`. Both are optional. The example uses both. Duplicate and missing requested IDs fail validation. The selected autosomes remain in BIM order regardless of list order. Marker counts and step sizes refer to this selection. Nonfounders are excluded. Review any warnings about unplaced or nonautosomal markers.

## Run

The first two commands test the two traversal orders for a 250 kb window with r² cutoff .2. The last uses a 20-variant window shifted five variants at a time. Give each run a new output path.

```sh
java -jar omicsmatic.jar plink-tools --task prune --engine native --bfile panel --keep keep.txt --extract extract.txt --window-unit kb --window-size 250 --r2 0.2 --pair-order backward --out backward
java -jar omicsmatic.jar plink-tools --task prune --engine native --bfile panel --keep keep.txt --extract extract.txt --window-unit kb --window-size 250 --r2 0.2 --pair-order legacy --out legacy
java -jar omicsmatic.jar plink-tools --task prune --engine native --bfile panel --keep keep.txt --extract extract.txt --window-unit variants --window-size 20 --step-size 5 --r2 0.2 --pair-order backward --out counts
```

### Interpret the results

- `prune.in` contains retained IDs. `prune.out` contains removed IDs. Together they partition the selected autosomal markers. Pass the retained IDs to [native BED extraction](plink-subset.md) with `plink-tools --task subset --bfile PANEL --genome-build GRCh38 --extract prune.in --out NEW`. Supply the correct build and reapply any desired sample list. The variant list alone does not restrict samples.
- `decisions.tsv` records called founders, MAF, outcome, conflicting SNP, paired call count and r². A conflicting SNP can itself be removed. Review both lists before using them. This greedy window procedure can leave correlated pairs outside the tested windows.
- `manifest.yaml` records selection and file hashes, settings and comparison counts. Check `WARNINGS.md` and `analysis-status.json`. A warning about no comparisons or an empty retained list requires review before proceeding. **SKIP3** means restore the missing files. **FAIL2** means correct the named options or data, then retry with a fresh output directory. If the active window exceeds the cache, verify the units, selection and Java heap. No window is silently shortened.

### How pruning works

The default step is one variant. A kb window includes its endpoint and only permits step one. A count window admits steps from one to the window size. The native profile requires positive integer kb or at least two variants, and a cutoff strictly between zero and one. Windows advance over original selected coordinates, including removed markers. Physical gaps larger than the window split a chromosome into groups.

Within each group, unobserved and invariant allele counts are removed, including all-heterozygous calls. Isolated markers remain untested even when unobserved. The calculation uses Pearson r² of unphased diploid allele counts on shared nonmissing founders. Undefined comparisons are counted and cannot eliminate a marker. A value exactly on the cutoff is retained. The implementation follows [the release's comparison order and tolerance](https://github.com/chrchang/plink-ng/blob/v2.0.0-b.1.6/2.0/plink2_ld.cc#L1061-L1229). Among conflicting variants it favors higher MAF using each marker's own nonmissing founders. Ties favor the earlier BIM row.

`backward` scans the newest right endpoints in reverse order. A marker already removed by a later one can still remove another when its turn as a right endpoint arrives. `legacy` scans forward and revisits surviving endpoints after the first conflict per pass. These correspond to [PLINK 2 modes 2 and 1](https://www.cog-genomics.org/plink/2.0/ld#indep). Backward is the default. When the release is uncertain, run both orders and compare IDs. This implementation excludes dosage, phased LD, sex chromosomes, preference lists and frequency overrides.

## Paper settings and limits

| Catalog record | Reported pruning | What to verify separately |
| --- | --- | --- |
| [P244](https://pmc.ncbi.nlm.nih.gov/articles/PMC12461026/) | [250 kb, .2](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/rules/extract_factorize.smk#L46-L57) | The 42-trait UKBB/FinnGen comparison used European 1000 Genomes LD and retained 1,663 of 14,750 candidates. Obtain the matching inputs and PLINK 2 build. The 137-trait analysis used [PLINK 1.9 clumping](plink-gleanr.md). |
| [R009](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513836/) | 1,000 kb, .1 | Use the [frequency filter](plink-maf-prune.md) with the actual 50,000-person WGS subset for the null model. |
| [R044](https://pmc.ncbi.nlm.nih.gov/articles/PMC13489957/) | 200 kb, .5 | The paper names 2.00a3.7. Recover the original version, ancestry panels, per-population MAF filters and merges before claiming parity. |
| [P024](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/) and [P250](https://pmc.ncbi.nlm.nih.gov/articles/PMC11390475/) | Reported step 10 in a 1,000 kb window and a physical 100 kb step in a 1 Mb window, respectively | Neither step fits the current PLINK 2 kb interface. Request the exact commands and software versions. Do not convert these steps to one variant. |

## Independent comparison

The [verifier](../../tools/literature/native_pruning/verify.py) generates synthetic founder calls and compares both complete ID lists in order against the [pinned Windows executables](../../tools/literature/native_pruning/versions.json). Use Python 3.11+ and supply each original executable by path. If installation is unavailable, skip the independent comparison. The native command only needs Java.

```sh
python tools/literature/native_pruning/verify.py --jar omicsmatic.jar --plink2 plink2-b1.2.exe --plink2 plink2-b1.6.exe --plink2 plink2-b2-dev.exe --out comparison.json
```

Each of 24 partitions matched all three builds. Cases cover the three compatible paper settings, ties, exact boundaries, missing calls, founder and variant masks, isolated variants and overlapping or disjoint count windows. On the synthetic 14,750-marker panel with 503 simulated founders, legacy retained 9,967 markers and backward retained 9,970. These counts validate the software comparison only. No study genotypes were used. The Java tests also check four archived PLINK 2 partitions against the [committed 91-marker panel](../../src/test/resources/org/jlinalg/genetics/plink-pruning/).
