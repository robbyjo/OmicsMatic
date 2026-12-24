# VCFtools population statistics

Use `vcftools` to estimate population differentiation (FST), nucleotide diversity (π) or linkage disequilibrium (LD), or to filter variants. Five operations run in Java. Four run a user-supplied VCFtools executable. Supply a new output directory for each analysis. All examples accept plain or gzip-compressed VCF input.

For UK Biobank array VCFs use [chromosomal sorting, BGZF and TBI](literature/array-sort.md) after coordinate conversion. That operation reads plain VCFs.

## Choose an operation

| Command | Analysis | Main output |
| --- | --- | --- |
| `fst-sites` | Per-site Weir–Cockerham FST between two populations | `fst.tsv` and `summary.tsv` |
| `fst-windows` | Weighted FST and mean site FST in genomic windows | `windows.tsv` and an input-wide `summary.tsv` |
| `pi-windows` | Windowed nucleotide diversity using the VCFtools 0.1.16 denominator | `windows.tsv` |
| `ld-pairs` | Dosage or phased-allele R² for pairs of named variants | `ld.tsv` |
| [`ld-screen`](literature/ld-screen.md) | Screen QTL and GWAS marker lists, keep direct overlaps separate and check reported pairs | `links.tsv`, `event-traits.tsv` and optional `reported.tsv` |
| `fst-original` | Original per-site or windowed FST | `result.weir.fst` or `result.windowed.weir.fst` |
| `pi-original` | Original per-site or windowed nucleotide diversity | `result.sites.pi` or `result.windowed.pi` |
| `filter-original` | Original allele-frequency and genotype-completeness filtering | `result.recode.vcf` |
| `ld-original` | Original genotype or phased-haplotype LD | `result.geno.ld` or `result.hap.ld` |

## Native calculations

Population and `--keep` files contain one exact VCF sample ID per line. Use disjoint population lists. For LD, supply a TSV with columns `ID1` and `ID2`. The variants in a pair must have distinct positions on the same chromosome and unique VCF IDs.

```sh
java -jar omicsmatic.jar vcftools fst-sites --input calls.vcf.gz --pop1 pop-a.txt --pop2 pop-b.txt --out sites
java -jar omicsmatic.jar vcftools fst-windows --input calls.vcf.gz --pop1 pop-a.txt --pop2 pop-b.txt --window 500000 --step 50000 --out differentiation
java -jar omicsmatic.jar vcftools pi-windows --input calls.vcf.gz --keep pop-a.txt --window 20000 --step 2000 --out diversity
java -jar omicsmatic.jar vcftools ld-pairs --input calls.vcf.gz --pairs pairs.tsv --mode genotype --out ld
```

**FST.** Supply biallelic diploid hard calls. A partially missing diploid contributes no genotype at that site. Negative FST values are retained. Weighted FST divides summed variance components. Mean FST averages the defined site estimates. `--min-sites` on the windowed command applies to the number of defined estimates in each window. The summary covers the entire input before the window filter.

**Nucleotide diversity.** Sort the VCF by chromosome and position. At each polymorphic site, the numerator counts ordered pairs of unequal called alleles, including multiple alternate alleles. A partially missing diploid contributes its observed allele. The denominator counts possible ordered pairs at polymorphic sites and uses the full selected chromosome count at the remaining base positions. This includes fixed reference and fixed alternate records, uncalled diploid records and positions absent from the VCF. The resulting denominator assumes that unlisted positions are callable. Account for that assumption when interpreting a sample with uneven coverage. The program reports occupied windows with `CHROM`, `BIN_START`, `BIN_END`, `N_VARIANTS` and `PI`. The native five-column output follows VCFtools 0.1.16. Original release 0.1.17 adds a monomorphic-position count.

Only selected samples determine whether a site is diploid. An omitted GT FORMAT field or trailing subfield is diploid missing. A haploid genotype or lone dot in a selected sample skips that site and records a warning. A polyploid or invalid GT fails with a diagnostic. The native command admits up to 23,170 selected individuals to keep the pinned original program’s signed integer denominator within range. Use `--keep` for a scientifically appropriate subset.

Both windowed commands use one-based, inclusive bounds anchored at position 1. The last reported window retains its nominal width even when its end exceeds the last observed position. Omitting the step, choosing a nonpositive step or specifying one larger than the window sets the effective step to the window width. [VCFtools window calculations](https://github.com/vcftools/vcftools/blob/v0.1.16/src/cpp/variant_file_output.cpp)

**LD.** Genotype mode correlates alternate-allele dosages across individuals. Haplotype mode correlates the alleles on corresponding phased chromosomes and requires consistent phase across each pair. Both modes use biallelic diploid calls and exclude individuals with a fully missing call at either site. Constant values or no comparable samples yield `NaN`.

## Original executable

Provide an installed executable and the intended release (0.1.13, 0.1.15, 0.1.16 or 0.1.17). The adapter checks its version banner. For 0.1.13, the authors’ historical SourceForge archive identifies itself as 0.1.13. The later GitHub tag with that name identifies itself as 0.1.14. The original output and upstream warnings retain the selected release’s behavior. [Official download archive](https://sourceforge.net/projects/vcftools/files/) · [VCFtools manual](https://vcftools.github.io/man_latest.html)

```sh
java -jar omicsmatic.jar vcftools fst-original --input calls.vcf.gz --pop1 pop-a.txt --pop2 pop-b.txt --window 20000 --step 2000 --executable /usr/bin/vcftools --runtime-version 0.1.16 --out original-fst
java -jar omicsmatic.jar vcftools pi-original --input calls.vcf.gz --keep pop-a.txt --executable /usr/bin/vcftools --runtime-version 0.1.16 --out original-pi
java -jar omicsmatic.jar vcftools filter-original --input calls.vcf.gz --maf 0.01 --max-missing 0.9 --executable /usr/bin/vcftools --runtime-version 0.1.16 --out filtered
java -jar omicsmatic.jar vcftools ld-original --input calls.vcf.gz --mode haplotype --ld-window-bp 50000 --executable /usr/bin/vcftools --runtime-version 0.1.16 --out original-ld
```

**SKIP3 (exit 3)** identifies an unavailable input or a missing or mismatched original runtime. Restore the named input or select an executable with the expected banner. **FAIL2 (exit 2)** identifies an invalid request, unsupported genotype, failed fit or failed original process. Read the terminal diagnostic and any `WARNINGS.md`, correct the problem, then use a fresh output directory. For an original LD failure, select a build demonstrated to calculate LD on a control panel. Some historical source builds terminated without LD rows while a distribution build of 0.1.16 completed the same analysis.
