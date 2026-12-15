# Regional selection scans with iSAFE

`isafe score` runs SAFE or iSAFE on phased haplotypes. To follow the Taiwan Biobank study's 800-kb window design, supply the focal coordinate even when that variant is absent. The manifest records the interval and whether a score exists at the focal position. [Study methods](https://doi.org/10.1016/j.ajhg.2026.07.002)

```sh
java -jar omicsmatic.jar isafe score --vcf population.vcf.gz --chrom 2 --center 136608646 --ancestral-fasta chr2.fa.gz --lead-ld true --out lct
java -jar omicsmatic.jar isafe score --hap region.hap --mode safe --out regional-safe
java -jar omicsmatic.jar isafe rank --scores published.csv --center 136608646 --out ranking
java -jar omicsmatic.jar isafe original --hap region.hap --isafe-dir /opt/iSAFE --python /opt/isafe-env/bin/python --out upstream
```

### Inputs

HAP input has no header. Each tab-delimited row contains a positive genomic position followed by a 0 or 1 for each haplotype. Zero denotes ancestral and one denotes derived. Supply sorted positions and the same number of haplotypes on every row. HAP selection retains rows whose position falls within the closed interval. For VCF, supply complete phased biallelic calls and an explicit interval or center. VCF selection retains any overlapping record, including a deletion that starts before the left boundary and extends into the interval. The result keeps its original POS. Indexed VCF supports regional reads. Unindexed VCF uses the same overlap test in a sequential scan. [BCFtools region and sample conventions](https://samtools.github.io/bcftools/bcftools.html)

Supply a single-chromosome ancestral FASTA beginning at base 1 to polarize SNPs. If REF and ALT are each one character and ALT matches the uppercase ancestral character, upstream flips all records at that coordinate together. This includes a literal N-to-N match. Unresolved positions retain their input encoding. Omitting the FASTA treats REF as ancestral and emits a warning.

The optional sample lists have two tab-separated columns, population and sample ID. Listed samples enter in file order. Without a list, the VCF header determines sample order and the default population labels are `target` and `nontarget`. A shared case/control VCF requires two disjoint lists. With separate VCFs, only records matching on chromosome, position, REF and ALT enter scoring. The native reader rejects repeated identical keys. Review any duplicates before scanning. The original can retain repeated rows in one VCF or multiply matches when joining two VCFs. At the default control rate of 0.1, outgroup haplotypes are added when the upstream frequency criterion is met. Use `--force-random true` with a control VCF to request sampling explicitly. Repeated draws count once. A frequency trigger that rounds to zero requested draws can proceed with cases alone. Native sampling defaults to NumPy-compatible seed zero and records the seed, draw count and distinct haplotype count. The upstream CLI leaves its seed unset.

### Scores, LD and ranks

The default integrated scan uses 300-site windows, a 150-site step, a minimum of 1,000 polymorphic sites and a 200,000 bp minimum span. Reported candidate frequencies must be strictly below 0.95. Use `--mode safe` for whole-region SAFE. Both modes check gaps before removing fixed sites. Review gaps larger than 10,000 bp before requesting `--ignore-gaps true`. [Upstream version 1.1.1](https://github.com/alek0991/iSAFE/tree/1df65e20ec6be0a53cc121f1bbebd7d4ccd204c7)

- `scores.tsv` reports position, score and derived allele frequency. SAFE also reports phi and kappa. Use `--output-psi true` for the integrated first-tier Psi matrix. Whole-region SAFE accepts this option and writes scores only.
- `--lead-ld true` writes phased-haplotype r² to `lead-ld.tsv` for every retained polymorphic marker. By default the earliest marker with the highest finite emitted score anchors the LD calculation. Use `--lead-pos POS` for a specific anchor.
- `isafe rank` reads comma- or tab-separated scores, including gzip. It ranks the whole table, preserves tied and undefined scores, and writes `ranked.tsv` and `scores.svg`. Published r² can supply plot colors.
- `isafe original --help` lists the required upstream modules, Python runtime and VCF prerequisites. **SKIP3** indicates a missing prerequisite. **FAIL2** indicates invalid input or an unsuccessful run. Read `WARNINGS.md`, correct the indicated problem and retry in a new output directory.
