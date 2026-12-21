# Partition a PLINK panel and check the R051 chromosome X analysis

Use `lava partition` to divide a single region into blocks using linkage disequilibrium (LD). Use `lava r051` to check the chromosome X intervals and count ratios from [Fu et al., AJHG (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256796/). Both commands use native Java. The independent implementation covers the study's [LAVA partitioning algorithm](https://github.com/cadeleeuw/lava-partitioning/tree/e27f438f82de9a1af5d6b11c725f72c3a1a381ff). Local heritability estimation is a separate analysis.

**Read `WARNINGS.md` before interpreting a ratio.** The complete file has 2,495 autosomal intervals. The article reports 2,479 after MHC exclusion. To apply known exclusions, supply your own list. The archived file alone does not identify the 16 omitted loci.

## Partition one region

Use a position-sorted, variant-major PLINK 1 BED with matching BIM and FAM files. Give the common prefix without an extension. All samples are used. Prepare separate files for regions with different sample sets or ploidy conventions. The program reads diploid BED codes directly and performs no sex-specific recoding.

Replace `omicsmatic.jar` with your executable JAR path and use a fresh output directory for every command. These examples use the [study panels](https://github.com/yufugen/DC_GWAS/tree/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/LD_partition/data) in `refs`. A 512 MiB Java heap was sufficient for each study run.

```sh
java -Xmx512m -jar omicsmatic.jar lava partition --ref-prefix refs/1000G_EUR_full_female_chrX --out nonpar --no-config
java -Xmx512m -jar omicsmatic.jar lava partition --ref-prefix refs/1000G.sex.combine.eur.PAR1 --out par1 --no-config
```

| Region | Samples | BIM rows | Retained | Interior cuts | Generated blocks |
| --- | ---: | ---: | ---: | ---: | ---: |
| Non-PAR | 263 | 532,407 | 259,809 | 70 | 71 |
| PAR1 | 489 | 13,848 | 13,848 | 3 | 4 |
| PAR2 | 489 | 686 | 686 | 0 | 0 |

**Expected skip for PAR2.** Run the following separately. It exits with code 3 and emits no block table. A region with no acceptable cut cannot establish the endpoints of a study-supplied block.

```sh
java -Xmx512m -jar omicsmatic.jar lava partition --ref-prefix refs/1000G.sex.combine.eur.PAR2 --out par2 --no-config
```

### How to interpret the cuts

The scan drops nonpositive positions, invariant calls and sites below the minor allele frequency threshold. Frequency uses called samples. The source convention centers allele 2 counts using the full sample count and sets missing standardized values to zero. Check missingness before applying this convention elsewhere. Both PAR panels use unknown FAM sex codes. Their sample composition follows the study labels.

The score at each possible cut averages squared correlations of pairs spanning it within the window. A rolling buffer holds standardized markers. Products and squared correlations use single precision, with double accumulation of the dot product. Values very slightly above one can occur from rounding. The algorithm considers the largest remaining segment first, excludes edge positions and favors central cuts near the minimum.

| Option | Default | Meaning |
| --- | ---: | --- |
| `--min-size` | 2500 | Edge margin in retained markers, at least 50. For the upstream default use 1000. |
| `--split-prop` | 0.1 | Also reserve this fraction of each segment, rounded up. Range 0 to 0.4. |
| `--window` | 200 | Maximum pair separation in retained markers, at least 1. |
| `--maf` | 0.01 | Frequency threshold from 0 to 0.4. Zero disables refinement. |
| `--margin` | 0.01 | Absolute score band for central preference, from 0 to 0.1. Zero selects the first minimum. |
| `--maximum` | 0.25 | Require a score strictly below this positive bound. |
| `--refine` | true | Search gaps between retained flanks with the frequency threshold removed. |
| `--metric` | false | Write `metrics.tsv` with the scores before recursive splitting. |

Check `panel.tsv` for parameters and counts. In `breaks.tsv`, rank zero marks endpoints. The two indices identify the zero-based retained and original row **before** a cut. Adjacent flanks use the midpoint rounded up. A refined gap uses the midpoint rounded down at the local minimum. The margin is an index convention. Exactly twice the margin can yield groups of margin plus one and margin minus one.

In `blocks.tsv`, each stop is the next position minus one, including the last BIM endpoint. The study's `size.filt` and `size.all` are index differences. Count physical overlaps separately. At least one size field differs from inclusive membership in 50 non-PAR blocks and two PAR1 blocks.

## Check all three panels together

Add `locdef.locfile.eur.complete.par1.par2` from the [archived results](https://github.com/yufugen/DC_GWAS/tree/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/LD_partition/res) to `refs`. Use the original build 37 panels and the complete ordered locus file.

```sh
java -Xmx512m -jar omicsmatic.jar lava r051 --nonpar refs/1000G_EUR_full_female_chrX --par1 refs/1000G.sex.combine.eur.PAR1 --par2 refs/1000G.sex.combine.eur.PAR2 --loci refs/locdef.locfile.eur.complete.par1.par2 --out joint --no-config
```

* `verified-X.tsv` checks every X endpoint and distinguishes 75 generated intervals from one supplied PAR2 interval (154,931,044–155,260,560). The PAR2 markers span 154,933,612–155,260,478.
* `influence.tsv` gives the block ratio φ for the complete file (76/2,495 ≈ 0.030461) and the article's MHC-excluded count (76/2,479 ≈ 0.030658). Append `--exclude FILE` for a third row using your own exclusions. Use a one-column TSV headed `LOC` with distinct autosomal IDs, leaving at least one autosomal locus.
* For males, females and the combined sample, predicted XI is 2φ, φ and 1.5φ under X=AA and φ/2, φ/4 and 3φ/8 under X=A. An observed heritability ratio requires separate estimates.

**Troubleshooting.** On SKIP3 check for missing panel files, too few retained markers or excessive LD. On FAIL2 correct the indicated setting, file format, ordering or endpoint mismatch and rerun with a fresh destination. Review the command's error stream and, where created, `analysis-status.json` and `WARNINGS.md`. Never treat a skipped region as a measured block.

## Reproduce the independent checks

Copy the nine panel files and all six comparison files listed in [study.py](../../tools/literature/lavapart/study.py) from the study's data and results directories into the same flat `refs` directory. Add the [article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/PMC12256796.1.xml) and [supplement mmc1.pdf](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256796.1/mmc1.pdf#page=45) with their original filenames. Use Python 3.11 or later with `pypdf==6.12.0` for this optional verification step.

```sh
python -B tools/literature/lavapart/verify.py --jar omicsmatic.jar --refs refs --out check
```

The verifier checks the input digests, independent genotype counts, both archived score fields at six significant digits, ranks, flanks, indices, intervals, Table S8 and the article text. It expects the PAR2 skip and includes missing-input and invalid-option controls. Inspect `check/comparison.json` for details.

**Supplement discrepancies.** Table S8's 22 autosomal lengths sum to 2,881,033,286 bp. The printed aggregate is 2,985,940,020 bp. Mean inclusive lengths from the archived intervals are 593,797 bp for the PARs and about 2,042,101 bp for X. Using the narrower PAR2 marker bounds reduces total length by 2,650 bp and recovers the printed means of 593,267 and 2,042,066 bp after rounding. This sensitivity check leaves the archived endpoints unchanged. The authors' length convention remains uncertain.
