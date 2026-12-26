# Extract samples and markers from a PLINK BED panel

[Merge two panels or compare shared calls](plink-merge.md) with `plink-tools --task merge`. Use `--markers shared` to keep only sites observed in both BIM files.

Use `plink-tools --task subset` to write a new variant-major BED, BIM and FAM trio in Java. The input prefix must already identify three matching files. No PLINK installation is required.

## Export a pruned panel

```sh
java -jar omicsmatic.jar plink-tools --task subset --bfile cohort --genome-build GRCh38 --extract qc/prune.in --keep samples.txt --out selected
```

The result prefix is `selected/panel`. For a downstream command supply `--bfile selected/panel`. A pruning list limits markers only. Include the sample selection separately if the downstream analysis should use the same roster. See [native LD pruning](plink-native-pruning.md).

Choose one or more filters. Files are headerless and whitespace delimited. Gzip input lists are supported.

| Option | Fields | Effect |
|---|---|---|
| `--extract` | One variant ID per line | Select the intersection with the BIM. |
| `--exclude` | One variant ID per line | Drop matching variants. |
| `--keep` | FID and IID | Keep a sample only when both fields match. |
| `--remove` | FID and IID | Drop matching pairs. |
| `--exclude-range` | Chromosome, first base, last base and label | Drop every variant in the closed interval, including both endpoints. Use 1-based positions. |

Exclusions take precedence. The command preserves source sample order, marker order, all six FAM and BIM fields, the A1 and A2 orientation, and all two-bit calls including missing values. It copies selected BED rows directly when all samples remain and repacks retained calls in FAM order otherwise. The output has zero padding. Overlapping ranges count once. Range filtering requires human autosomes 1 through 22 throughout the panel. The prefix `chr` is accepted. Provide the actual build, GRCh37 or GRCh38. This is a declaration and performs no coordinate conversion.

## Example with included and excluded markers

From the repository root, save the following sample IDs as `samples.txt`.

```text
F4 I7
F1 I1
F2 I2
```

Save the following as `markers.txt`.

```text
V8
V2
V6
V7
```

Save `1 6000 7000 demo` in `exclude.txt`.

```sh
java -jar omicsmatic.jar plink-tools --task subset --bfile examples/plink-tools/pruning/known --genome-build GRCh37 --keep samples.txt --extract markers.txt --exclude-range exclude.txt --out demo
```

The synthetic example retains V2 and V8, in that order, and three samples in the original FAM order. Both middle positions are excluded. The example's build label is illustrative.

To check the pruning handoff on the same panel, run the following commands.

```sh
java -jar omicsmatic.jar plink-tools --task prune --engine native --bfile examples/plink-tools/pruning/known --window-unit variants --window-size 20 --step-size 5 --r2 0.2 --pair-order backward --out pruning
java -jar omicsmatic.jar plink-tools --task subset --bfile examples/plink-tools/pruning/known --genome-build GRCh37 --extract pruning/prune.in --out pruned
```

The panel contains 87 markers and all 128 samples. The genotype bytes and metadata matched PLINK 1.9 using the same list and `--keep-allele-order`.

## Inspect the result before reuse

**Keep the output private.** Genotypes, phenotypes, pedigree and identifiers are sensitive. A parent ID remains in the FAM even if that parent was removed. Recheck family membership before fitting models.

Read `selection.tsv` for the retained counts. The variant partition is outside the extraction list, excluded by ID, excluded by interval, then retained. `variants_in_ranges` also counts intersecting markers removed earlier. `unmatched.tsv` reports absent requests relative to the original source, including samples with the right IID in the wrong family.

**Review WARNINGS.md and stderr.** A partial intersection can succeed with unmatched IDs. Verify spelling, FID and IID, reference build and allele alignment before using the results. An ID match alone does not establish allele harmonization. An empty selection, duplicate ID selector, repeated BIM match for a requested ID, invalid interval or malformed panel fails with exit 2. Restore missing files on exit 3. In either case retry in a new directory. Failed analyses leave no usable trio. Input hashes and build declarations are recorded in the session manifest.

## Study scope

- [P240](https://doi.org/10.1016/j.ajhg.2026.02.011) reports a PLINK 1.9 intersection of 4,868 markers representing 5,411 associations. Supply a deduplicated marker list. Preserve the separate association table when a SNP maps to multiple phecodes. Exact original flags and the ATLAS panel were unavailable.
- [P184](https://doi.org/10.1016/j.ajhg.2026.06.003) used a chromosome 6 HLA exclusion on GRCh38. The matching range line is `6 28510121 33480577 HLA`. The study also applied missingness, 1000 Genomes reference frequency and LD filters. Those steps require separate inputs and checks.
- [P147](https://doi.org/10.1038/s41588-025-02370-4) reports 29–33 Mb on chromosome 6 during pre-GWAS QC. Verify the precise positions, build and upstream selection rules before using that interval.

## Independent checks

[Five synthetic comparisons](../../tools/literature/plink_subset/compare.py) exercise all four BED packing remainders, pedigree fields, missing calls, overlapping ranges and selectors. An independent bit projection and PLINK 2 matched 34,741 retained genotype slots. For this test, intervals are expanded separately to excluded IDs.

[Two public-data comparisons](../../tools/literature/plink_subset/chr22.py) use the [QTLtools 1.3.1 chromosome 22 example](https://github.com/qtltools/qtltools/blob/a9606ee736d8489e3ec54c8b8c92c32fecad3bd0/example_files/genotypes.chr22.vcf.gz). PLINK 2 converted this public 1000 Genomes Phase 3 example into 85,485 variants by 358 samples. PLINK 1.9 used `--keep-allele-order --exclude range` and PLINK 2 used `--exclude bed1`. Both matched Java for all 32,008,542 genotype slots across the two checks, including two exact endpoints and a combined sample and marker intersection. The checks overlap. They provide implementation evidence on a public panel and do not reproduce the three original cohorts. [Results](plink-subset/RESULTS.json) · [PLINK filters](https://www.cog-genomics.org/plink/1.9/filter)

Run the checks from the repository root with Python 3.11 or newer. Provide full paths to Java, the OmicsMatic jar, the two [pinned PLINK binaries](../../tools/literature/plink-runtime-lock.json) and the example VCF. Use new output directories.

```sh
python tools/literature/plink_subset/compare.py --java JAVA --jar JAR --plink2 PLINK2 --out synthetic
python tools/literature/plink_subset/chr22.py --java JAVA --jar JAR --plink1 PLINK1 --plink2 PLINK2 --vcf genotypes.chr22.vcf.gz --out public-check
```
