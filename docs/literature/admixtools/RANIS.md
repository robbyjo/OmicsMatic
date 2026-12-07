# Ranis allele-sharing comparisons

The Ranis and Zlatý kůň study measured whether pairs of genomes share alleles more often with one comparator than another. The authors named qpDstat 755 in ADMIXTOOLS 5.1. OmicsMatic ran that component on the authors’ released genotype calls. All 28 f4 estimates agreed with an independent genotype calculation to the original program’s six printed decimal places. All 28 SNP counts agreed exactly. [Paper](https://doi.org/10.1038/s41586-024-08420-x) · [Original calls and conversion script](https://doi.org/10.17617/3.EGKV28) · [Numerical comparisons](P025-COMPARISON.json)

The source deposit contains 7,293,329 autosomal sites and 294 genotype columns. Every published quartet in Supplementary Table 4 sheets S4.8 and S4.9 was selected if all four biological identities could be matched unambiguously to a released genome. These 28 entries span seven genomes and include reversed comparisons. The workbook has 15 sheets, S4.1 through S4.15. Its publisher description counts 17. S4.10 through S4.15 report a separately described D-statistic analysis. [Publisher workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11839475.1/41586_2024_8420_MOESM6_ESM.xlsx) · [Quartet selection and independent calculation](../../../tools/literature/admixtools/ranis_quartets.py)

| Comparison with the printed paper values | Released marker set | Intersection with the public 1240K map |
|---|---:|---:|
| Quartets | 28 | 28 |
| Informative SNPs per quartet | 6,892,358–7,072,326 | 564,861–582,783 |
| Matching f4 directions | 28 | 26 |
| Matching decisions at absolute Z > 3 | 24 | 24 |
| Identical printed Z statistics | 0 | 0 |
| Median absolute difference in Z | 1.32 | 0.778 |

**The original paper estimates remain unreproduced.** The workbook reports 1,014,535–1,015,777 SNPs for the selected quartets. The deposited marker set excludes singletons. Restricting it to 600,730 hg19 positions with matching allele pairs still leaves different calls and marker coverage. Users comparing results should record both the number of contributing SNPs and the genotype panel. [Marker intersection](../../../tools/literature/admixtools/ranis_marker_sensitivity.py) · [AADR v62 marker map](https://github.com/poseidon-framework/aadr-archive/tree/7406a4162bbde48dbae41dc8e68381a30ce0116e/AADR_v62_1240K_Modern)

## Reproduce the comparison

With a Linux installation of ADMIXTOOLS 5.1, the OmicsMatic executable JAR, NumPy and openpyxl, run the following from a fresh working directory. Set `TOOLS` to the project’s `tools/literature/admixtools` directory and `BIN` to the directory containing the original executables. Set `JAR` to the OmicsMatic JAR and `AADR_BIM` to the v62 1240K marker file. Store the linked publisher workbook as `ranisbook.xlsx`.

```sh
python "$TOOLS/ranis_sources.py" --out ranis-release --record ranis-sources.json
python "$TOOLS/ranis_quartets.py" --release ranis-release --workbook ranisbook.xlsx --out selected
java -jar "$JAR" admixtools qpdstat-original --release 5.1 --runtime-dir "$BIN" \
    --geno selected/study.geno --snp ranis-release/all_ind.manifesto.no_sing.snp \
    --ind selected/study.ind --populations selected/quartets.txt --f4mode true --printsd true --out full
python "$TOOLS/ranis_marker_sensitivity.py" --panel "$AADR_BIM" \
    --source ranis-release/all_ind.manifesto.no_sing.snp --genotypes selected/study.geno --out shared
java -jar "$JAR" admixtools qpdstat-original --release 5.1 --runtime-dir "$BIN" \
    --geno shared/subset.geno --snp shared/subset.snp --ind selected/study.ind \
    --populations selected/quartets.txt --f4mode true --printsd true --out shared-run
python "$TOOLS/study_compare.py" --selection selected/selection.json --sources ranis-sources.json \
    --jar "$JAR" --run full_deposit full --run overlap_1240k shared-run --out comparison.json
```
