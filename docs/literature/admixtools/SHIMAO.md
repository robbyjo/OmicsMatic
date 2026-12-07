# Shimao supplementary D statistics

The Shimao study used qpDstat 712 to test allele sharing among ancient populations, with Mbuti as the outgroup. OmicsMatic called that original component on the public study genotypes. For the 60 selected comparisons, the 14-person Mbuti panel reproduced the direction and the decision at absolute Z > 3 for every comparison. The median absolute difference from the printed Z statistic was 0.021. [Nature paper](https://doi.org/10.1038/s41586-025-09799-x) · [Full numerical comparison](P071-COMPARISON.json)

## Study design

We selected the entire Miaoliang row from each of Supplementary Table S10A and S10B wherever the other study groups could be identified in the authors’ released files. S10A uses D(Mbuti, Y; Zhoujiazhuang3, Miaoliang) and S10B uses D(Mbuti, Y; Shimao_HJGD3, Miaoliang). Each contributes 30 published numeric cells. The table reports Z scores. [Publisher workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12711557.1/41586_2025_9799_MOESM3_ESM.xlsx)

All 207 deposited IDs matched the kinship-label column in Table S1. The selected populations contain 143 study individuals in 32 genetic groups. Population assignment used the authors’ analysis-group column. Individuals marked only for kinship analysis or without an eligible group were omitted. All 1,233,013 markers matched the v62 1240K reference in order, ID, chromosome, coordinate and both alleles. The original 2017-06-12 source snapshot carries the four component versions named in the paper. Its date identifies the tested source revision. [Public genotype deposit](https://ngdc.cncb.ac.cn/omix/release/OMIX007494) · [AADR v62 population panel](https://github.com/poseidon-framework/aadr-archive/tree/7406a4162bbde48dbae41dc8e68381a30ce0116e/AADR_v62_1240K_Modern) · [Group and marker checks](../../../tools/literature/admixtools/shimao_quartets.py)

| Comparison with the authors’ 60 Z statistics | All 14 AADR Mbuti.DG | Three SGDP Mbuti.DG |
|---|---:|---:|
| Matching signs | 60 | 59 |
| Matching decisions at absolute Z > 3 | 60 | 58 |
| Equal at printed precision | 0 | 0 |
| Median absolute difference in Z | 0.021 | 0.071 |
| Maximum absolute difference in Z | 0.080 | 0.334 |
| Pearson correlation | 0.999829 | 0.996007 |
| Informative SNPs per quartet | 6,356–159,314 | 6,256–156,648 |

**Exact numerical replication remains open.** The paper identifies the outgroup as Mbuti without specifying the individuals for this table. Keep the outgroup definition alongside each reported result. Both checks use the released pseudo-haploid study calls and original genetic map. [Per-quartet output](P071-COMPARISON.json)

## Run the comparison

Set `TOOLS` to the project’s `tools/literature/admixtools` directory, `JAR` to the OmicsMatic JAR, `BIN` to the historical ADMIXTOOLS executable directory, and `AADR_PREFIX` to the v62 1240K Modern PLINK file prefix. Download the linked workbook as `shimaobook.xlsx`. The preparation script uses NumPy and openpyxl. The downloader verifies the final byte size and SHA-256 of each complete file. Use `--resume` to continue an interrupted download into the same directory.

```sh
python "$TOOLS/shimao_sources.py" --out shimao-data
python "$TOOLS/shimao_quartets.py" --omix shimao-data --book shimaobook.xlsx \
    --panel "$AADR_PREFIX" --out selected
for panel in study sgdp; do
    java -jar "$JAR" admixtools qpdstat-original --release 2017-06-12 --runtime-dir "$BIN" \
        --geno selected/study.geno --snp shimao-data/OMIX007494-03.snp \
        --ind "selected/$panel.ind" --populations selected/quartets.txt --printsd true --out "run-$panel"
done
python "$TOOLS/study_compare.py" --selection selected/selection.json --sources shimao-data/sources.json \
    --jar "$JAR" --run aadr_mbuti_dg_14 run-study --run sgdp_mbuti_3 run-sgdp --out comparison.json
```
