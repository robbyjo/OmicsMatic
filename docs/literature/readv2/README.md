# READv2 kinship from PLINK genotypes

Use `readv2 kinship` for native Java estimation of pairwise genetic relatedness from ancient or diploid human genotypes. Use `readv2 original` to run the bundled READ2.py from release 2.1.1 with its Python dependencies. Both commands read a SNP-major PLINK BED, BIM and FAM prefix and write the two upstream tables. [Authors’ release](https://github.com/GuntherLab/READv2/tree/73739bef65b3725315417e70ad8edf6aca21f7b3) · [Method paper](https://doi.org/10.1186/s13059-024-03350-3)

```sh
java -jar omicsmatic-0.4.1.jar readv2 kinship --bfile study/cohort --out cohort-kinship
java -jar omicsmatic-0.4.1.jar readv2 original --bfile study/cohort --out cohort-original
```

Provide a new output directory for each run. Set `--norm-method median|mean|max|value`, `--norm-value NUMBER`, `--window-size BP`, `--window-est` and `--2pow` as needed. The Shimao study normalized groups separately and reported 50 Mb blocks for its genome-wide analysis. Group membership and block size affect which relationships are called. [Shimao study](https://doi.org/10.1038/s41586-025-09799-x) · [Study results and settings](PAPERS.md)

| Output | Interpretation |
| --- | --- |
| `Read_Results.tsv` | Pair, relationship degree, threshold Z scores, mismatch, overlap, effective SNP count, first-degree subtype and kinship coefficient |
| `meansP0_AncientDNA_normalized_READv2` | Raw and normalized mismatch and their standard errors |
| `READ.pdf` | Raw mismatch and standard errors in increasing order for up to 1,000 candidate pairs. The native plot spaces axis labels automatically. Both tables identify every pair. |
| `pair-diagnostics.tsv` | Native record of pairs with heterozygous sites, no shared calls or zero mismatch |

**Interpreting the confidence interval.** READ2.py 2.1.1 writes an interval centered on normalized mismatch in the column labeled `KinshipCoefficient_95percCI[min,max]`. Kinship equals one minus normalized mismatch. Convert the printed limits `[low, high]` to `[1 − high, 1 − low]` for a kinship interval. The independent published cohort table supports this distinction. [Source and empirical comparison](SUBTYPE.md)

**If a run warns, fails or skips**, read `WARNINGS.md` and `analysis-status.json`. When the PLINK trio is missing, supply all three files with the same prefix. When the original Python environment is missing dependencies, configure the interpreter reported by the setup guide and retry the original command in a new directory. Native Java requires only the executable JAR. [Original setup](ORIGINAL.md) · [Native behavior and controls](NATIVE.md)

The primary-text review also identified nine previously unlisted tools. Across the fixed 250 papers, 13 directly observed uses now have paper, paragraph and version evidence where reported. [Additional software uses](ADDITIONAL-ROLES.json)
