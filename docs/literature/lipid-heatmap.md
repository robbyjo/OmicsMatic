# Lipid effect heatmaps

[R034, Methods and Extended Data Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC10990933/) clusters loci by scaled lipid and apolipoprotein effects. Use one already selected variant per row. Obtain all effects from the same allele and trait scale. The caller supplies the selected SNPs and must apply any significance or locus selection before running.

```text
SNP	ApoB	IDL-P	S-LDL-P
rs1	-0.2	0.4	-0.3
rs2	0.5	0.1	0.2
```

```sh
java -jar omicsmatic.jar lipid-heatmap cluster --input betas.tsv --rscript Rscript --out run
```

The Java step orients each row toward increased ApoB and divides by that row's largest absolute beta across all supplied measures. The scaled matrix stays in input order. Review `maxima.tsv` for the denominator, sign reversals and all tied maxima. Asterisks mark these maxima on `heatmap.pdf`. `row-order.tsv` records the returned R row permutation, starting at the bottom of the image. Column order stays fixed.

The R provider uses gplots heatmap.2 with Euclidean distances, complete linkage and default row reordering. The color ramp and device size are display choices. The article does not specify all clustering and graphics parameters. Changing the selected matrix changes the denominator and clustering.

## Validation and recovery

Run `verify.py` in the matching subdirectory with Python 3.11+, openpyxl and pypdf. Pass `--java`, `--jar`, `--rscript`, `--work NEW`, `--receipt NEW.json`, `--workbook` ([supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC10990933.1/41586_2024_7148_MOESM6_ESM.xlsx)) and `--archive` ([gplots 3.0.3](https://cran.r-project.org/src/contrib/Archive/gplots/gplots_3.0.3.tar.gz)). It compares every scaled value, the maxima and the exact row order for complete Table S5 variant and allele matches across ApoB, XS-VLDL-P, IDL-P and S-LDL-P. That table reports significant results only. No unreported association is set to zero.

**Scope warning.** The comparison covers a complete subset of the published table. The full 134-locus matrix is unavailable here. The installed provider was gplots 3.3.0. The archived 3.0.3 package calls a defunct function outside its heatmap code on R 4.6.1. The reference loads the unmodified 3.0.3 heatmap.2 source with gtools and the registered R dendrogram plotting method. The evaluated subset contains 16 SNPs and four traits.

**SKIP3** means restore the input or install gplots in the selected R library. **FAIL2** means inspect the diagnostic, check for duplicate IDs, zero ApoB, missing effects, incompatible R code or invalid output, then retry in a fresh directory. Review `WARNINGS.md` and any `provider.log` before interpreting the plot.
