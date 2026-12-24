# Omics and GWAS tools in 250 papers

**24 December 2026 (UTC)** · [Papers](papers.tsv) · [How each tool was used](tool-uses.tsv) · [Implementation status](implementation-status.tsv) · [Version evidence](version-evidence.tsv) · [Skipped analyses and next steps](../toolbox-handover.md#skipped-analyses-for-24-december-2026)

[Classify prepared GraftM 0.14 placements](../graftm.md) with `graftm classify`. Supply classified placement JSON and a taxonomy table for assignments and counts. Use `graftm abundance` separately to examine published P054 nitrogen-cycle counts. Neither command searches raw reads, aligns sequences, builds marker packages or runs the placement engine. Full P054 reproduction remains pending.

[Check AutoDock Vina 1.1.2 for P006](../vina.md) with `vina p006 --inputs DIR --executable PATH --out NEW`. This independent software check uses one fixed pair, human TULP3 (O75386, v6) and lithocholic acid (CID 9903). The original preparation files and poses were unavailable. Skip this check if the runtime or inputs are missing.

[Pool binary SAIGE results across ancestries](../metal-saige.md) with `metal-native --saige p191`. Check the phenotype case count, second-allele frequency and excluded rows before interpreting the estimates.

[Run single-causal colocalization batches in Java](../coloc-signals.md#run-abf-batches-with-java-alone) with `coloc-signals --method abf --engine native`. Review incomplete groups before using maximum H4. SuSiE still requires R and signed LD.

This three-year window starts on 24 December 2023. It includes 102 Nature Genetics papers, 85 American Journal of Human Genetics papers and 63 Nature papers. The 4,357 recorded uses represent 3,945 distinct paper and tool pairs and 1,046 labels. Versions in the source tables are the reported versions. An empty version means the review did not establish one.

**933 labels have a tested operation.** There are 530 native Java subsets and 403 adapters for upstream tools. Check the operation, prerequisites and limits for your study. A tested subset does not establish that every use of the tool is available. Other records cover aliases, annotations, existing lookups, an existing adapter and general runtimes.

**20 labels are skipped across 64 uses in 52 papers.** Nine tools have no validated implementation, eight need project review and three were excluded. Check `skipped.tsv` and `WARNINGS.md` even when a search succeeds. A successful search only retrieves information. For analysis commands, exit 3 means supply the required inputs or eligible software. Exit 2 means review the error and correct the inputs or options. Retry in a new directory.

## Why P191 has a new entry

The [published methods](https://doi.org/10.1016/j.ajhg.2026.05.014) of Biji et al. distinguish three operations in the All of Us analysis.

1. Hail 0.2.130 converted eMERGE variant coordinates from GRCh37 to GRCh38.
2. [AoUPRS](https://github.com/AhmedMKhattab/AoUPRS) used whole-genome sequencing data to calculate six raw polygenic scores after removing relatives. The earlier summary mentioned the library inside the Hail description. This edition adds one observation for scoring. The paper does not identify an AoUPRS release.
3. [Calibration in Java](../prs-calibration.md) starts with those raw sums and the supplied ancestry PCs. The [authors’ notebook](https://github.com/asgarilab/SDoH-GeneticRisk-Biobank-MCA/blob/1067e192b0fb6182ec2f8f58bf1eb282e0090cfb/h_analysis_of_survey_data_and_regressions.ipynb) reads previously calculated results.

[Lift the six eMERGE models](../emerge-weights.md) from GRCh37 to GRCh38 for P191. Review excluded sites and indels before using the weights. The verified hypercholesterolemia model uses column 2 for the effect allele.

**[Calculate raw scores in Java](../aouprs.md)** with prepared GRCh38 weights and matching genotype rows. Choose the mode according to the original call representation. Review missing calls, multiallelic sites, repeated positions and coverage before calibration. Keep individual results private.

## Measuring intron retention in P193

[Park and Xing](https://doi.org/10.1016/j.ajhg.2025.10.002) used SIRI with Ensembl 87 to quantify intron retention in GTEx v8. They selected uniquely annotated U introns for irQTL analysis. In a separate analysis they used SIRI on merged replicates after STAR alignment. The study did not specify a SIRI version.

[Measure retention in Java](../siri.md) from local STAR BAM files. Confirm library orientation, read length and anchor settings. Check the raw counts and audit before using the U-only table. Apply the study's coverage, variability and exclusion rules separately.

[Fit the P193 intron retention model](../retention-qtl.md) on one tissue, check published PI and genotype pairs or review Zenodo summary archives. The native operation uses supplied covariates for sensitivity analyses. Review rejected records before interpreting leads.

[Screen QTL and GWAS marker lists](../ld-screen.md) for P193 with the native `vcftools ld-screen` command. The Table S2 comparison preserves grouped introns and separates direct marker overlaps from calculated LD.

## Splice-site scores in three studies

- [P175](https://doi.org/10.1016/j.ajhg.2026.07.002) included MaxEntScan in Ensembl VEP annotations of GRCh38 candidate variants.
- [P193](https://doi.org/10.1016/j.ajhg.2025.10.002) compared splice-site strengths across alleles, including rs2335521 in XAB2. SIRI measured intron retention separately.
- [P206](https://doi.org/10.1016/j.ajhg.2024.09.002) used MaxEntScan and SpliceAI through VEP. Applying splice evidence to APC variants required concordance between the predictors.

[Compare donor and acceptor scores in Java](../maxentscan.md) using separately supplied model files. Check strand and allele orientation. The standalone scores cover one part of the VEP workflows. They cannot establish a clinical classification.

## Search locally

Build with `gradlew.bat executableJar` on Windows or `./gradlew executableJar` on Linux. Use the resulting file under `build/cli` in place of `omicsmatic.jar`. Choose fresh output directories.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --paper P054 --id graftm --out graftm-catalog --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --paper P006 --id autodock --out vina-catalog --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --paper P191 --out p191 --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --paper P191 --id aouprs --out scoring --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --paper P193 --id siri --out retention --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --id maxentscan --out splice-scores --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --snapshot 20261223 --paper P191 --out previous --no-config --no-log
```

P191 has twelve observations here and eleven in the [previous edition](../catalog-20261223/README.md). P193 has ten here and eight previously. Use `--id` for a specific label. A text search for MaxEntScan also returns the earlier VEP and SpliceAI descriptions. A text search for AoUPRS can also match the Hail description. An older compatible JAR can load this edition with `--catalog docs/literature/catalog-20261224`.

## Verify the tables

The [review manifest](review.json) pins the previous tables and four XML sources. The P191 scoring description appears in body paragraph 14 of version 2. P193 describes SIRI in body paragraphs 6, 7 and 13 of version 1. The MaxEntScan evidence appears in P175 paragraph 12, P193 paragraphs 10 and 23, and P206 paragraph 12. The paper roster, prior observations and citations are unchanged. Two existing tools gained validated operations in this edition. The original uses and versions remain at observation 53 for AutoDock Vina (P006) and observation 677 for GraftM (P054).

From the repository root, run `python tools/literature/roll_catalog.py --edition 20261224`. For the source check, save [P175.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13504339.1/PMC13504339.1.xml), [P191.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13384252.2/PMC13384252.2.xml), [P193.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/PMC12808957.1.xml) and [P206.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11568752.1/PMC11568752.1.xml) under those names in one folder. Add `--sources` followed by that folder to check the four digests and the cited paragraphs. Run `python docs/literature/omics-catalog/verify.py --jar omicsmatic.jar --out check.json` to test the bundled catalog.
