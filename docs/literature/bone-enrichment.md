# Bone study enrichment

Use this Java command for the two overrepresentation tests in [R016](https://pmc.ncbi.nlm.nih.gov/articles/PMC13364720/). Match identifiers and supply the study background explicitly. The command does not convert symbols, resolve orthologues or fetch a changing database.

```sh
java -jar omicsmatic.jar bone-enrichment ritan --queries markers.tsv --terms dysplasias.tsv --universe expressed.tsv --out study
java -jar omicsmatic.jar bone-enrichment ritan --family mgi --queries mgi.tsv --terms programs.tsv --universe expressed.tsv --out mgi
java -jar omicsmatic.jar bone-enrichment reactome --queries interactions.tsv --terms pathways.tsv --universe measured.tsv --out pathways
```

Provide UTF-8 tab-separated files. The queries table contains `group` and `gene`, with one row per unique pair. The terms table contains `term` and `gene`, with repeated memberships counted once. The universe contains unique `gene` values. Use accession strings without extra spaces. Preserve the original gene lists, annotation version and identifier mapping outside the output folder.

## How the tests differ

**RITAN.** Use standardized human Ensembl IDs. The [dysplasia script](https://github.com/ryacha83/Single-cell-RNA-seq-analysis-of-mouse-and-human-bone-and-genomic-analysis-of-eBMD/blob/22186cac04f528039fd4e8ba92bdb56f2b1ba364/06_Enrichment_MonogenicDysplasias.Rmd) customizes the RITAN calculation. It restricts queries and terms to the supplied background and assigns P = 1 to zero or one overlap. It applies the upper hypergeometric tail for two or more hits. All supplied terms contribute to the within-group Bonferroni correction. The dysplasia mode then corrects across groups for each term. Supply one tested family per invocation. The [MGI script](https://github.com/ryacha83/Single-cell-RNA-seq-analysis-of-mouse-and-human-bone-and-genomic-analysis-of-eBMD/blob/22186cac04f528039fd4e8ba92bdb56f2b1ba364/07_Enrichment_MGI.Rmd) uses the within-query correction. The command retains unrounded probabilities before notebook display formatting.

**ReactomePA.** Use mouse Entrez IDs for the [interaction analysis](https://github.com/ryacha83/Single-cell-RNA-seq-analysis-of-mouse-and-human-bone-and-genomic-analysis-of-eBMD/blob/22186cac04f528039fd4e8ba92bdb56f2b1ba364/08.3_CellPhoneDB_Analysis.Rmd#L289). The effective universe is the intersection of the supplied background and annotated genes. Candidate pathways are selected through mapped query IDs before background filtering. Keep pathways with 10 to 500 background genes. An annotated query gene outside the background still contributes to the draw count in this DOSE release. Check `unmatched.tsv` before interpretation.

The output uses the upper hypergeometric tail, within-group Bonferroni adjustment and Storey q-values at fixed lambda 0.05. `significant` requires raw and adjusted P ≤ 0.05 and q ≤ 0.05 when available. The upstream q-value routine cannot estimate a local density for a single test or a positive null fraction if every P is below 0.05. In these cases the missing q-value is flagged and only the P filters apply. This mode covers enrichment on a prepared mapping. Upstream interaction discovery and downstream pathway hierarchy plots are separate steps.

## Outputs and warnings

Read `groups.tsv` for effective draws and test counts. `results.tsv` keeps every tested term with its overlap, probabilities, fold enrichment and hit IDs. For RITAN, `p_final` is the family-adjusted value, and the Storey q-value column is inapplicable. For Reactome, `p_final` is the Bonferroni value. A group with no eligible terms has no result rows. Check `WARNINGS.md` and the group audit for empty groups, unmatched genes and unavailable q-values.

**SKIP3** means restore missing tables. **FAIL2** means correct invalid input or numerical problems. Check duplicates, identifier types, group sizes and backgrounds, then use fresh output.

## Independent comparisons

Run `bone-enrichment/verify.py --java JAVA --jar JAR --rscript RSCRIPT --source DIR --work NEW --receipt NEW.json` with Python 3.11+, openpyxl and R. In DIR, save the following files unchanged. The verifier checks every SHA-256 before sourcing any R.

* Use the dysplasia notebook linked above under its original filename and save the [study workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13364720.1/41588_2026_2640_MOESM4_ESM.xlsx) as `bone4.xlsx`.
* Use [Reactome release 89](https://download.reactome.org/89/NCBI2Reactome_All_Levels.txt) with its original filename. The [ReactomePA function](https://raw.githubusercontent.com/bioc/ReactomePA/ac50a3074f66f741302f8e8dc14d9f483b69a9c0/R/enrichPathway.R) is saved as `pathway.R`.
* From [DOSE](https://github.com/bioc/DOSE/tree/f2882c1bf60496619a3ff40b434ade673ee0c460/R), save 00-AllClasses.R as `classes.R`, build_Anno.R as `dbuild.R` and enricher_internal.R as `enricher.R`. From [qvalue](https://github.com/bioc/qvalue/tree/2cd25e85567f473046218669e55aa4de58d91580/R), use `qvalue.R`, `pi0est.R` and `lfdr.R`.

The reference runs the authors' modified enrichment function on Table 3a–c lists against Table 3d groups, with a union background for this comparison. It runs the original Bioconductor 3.19 functions with a local annotation loader and three controlled queries derived from mouse pathway memberships. These tests check the statistical calculations. They do not reconstruct the study’s exact measured-gene background, historical annotation snapshot or reported discoveries.
