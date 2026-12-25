# Omics and GWAS catalog, 25 December 2026, revision 5

Search **4,374 reported uses** across **250 papers**, **3,959 distinct paper–tool pairs** and **1,052 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P173 --id kinship2 --out p173-kinship
java -jar omicsmatic.jar omics-catalog search --paper P173 --id coxme --edition 2.2.18.1 --out p173-coxme
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r4 --out previous
```

**Check `skipped.tsv` and `WARNINGS.md` first.** Twenty labels affect 64 observations in 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Read the action for each skip. Use an eligible licensed installation where required. If a dependency cannot be installed or run, skip the affected analysis. Searching exports evidence and command suggestions without running the analyses.

## Generation Scotland phenotype adjustment

[P173, Methods section 2.7](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739919/#sec2.7) supplies [two observations](tool-uses.tsv#L4374-L4375) from body paragraph 12. The [review](review.json) counts XML `./body//p` paragraphs starting at one.

| Observation | Tool and article version | Reported operation |
| --- | --- | --- |
| 4,373 | kinship2 1.9.6 | Used maternal and paternal identifiers to derive the pedigree matrix for the family random effect. |
| 4,374 | coxme 2.2.18.1 | Used `lmekin` to adjust six metabolic traits for covariates and family relatedness before epigenome-wide association testing of the residuals. |

**Check the matrix scale and age formula.** The [authors’ script](https://github.com/marioni-group/Metabolic_trait/blob/bc694f9d813a461791debf852a8978178430ceb3/01_EWAS/01_Phenotype_investigation.R#L41-L50) doubles the autosomal kinship matrix. For a parent and child with unrelated, non-inbred founders, kinship is 0.25 and the additive relationship is 0.5. The Methods describe age and age squared. The [published models](https://github.com/marioni-group/Metabolic_trait/blob/bc694f9d813a461791debf852a8978178430ceb3/01_EWAS/01_Phenotype_investigation.R#L191-L339) use `age + age^2`, which includes age once under R formula rules. A separate numeric square requires `I(age^2)`. The script uses the natural logarithm of BMI.

Run `family-fit --help` and consult the [family model guide](../family-fit.md) before fitting. The catalog keeps the printed version for `--edition 2.2.18.1`. The [CRAN archive](https://cran.r-project.org/src/contrib/Archive/coxme/) lists that release as `2.2-18.1`. The Java operations cover pedigree construction and mixed-model adjustment. Cohort replication would require the original data.

The [previous edition](../catalog-20261225-r4/README.md), all 4,372 previous observation IDs and the 158 [supplementary citations](version-evidence.tsv) are unchanged. Eight version differences remain visible.

**Source correction for R038.** The publisher corrected [Extended Data Fig. 2b](https://doi.org/10.1038/s41586-026-11508-1) after the article was archived. Consult the corrected figure when comparing values. The original XML digest identifies the historical file.

## Coverage and verification

The [implementation table](implementation-status.tsv) covers 535 tested Java subsets and 404 tested adapters. A label may have both native and external operations. Check the operation, parameters and inputs in `tools.tsv` before applying it to a new dataset. Paper-specific reproduction requires additional validation.

Run these checks from the repository root. To verify both added uses, supply the XML file identified in [review.json](review.json) as `P173.xml` in the directory passed to the last command.

```sh
python tools/literature/roll_catalog.py --edition 20261225-r5
python tools/literature/test_catalog_window.py
python tools/literature/roll_catalog.py --edition 20261225-r5 --sources XML_DIRECTORY
```
