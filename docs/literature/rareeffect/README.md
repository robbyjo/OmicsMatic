# RareEffect rare coding-variant analysis

RareEffect estimates gene heritability and variant effects, then uses those effects to score individuals. Nam and colleagues applied it to 100 UK Biobank traits. OmicsMatic provides native Java preparation, fitting, scoring and summary-table review, plus adapters to the authors' archived SAIGE runtime. [Study](https://doi.org/10.1038/s41588-026-02705-9) · [Publication release](https://doi.org/10.5281/zenodo.20933696)

| Command | Inputs and results |
| --- | --- |
| `rareeffect prepare` | Builds an allele-oriented dosage matrix and annotation map from ALT-first PLINK data and a gene group file. |
| `rareeffect fit` | Uses prepared dosages and a matched quantitative or binary null to estimate group heritability, variant effects and prediction error variance. |
| `rareeffect score` | Produces each target sample's total score and three annotation-specific contributions. |
| `rareeffect summary` | Joins the four deposited tables by trait type, phenotype and gene, retaining the sign and checking the components. |
| `rareeffect original`, `rareeffect original-score` | Run the publication release with PLINK inputs and either a SAIGE step-one null model or fitted effects. |

The public deposit contains 3,034 trait–gene estimates and 407,378 effect estimates. The native summary retains the authors' phenotype codes and signs. For every gene–trait record, the sum of the three unsigned components matched the magnitude of the signed total within 1e−10. An independent LDLR comparison checked 40,954 sample-by-variant dosages across 445 GEUVADIS donors and 2,504 1000 Genomes participants at two MAC thresholds. [Dataset](https://doi.org/10.5281/zenodo.20935280) · [Comparison results](NATIVE-COMPARISON.json)

**Interpreting scores.** The deposited beta column omits its effect-allele designation. Applying it to another cohort assumes that beta is per ALT allele, following the archived scoring engine. The 1000 Genomes APOC3 comparison tests score calculation on measured genotypes. UK Biobank participant-level inputs and held-out scores require controlled access. [Native inputs and scoring](NATIVE.md) · [Model fitting](FIT.md) · [Study evidence](PAPERS.md)

**Archived PLINK reader warning.** The original SAIGE v1.5.2 reader can return the wrong genotypes if the analysis requests the first BIM marker after another marker. In the public APOC3 panel this changed five of 3,202 original scores. The adapter identifies this input order before fitting or scoring. Use the native command or regenerate an aligned BED/BIM/FAM trio with a real, unscored leading marker, then compare results. Reordering only the BIM corrupts the relationship between metadata and genotypes. [Original PLINK reader](https://github.com/saigegit/SAIGE/blob/365deeff9149fc2b5a66da8fa3799637bcb30af3/src/PLINK.cpp#L194-L221)

**If an analysis is skipped or fails**, read the warning in its output directory and terminal. Exit 3 names a missing input, insufficient sample overlap or unavailable original runtime. Supply the named prerequisite and rerun in a fresh output directory. Exit 2 supplies the input, numerical or runtime error. For dense fits that exceed the native memory limit, use the archived original runtime on a host with enough memory. [Original runtime](ORIGINAL.md)
