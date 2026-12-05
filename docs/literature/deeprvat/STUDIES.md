# DeepRVAT in two UK Biobank studies

The authors publicly released association and prediction summaries for both studies. We reconciled P154’s 1,153 published discoveries with its genome-wide result files and recovered all five P141 prediction comparisons. **Participant-level scoring was skipped.** The published software example uses randomly generated data. Anyone seeking a participant-level replay needs authorized genotypes, correctly aligned trained-model annotations and the study-specific sample and phenotype inputs. [Software qualification](ORIGINAL-CONTROLS.md) · [Paper roles](SOURCE-ROLES.json) · [Input eligibility audit](STUDIES-ELIGIBILITY.json)

## P154 · Discovering gene–trait associations

DeepRVAT first learned a gene impairment score from rare variants and phenotypes in the UK Biobank 200K exome release. It used 161,822 unrelated participants of European ancestry for the principal analysis. The authors trained on 21 traits and tested additional traits. For remaining participants in the 470K release, the authors used six models per training fold across five folds and passed gene scores to REGENIE. Their all-ancestry analysis included 469,382 participants and tested 34 quantitative and 63 binary traits. [Article and Supplementary Table 9](https://www.nature.com/articles/s41588-024-01919-z) · [Authors’ analysis code](https://zenodo.org/records/12742896)

We applied the authors’ 12 relevant trait-name conversions from `phenotypes.R`, then joined results by trait and Ensembl gene ID and checked gene symbols and trait types. Each release cohort contains 1,744,448 rows, or 17,984 genes for each of 97 traits. Every released corrected P value agrees with the nominal P value multiplied by 17,984, with values above 1 retained. All 3,488,896 significance flags agree with the corrected P threshold of 0.05. [Released results](https://zenodo.org/records/12736824) · [Comparison and tolerances](STUDIES-COMPARISON.json)

| Check | Result |
|---|---:|
| All-ancestry significant associations | 1,153 |
| All-ancestry positive keys shared with Supplementary Table 9 | 1,153 of 1,153 |
| Traits with at least one all-ancestry discovery | 65 of 97 tested |
| Quantitative and binary discoveries | 1,065 and 88 |
| Binary discoveries classified by the authors as previously unknown | 43 of 88 |
| European-ancestry significant associations | 999 |
| Shared all-ancestry and European-ancestry positive keys | 937 |
| European-ancestry positives outside Supplementary Table 9 | 62 |
| Published nominal P and signed effect values matching the release | 4,612 of 4,612 |

The public CSV contains unconditional results for each ancestry cohort. Supplementary Table 9 additionally provides 1,142 conditional P value and signed-effect pairs, leaving 11 associations without that pair. The CSV cannot independently verify those conditional values. Recomputing REGENIE associations and refitting the phenotype models require the protected individual-level data. [Complete comparison](STUDIES-COMPARISON.json) · [Archived publication inputs](STUDIES-REFERENCES.json)

## P141 · Comparing prediction accuracy

RareEffect’s authors used DeepRVAT for gene discovery and averaged 30 pretrained models using 34 variant annotations. They estimated gene weights on 133,125 participants. Supplementary Note 2 describes three lipid traits and gives a common test set of 33,125. The Supplementary Table 5 legend separately reports a test-set intersection of 33,515. The paper gives both numbers and no reconciliation. Table 5 reports two further phenotypes, height and BMI. The denominators in the table below come directly from each full-sample row. [Article and Supplementary Table 5](https://www.nature.com/articles/s41588-026-02705-9) · [Supplementary Note 2 reference](P141-REFERENCE-GCS.json)

| Trait | Participants | Common PRS R² | DeepRVAT PRS R² | Common + DeepRVAT R² | RareEffect PRS R² | Common + RareEffect R² |
|---|---:|---:|---:|---:|---:|---:|
| HDL cholesterol | 29,370 | 0.1623 | 0.0063 | 0.1667 | 0.0214 | 0.1800 |
| LDL cholesterol | 31,868 | 0.1772 | 0.0161 | 0.1844 | 0.0340 | 0.1981 |
| Triglycerides | 31,903 | 0.1157 | 0.0058 | 0.1173 | 0.0129 | 0.1238 |
| Height | 33,443 | 0.1505 | 0.0036 | 0.1515 | 0.0083 | 0.1561 |
| Body mass index | 33,416 | 0.1338 | 0.0003 | 0.1339 | 0.0007 | 0.1343 |

We checked the 260 method-by-trait/group rows in all four method columns. The LDL extreme-group comparison takes each method’s composite R² among the top or bottom 0.5% ranked by that composite and subtracts the common-PRS R² of 0.6018 among those ranked by SBayesRC. This calculation recovers the paper’s RareEffect gain of 0.1066 and PrimateAI-3D gain of 0.0273. The corresponding DeepRVAT gain is 0.0258. Each ranking can select different people. [Computed checks against Supplementary Table 5](STUDIES-COMPARISON.json)

## Availability of observed scoring inputs

The frozen source archive contains 158 readable Parquet files and two empty test placeholders. Only the randomly generated example has all 34 trained feature names. It contains 46,004 records whose reference and alternate alleles are equal. Joining that example to real participants by genomic coordinate would not establish biological provenance. [Authors’ example documentation](https://deeprvat.readthedocs.io/en/latest/quickstart.html) · [Frozen source](https://zenodo.org/records/12742874) · [Released models](https://zenodo.org/records/12772611)

The released annotation-stage unit tests have up to 28 of the literal trained feature names. Their intermediate products have different schemas. We also checked the original small Ensembl VEP control’s single missense site in the public high-coverage 1000 Genomes panel. There are six reference sites in the surrounding 401-base interval and none at that coordinate. This check read site positions only. For a new observed cohort, the 34 features must include DeepSEA components calculated with the training standardization and projection. [Eligibility checks](STUDIES-ELIGIBILITY.json) · [Required preprocessing](https://deeprvat.readthedocs.io/en/latest/pretrained_models.html) · [Expanded reference panel](https://www.internationalgenome.org/data-portal/data-collection/30x-grch38)

## Reproduce the checks

Restore the original inputs using the generation-specific commands in [the public study reference receipt](STUDIES-REFERENCES.json). Restore the official source and pretrained model archives using [the software reference receipt](REFERENCES.json). The population comparison uses Python 3.11 or later. The eligibility check also uses PyArrow, PyYAML and bcftools with HTTPS support. The public release URLs and checksums are in the [reference script](../../../tools/literature/deeprvat/study_references.py).

```sh
python3 tools/literature/deeprvat/study_compare.py originals STUDIES-COMPARISON.json
python3 tools/literature/deeprvat/study_inputs.py deeprvat.zip pretrained_models.zip originals/*.tbi STUDIES-ELIGIBILITY.json
```
