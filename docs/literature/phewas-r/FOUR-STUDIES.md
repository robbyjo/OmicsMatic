# PheWAS diagnosis-code mapping and association studies

The current catalog includes five papers under this label. The original four-paper mapping audit predates the addition of R034. [Run adjusted binary and quantitative associations](../phewas-association.md) with prepared inputs. The archived qualification covers ordered diagnosis-to-phecode translation and hierarchy expansion for the original 0.99.6 release. [Source comparison](REFERENCE-MAPPING.json) · [Pinned mapping function](https://github.com/PheWAS/PheWAS/blob/e6a726dd4c5a5a3365e484254aa9fadfcb24c001/R/mapCodesToPhecodes.R)

| Paper | Reported use | Inputs needed to repeat the study |
|---|---|---|
| [P090](https://doi.org/10.1038/s41588-024-01952-y) | The authors mapped UK Biobank diagnoses to phecodes and fit covariate-adjusted logistic models for polygenic scores. | The exact mapping snapshot, participant diagnoses, score and covariate definitions. The paper reports Phecode Map 1.2 and dates the software to 2018-03-12. |
| [P141](https://doi.org/10.1038/s41588-026-02705-9) | The authors mapped ICD-10 diagnoses to binary disease phenotypes for rare-variant analyses. | The original ICD vocabulary, data release and case definitions. |
| [P147](https://doi.org/10.1038/s41588-025-02370-4) | The authors used PheCode Map 1.2 to generate 1,866 binary eMERGE-III phenotypes. | The exact ICD-9 and ICD-10 vocabulary labels, map release and participant records. The reported 1.2 identifies the map. |
| [P235](https://doi.org/10.1016/j.ajhg.2024.06.007) | The authors report converting ICD-10 to ICD-9, aggregating repeated EHR observations and testing mucin genotypes against conditions. Their threshold was two related codes. | The aggregation rule, event/time axis, genotype model, covariates and study diagnoses. |
| [R034](https://doi.org/10.1038/s41586-024-07148-y) | Curated UK Biobank phecodes were used as outcomes for Mendelian randomization. | The exact outcome definitions and instruments. This use does not establish a PheWAS regression run. |

## What the reference check establishes

The clinical-modification table contains 84,532 mappings for 81,815 distinct ICD9CM and ICD10CM vocabulary–code pairs. The international ICD10 table contains 9,505 mappings for 9,165 pairs. A code and its vocabulary identify a diagnosis. Treat both as strings so that trailing zeros and source vocabulary are preserved. The hierarchy is a separate 3,319-row table. [Released reference files](https://github.com/PheWAS/PheWAS/tree/e6a726dd4c5a5a3365e484254aa9fadfcb24c001/data)

An independent ordered join was compared with the authors’ unmodified function for every released code, with and without hierarchy expansion, and with and without duplicate removal. All eight comparisons agreed on row order and phecode. After hierarchy expansion, the clinical-modification data yielded 114,790 distinct rows or 132,448 rows with multiplicity retained. The international ICD10 data yielded 14,246 and 15,700 rows, respectively. An added unknown vocabulary–code pair produced no output in every case. [Ordered output hashes and counts](REFERENCE-MAPPING.json)

Run the comparison with `Rscript tools/literature/phewas_r/reference_mapping.R` using R with dplyr, digest and jsonlite. It checks the four upstream file hashes before evaluating the mapping function. For an offline run, set `PHEWAS_SOURCE_ROOT` to a checkout of the pinned release containing its `R/` and `data/` directories. The three map payloads can also be restored by exact GCS generation. [Reference generations and checksums](REFERENCES-GCS.json) · [Comparison code](../../../tools/literature/phewas_r/reference_mapping.R)

## Restore the original reference files

Run these commands from the project root to create a new local source directory. The final command checks the SHA-256 of the original R function and each restored map before running the comparison.

```sh
set -e
mkdir phewas-0.99.6-source
mkdir phewas-0.99.6-source/R phewas-0.99.6-source/data
curl --fail --location 'https://raw.githubusercontent.com/PheWAS/PheWAS/e6a726dd4c5a5a3365e484254aa9fadfcb24c001/R/mapCodesToPhecodes.R' -o phewas-0.99.6-source/R/mapCodesToPhecodes.R
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/phewas/0.99.6/data/phecode_map.rda#1796494473302049' phewas-0.99.6-source/data/phecode_map.rda
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/phewas/0.99.6/data/phecode_map_icd10.rda#1796494468470835' phewas-0.99.6-source/data/phecode_map_icd10.rda
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/phewas/0.99.6/data/phecode_rollup_map.rda#1796494474120240' phewas-0.99.6-source/data/phecode_rollup_map.rda
PHEWAS_SOURCE_ROOT=phewas-0.99.6-source Rscript tools/literature/phewas_r/reference_mapping.R
```

## Historical version and remaining implementation

The latest main-branch commit dated on or before 2018-03-12 identifies release 0.12-1 and gives 2018-03-09 in DESCRIPTION. Its distributed data use the earlier `phemap` format. The next recorded DESCRIPTION change on that branch was in May 2018. Recover the authors’ exact snapshot before claiming an exact P090 rerun. [March source](https://github.com/PheWAS/PheWAS/tree/00d9520cb07adc3f0b7733d2df6d7cfd60e57ea3) · [Next release-metadata change](https://github.com/PheWAS/PheWAS/commit/2fa801f4537a57f95e4d854b43ba2ef17d8c80eb)

The native Java command implements this release’s diagnosis-to-phecode mapping and hierarchy expansion. [Command and reference restoration](WORKFLOW.md) Phenotype construction additionally requires the minimum count, time-index aggregation, control exclusions, sex restrictions and population denominator. Association testing requires a declared outcome, covariates and genotype model. Participant-level study replication remains pending. [Original phenotype construction](https://github.com/PheWAS/PheWAS/blob/e6a726dd4c5a5a3365e484254aa9fadfcb24c001/R/createPhenotypes.R)
