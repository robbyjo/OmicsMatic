# Map diagnosis codes to phecodes in Java

`phewas map-codes` translates diagnosis events to phecodes using the PheWAS 0.99.6 mappings. The default clinical tables contain ICD9CM and ICD10CM. Choose the international table for ICD10. Diagnosis codes are strings. For example, `250`, `250.0` and `250.00` can identify different codes. [Original mapping function](https://github.com/PheWAS/PheWAS/blob/e6a726dd4c5a5a3365e484254aa9fadfcb24c001/R/mapCodesToPhecodes.R)

## Run a mapping

Restore the released reference tables into `phewas-reference` as described below. Set `JAR` to the OmicsMatic executable JAR. Supply a tab-separated event file with columns `vocabulary_id` and `code`. Additional fields such as subject, visit or input row are carried into the result. Keep case, punctuation and zeros intact. Gzip-compressed inputs use the `.gz` extension.

```sh
java -jar "$JAR" phewas map-codes --input diagnoses.tsv.gz \
  --reference phewas-reference --vocabulary clinical --out clinical-mapped

java -jar "$JAR" phewas map-codes --input icd10-events.tsv \
  --reference phewas-reference --vocabulary international \
  --rollup false --distinct false --out international-direct
```

The output directory must be new. `manifest.yaml` records the input hashes, row counts, empty direct phecodes and hierarchy omissions. `results/mapped.tsv` contains the metadata columns followed by `phecode`. `results/unmapped.tsv` counts omitted input rows by vocabulary and code. Keep a subject or event identifier when the identity of repeated observations matters.

Both `--rollup` and `--distinct` default to `true`. Roll-up emits the phecodes listed in the hierarchy for each direct match, in reference order. Distinct mode keeps the first occurrence of a complete metadata–phecode row, first after the direct mapping and again after expansion. Use `--distinct false` to preserve multiplicity. For a custom mapping, supply `--map FILE` with exactly the columns `vocabulary_id`, `code` and `phecode`. Supply `--rollup-map FILE` with columns `code` and `phecode_unrolled` when using a custom hierarchy.

## Restore the reference tables

To run with Java alone, copy the three generation-pinned TSVs into a new directory. These files total 1,939,717 bytes. OmicsMatic checks the content SHA-256 of each official table it uses. [GCS generations, sizes and checksums](TSV-REFERENCES-GCS.json)

```sh
mkdir phewas-reference
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/phewas/0.99.6/tsv-v1/phecode_map.tsv#1796496720765426' phewas-reference/
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/phewas/0.99.6/tsv-v1/phecode_map_icd10.tsv#1796496805002998' phewas-reference/
gcloud storage cp 'gs://fhs-data/joehanes/omicsmatic/references/phewas/0.99.6/tsv-v1/phecode_rollup_map.tsv#1796496953885775' phewas-reference/
```

Alternatively, restore the original R source and three R data files, then export the reference directory from the project root. The exporter requires R, dplyr, digest and jsonlite. It also writes public benchmark event tables and ordered expected results from the original function. [Original files and exact restore commands](FOUR-STUDIES.md) · [Reference exporter](../../../tools/literature/phewas_r/reference_mapping.R)

```sh
PHEWAS_SOURCE_ROOT="$PWD/phewas-0.99.6-source" \
  Rscript tools/literature/phewas_r/reference_mapping.R --export phewas-reference > reference-check.json
```

## Warnings and recovery

- **Missing input or reference, exit 3.** Read `WARNINGS.md` and restore the named file or select the intended vocabulary. Retry in a new output directory.
- **Invalid table or settings, exit 2.** Check the column names, row widths, code representations, reference choice and write permissions. Read the error message before retrying.
- **Some diagnoses have no mapping.** Read `results/unmapped.tsv`. Check the vocabulary label and source code before interpreting a count. A successful run can return zero mapped rows.
- **The international release has 139 mappings with an empty phecode.** Direct mapping preserves the empty value. Enabling roll-up drops those 139 mappings because the hierarchy has no entry for that value. Of the affected ICD10 diagnosis codes, 105 then have no output and 34 retain another phecode. The clinical-modification table has no missing hierarchy entries. Inspect the warning and rerun with `--rollup false` when you need all direct records.

## Association testing

[Run phewas associate](../phewas-association.md) once you have constructed eligible outcomes and a participant-level predictor table. Raw mapping rows alone are insufficient.

## What the four studies used

P090 dated its software to 12 March 2018 and named Phecode Map 1.2. P141 used diagnoses to define rare-variant phenotypes. P147 used PheCode Map 1.2 for eMERGE-III. P235 described an ICD-10 to ICD-9 conversion and a two-related-code case threshold. Reconstructing any participant-level association requires the corresponding historical vocabulary, diagnoses, case and control rules, eligibility and regression inputs. [Four study methods and sources](FOUR-STUDIES.md)

The packaged Java command matched the original R release on all 465,258 ordered output rows across eight combinations of vocabulary, hierarchy expansion and duplicate handling. The check included every released diagnosis code and one deliberately unmapped diagnosis per vocabulary. The clinical table retained all 81,815 input codes after roll-up. The international table retained 9,060 of 9,165. [Full Java and R comparison](NATIVE-COMPARISON.json) · [Executable and error controls](BUILD.json)
