# sfaira observation harmonization and HNOCA selection

[R020, the human neural organoid atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578878/) describes sfaira's development branch on 18 April 2023 and an additional manually curated age field. This Java command uses the [last dev commit found for that date](https://github.com/theislab/sfaira/tree/4d25ae5a5e5ae29b3e5834d680ea5968431daead) as a reference. The optional HNOCA profile applies the [authors’ atlas curation notebook](https://github.com/theislab/neural_organoid_atlas/blob/2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/Fig1_HNOCA_establishment/01_curate_atlas.ipynb) to supplied observation tables.

## Curate one or more datasets

```sh
java -jar omicsmatic.jar sfaira curate --datasets datasets.tsv --profile hnoca --out curated
```

The manifest is tab-separated. Paths are relative to the manifest unless absolute. Each ID must be unique and match the original full sfaira ID for study filters. Each TSV needs a unique nonblank `cell` per dataset. Put observations in the original order and supply all referenced columns.

```tsv
id	yaml	obs	loader
homosapiens_brain_2019_10x3v2_kantonsabina_001_d10_1038_s41586_019_1654_9	kanton.yaml	kanton.tsv	kanton
homosapiens_brain_2022_10x3v3_fleckjonassimon_001_d10_1038_s41586_022_05279_8	fleck.yaml	fleck.tsv	fleck
```

* **ready** accepts prepared metadata from other loaders, including `organoid_age_days` in the HNOCA profile. Keep manual annotations from the original dataset. Use separate YAML files for individual samples if settings vary.
* **kanton** derives the age from Stage and the cell type from cl_FullLineage with a cl_LineComp fallback. Include Sample and Line. Use the [Kanton schema and class maps](https://github.com/theislab/sfaira/tree/4d25ae5a5e5ae29b3e5834d680ea5968431daead/sfaira/data/dataloaders/loaders/d10_1038_s41586_019_1654_9).
* **fleck** derives age from the second underscore-separated sample field and combines lineage with stage_manual. Include line. Use the [Fleck schema and class maps](https://github.com/theislab/sfaira/tree/4d25ae5a5e5ae29b3e5834d680ea5968431daead/sfaira/data/dataloaders/loaders/d10_1038_s41586_022_05279_8).

Keep the YAML stem consistent with every adjacent `<stem>_<field>.tsv` class map. For example, renaming a loader to `kanton.yaml` requires `kanton_cell_type.tsv`, `kanton_cell_line.tsv`, `kanton_development_stage.tsv` and `kanton_sex.tsv`. Maps have source and target columns. The command emits symbols and original labels. Check the supplied maps and vocabulary against your ontology release. Without a map, input labels pass through unchanged. The command performs no automatic ontology lookup or term validation.

For a prepared table, a minimal YAML example follows. Other observation settings default to `unknown`. Use `--profile standard` to keep all supplied cells.

```yaml
dataset_wise:
  author: "Example, A"
  year: 2024
  doi_journal: "example"
dataset_or_observation_wise:
  bio_sample_obs_key: "donor*visit"
  tech_sample_obs_key: "lane"
  organism: "Homo sapiens"
  cell_type_obs_key: "cell_label"
```

## Verify joins and exclusions

* `observations.tsv` records the harmonized fields and original labels. New cell IDs use the dataset ID and one-based input ordinal **before** filtering. Join expression by dataset and original ID, then check the resulting order. As in sfaira, sample keys concatenate the dataset ID directly with the underscore-joined components. The notebook joins id, bio_sample and tech_sample with three hyphens.
* `datasets.tsv` records dataset selection. The HNOCA profile admits 27 DOI or placeholder values and excludes 23 specific dataset IDs. Journal DOI takes priority in the output. The notebook filters a supplied universe. Providing only part of it produces a subset.
* `excluded.tsv` lists individual rows removed from admitted datasets by the ordered genotype, treatment and early-time filters. The command rejects fractional or negative ages and missing mapped columns. Check exclusion counts before analyses. Expression processing, release 104 gene selection, raw data downloads and original cohort reconstruction are outside this metadata command.

**SKIP3** means a required file is missing. Restore the named input or skip that run. **FAIL2** means validation failed. Read the status, check row IDs, schema and selection, then rerun in a new directory. Inspect all warnings on exit 0.

## Reproduce the comparison

Use a Python environment with NumPy, pandas and PyYAML. Put the sfaira source checkout under `SOURCE/sf` and the pinned notebook at `SOURCE/curate.ipynb`. The [verifier](sfaira/verify.py) checks hashes before executing the original loader assignments, sfaira observation functions and notebook filters. It provides an in-memory DataFrame container and a fixed test vocabulary for the supplied symbol maps. It does not load counts or live ontology servers.

```sh
python -I -B docs/literature/sfaira/verify.py --java /path/to/java --jar omicsmatic.jar \
  --source SOURCE --out verification.json
```

Two synthetic sets use all seven original class maps, and a third tests composite batch keys and separate filters. All 162 observations passed standard curation. The HNOCA selection retained 120, dropped 42, and skipped 24 additional dataset records. Both comparisons cover all 36 output columns plus the row IDs.
