# DeepRiPe

OmicsMatic reads released human variant-binding predictions, runs the original DeepRiPe models on two published human variant panels, and reproduces the downstream calculations in the DeepRVAT and SpliTWAS studies. [DeepRVAT in Nature Genetics](https://doi.org/10.1038/s41588-024-01919-z) · [SpliTWAS in AJHG](https://doi.org/10.1016/j.ajhg.2024.06.001) · [Original DeepRiPe software](https://github.com/ohlerlab/DeepRiPe/tree/278402c27f74f57bdc82c4b57d8e6d49ede647e1)

| Command | Input | Output |
|---|---|---|
| `scores` | Released variant score tables, supported HDF5 and Parquet, or exported study or original-model scores | Source-ordered allele effects with variant, strand, model and RBP labels, optional RBP/region/allele filtering |
| `study-workbook` | Original SpliTWAS Table S3 workbook | Every CMC and BrainGVEX query score, reported signed and absolute differences, model-specific summaries and the overlap of reported significant RBPs |
| `feature-importance` | Split-level mean absolute SHAP values for all 34 DeepRVAT annotations | Within-split relative values, mean feature importance across splits, and the eight RBP-model contributions |
| `paired-disruption` | Explicitly matched case and control score pairs | Allelic disruptions, paired differences, positive rank sums and one-sided probabilities for each supplied draw |
| `panels` | Packaged study metadata | Available human observations and RBP model outputs. Selecting a panel also writes a usable `ids.tsv` |
| `predict-original` | A named panel, its pinned original runtime and an optional selection of its IDs | The original reference/alternate binding probabilities and signed differences |

## Read the SpliTWAS workbook

```sh
java -jar "$JAR" deepripe study-workbook --workbook P238-s3.xlsx --out splitwas
java -jar "$JAR" deepripe scores --scores splitwas/study-scores.tsv --rbp MTPAP --out mtpap
```

The workbook gives 27,264 CMC scores and 34,932 BrainGVEX scores. Each exon–variant observation has 142 model outputs for 98 distinct RBPs. The names of the model and the exon remain in the output when one genomic allele appears more than once. The workbook lists 13 significant CMC RBPs and 16 significant BrainGVEX RBPs. Twelve names occur in both lists. An unreported P value is recorded as missing. [Original study and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339621/) · [Restore the original workbook and other study inputs](STUDY-REFERENCES.json)

**Allele orientation matters.** The workbook delta is the reported `Alt_Score` minus `Ref_score`. Its magnitude is the disruption used in the paper. Independent checking against the original model and human reference separated the 438 exon–variant records into 174 observed changes, 83 unchanged inputs, and 181 for which the historical substitution falls outside the stated genomic allele pair. The workbook reader retains every released value. The forward prediction panel contains the 174 observed changes. Check the reference and strand before assigning a biological direction to a signed score. [Original-model comparison](ORIGINAL-COMPARISON.json)

The authors report 1,000 draws of controls matched on minor allele frequency and distance to the transcription start site. Table S3 supplies the query scores and significant P values. Recreating the historical paired tests requires the corresponding control identities and scores. To analyze a supplied matched dataset use `deepripe paired-disruption --pairs matched.tsv --out comparisons`. Its tab-separated columns are `cohort`, `model`, `rbp`, `draw`, `pair_id`, `case_variant`, `control_variant`, `case_ref_score`, `case_alt_score`, `control_ref_score` and `control_alt_score`. Pair IDs must be unique within each cohort, model, RBP and draw.

For each pair, the program calculates `abs(case_alt_score − case_ref_score) − abs(control_alt_score − control_ref_score)`. It omits incomplete pairs and zero differences from the rank calculation, retaining their rows in the output. Positive signed ranks test whether case disruptions are larger. The automatic method uses exact sign probabilities below 50 nonzero pairs and a tie-adjusted normal approximation with continuity correction for larger groups. Explicit `--method exact` supports up to 200 nonzero pairs per group. `--method asymptotic --continuity false` selects the uncorrected normal approximation. Five numerical control groups were checked against R using genuine MTPAP scores with declared illustrative pairings. [Independent R comparison](PAIRED-COMPARISON.json)

## Reproduce the DeepRVAT normalization

```sh
java -jar "$JAR" deepripe feature-importance --splits P154-splits.tsv --out importance
```

The recovery record gives the exact GCS command for the study’s 510-row input table. [Restore P154-splits.tsv](P154-SPLITS-GCS.json)

The input columns are `split`, `feature` and `score`. An optional `released_relative` column checks the recovered within-split values. Each split must contain all 34 original feature names. The study released 15 splits, giving 510 values. The command divides each feature score by the maximum in its split. For the quantitative figure it first averages each raw feature across all splits, then divides by the largest of the 34 means. The figure omits 11 binary consequence indicators after normalization. [Original released analysis](https://doi.org/10.5281/zenodo.12742896)

The eight DeepRiPe features describe six RBPs. QKI contributes three assay-specific features. The outputs quantify the contribution of these annotations to the fitted DeepRVAT model. The public software example has randomly generated data. The published split-level aggregate values provide a separate comparison from the authors’ analysis of the UK Biobank cohort. [Paper](https://doi.org/10.1038/s41588-024-01919-z) · [Released software](https://doi.org/10.5281/zenodo.12742874)

## Run original predictions

```sh
java -jar "$JAR" deepripe panels --panel original-mbnl1 --out mbnl1-panel
java -jar "$JAR" deepripe predict-original --runtime-dir "$DEEP_RIPE" \
  --panel original-mbnl1 --ids mbnl1-panel/ids.tsv --out mbnl1-original
java -jar "$JAR" deepripe scores --scores mbnl1-original/predictions.tsv --out mbnl1-scores
```

Use `p238` for the 174 observed changes and 142 RBP outputs. Omitting `--ids` selects the complete named panel. A selection file has a single `id` column populated from the chosen panel. `models.tsv` lists the RBP, model and original output-column index. The independently tested Linux runtime uses the historical TensorFlow and Keras versions and checks the original model-file hashes. [Install and restore the tested runtime](ORIGINAL.md) · [Original notebook and source](https://github.com/ohlerlab/DeepRiPe/tree/278402c27f74f57bdc82c4b57d8e6d49ede647e1) · [Native table and HDF5 formats](NATIVE-SCORES.md)

## Warnings and recovery

| Outcome | Action |
|---|---|
| **SKIP3 — required file or original runtime unavailable** | Read `WARNINGS.md`. Restore the named file from its recorded generation or install the pinned runtime where permitted. Retry with a new output directory when it is available. The native paper-table commands can run independently. |
| **FAIL2 — invalid data, incomplete feature axes, mismatched IDs, or original worker failure** | Inspect `WARNINGS.md` and `runtime.log` when present. Check the allele key, assay labels, complete feature denominator and model hashes, then use a new output directory. |
| **Completed with warnings** | Inspect affected data rows and their source orientation or missingness. A draw with zero eligible differences has no reported P value. In a score-only HDF5 release, a missing alternate probability remains unavailable. |

Existing output directories are protected. Each successful analysis records source hashes, validated output scope and any warnings. [Packaged commands and validation](BUILD.json) · [Original diagnostic tests](ORIGINAL-DIAGNOSTICS.json) · [Published paper and figure comparisons](STUDY-COMPARISON.json)
