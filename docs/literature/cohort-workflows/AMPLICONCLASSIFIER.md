# AmpliconClassifier for human tumor reconstructions

OmicsMatic starts with tumor breakpoint graphs and cycle decompositions. The six commands below cover the analyses documented in three catalog papers. The original classifiers and the Java commands have different input requirements. Use a new output directory for every run.

| Command after `java -jar omicsmatic.jar ampliconclassifier` | Purpose |
| --- | --- |
| `classify-original` | Run [AmpliconClassifier 0.4.11](https://github.com/AmpliconSuite/AmpliconClassifier/tree/f65fca00dca571e9b139999422428614c2009921) on reconstructed tumor amplicons and return feature calls and optional entropy. |
| `similarity-original` | Compare eligible amplicon pairs using the same Python release. |
| `similarity` | Calculate pair scores, calibrated P values and eligibility decisions in Java. |
| `complexity` | Calculate total, decomposition and segment entropy for a whole amplicon and optional named features in Java. |
| `junction-enrichment` | Compare repeat-overlapping junction counts on ecDNA and the pooled comparison classes. |
| `longitudinal` | Count transitions and assess same-class retention across collections. Distinguish pair counts from distinct amplicons. |

## Run a comparison

Use one assembly and chromosome naming convention throughout. The original commands take a tab-separated manifest with columns `sample`, `cycles`, `graph`. Supply one reconstructed amplicon per line, preserving the source filenames. The native similarity manifest has columns `amplicon`, `graph`. Supply the build-specific masks and the tagged calibration distribution. In these examples `AC` points to the pinned release directory, `REF` to its AmpliconArchitect data repository and `MASK` to the GRCh37 mask directory.

```sh
AC=/path/to/0.4.11
REF="$AC/data-repo"
MASK="$REF/GRCh37"
java -jar omicsmatic.jar ampliconclassifier classify-original --input amplicons.tsv --ref GRCh37 --data-repo "$REF" --script "$AC/amplicon_classifier.py" --python "$AC/bin/python" --report-complexity true --out calls
java -jar omicsmatic.jar ampliconclassifier similarity-original --input amplicons.tsv --ref GRCh37 --data-repo "$REF" --script "$AC/amplicon_similarity.py" --python "$AC/bin/python" --out original
java -jar omicsmatic.jar ampliconclassifier similarity --graphs graphs.tsv --low-complexity "$MASK/GRCh37_wgMapabilityExcludable.bed" --conserved "$MASK/conserved.gain5.bed" --background "$AC/resources/sorted_background_scores.txt" --out native
java -jar omicsmatic.jar ampliconclassifier complexity --graph tumor_amplicon1_graph.txt --cycles tumor_amplicon1_cycles.txt --low-complexity "$MASK/GRCh37_wgMapabilityExcludable.bed" --out entropy
```

Restrict the manifest to the specimens intended for a comparison. The similarity command can compare any eligible pair supplied. Original outputs include `stock/AC_amplicon_classification_profiles.tsv`, `stock/AC_feature_entropy.tsv` or `stock/AC_amplicon_similarity_scores.tsv`, depending on operation. Compare the score rows against `native/similarity.tsv`. For corrected cycles use the annotated cycle file and supply `--features` with tab-separated columns `feature`, `cycle`, `role`. Use one row per included or excluded cycle, with role `include` or `exclude`. Use cycle `.` and role `empty` for a feature with no member cycles.

**Warnings and actions**

- **Skipped (exit 3).** Restore the required Python interpreter, pinned program or build-specific annotations before retrying the original operation. Where installation is prohibited, leave the analysis skipped. The three missing-resource controls produced no stock output.
- **Failed (exit 2).** Check duplicate IDs, invalid thresholds and unsupported versions. Consult `WARNINGS.md` and `analysis-status.json` in the output directory when present. Retry only after correcting the problem.
- **No eligible pair.** A header-only original score table can be valid when no pair qualifies. Keep the exclusion decision separate from a score of zero or a nonsignificant result.
- **Version matters.** Native complexity defaults to 0.4.11. The `--entropy-version 0.4.13` option includes the logarithmic term of the last retained path. Record the chosen version with each result.

## Three catalog studies

### R005 · Longitudinal tumor analysis

[Kim et al.](https://doi.org/10.1038/s41588-024-01949-7) cited AmpliconClassifier 0.4.11 for classification, complexity and longitudinal similarity. The study identified shared amplicons at similarity P < 0.05. The [Figure 3a notebook](https://github.com/hoonbiolab/panecmanuscript2024/blob/a3c05758d4aaf617821477358351d39f4443abc2/python/figures_main/Fig3A.ipynb) records seven transition counts across 91 selected pairs. Of 36 pairs starting with ecDNA, 30 ended with ecDNA. Of 51 starting with chromosome-associated amplification (ChrAmp), 46 ended with ChrAmp. The input pair CSV was unavailable.

[Figure 3b](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549044.1/PMC11549044.1.pdf#page=5) counts distinct amplicons with a same-class match. A single amplicon can have several partners. The runner checks the published counts using Java and independent R regression and continuity-corrected chi-square calculations.

| Starting collection | ecDNA retained | ChrAmp retained | Odds ratio (R profile 95% interval) | Corrected P |
| --- | ---: | ---: | ---: | ---: |
| Earlier | 30/55 | 46/288 | 6.31 (3.42–11.80) | 8.54 × 10⁻¹⁰ |
| Later | 30/61 | 46/197 | 3.18 (1.74–5.82) | 0.000210 |

The [GLASS deposit](https://ampliconrepository.org/api/v1/projects/66e240e3b1ff50af56ec62a9/) supplies 140 specimens from 70 patients. Only 38 patients had reconstructions. Of 837 amplicons, [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549044.1/41588_2024_1949_MOESM3_ESM.xlsx) supplied 43 ecDNA and 246 ChrAmp labels. The remaining 548 were unreported. Native and original similarity matched the 22 direct score rows. Seventeen passed the cutoff, including 11 ecDNA-to-ecDNA and three ChrAmp-to-ChrAmp pairs. This subset cannot recover the full paper’s 153-patient cohort.

A separate version comparison covered all 837 GLASS and 202 [TCGA reconstructions](https://ampliconrepository.org/api/v1/projects/655bda68bba7c92509522479/) using raw and corrected cycles. The 0.4.11 calculations matched direct upstream results within 1.12 × 10⁻¹⁶ across the three entropy measures. Only 124 of 297 GLASS feature triples matched the deposit at tolerance 10⁻¹⁰. The [0.4.13 correction](https://github.com/AmpliconSuite/AmpliconClassifier/tree/2ace5ed232d7b841a137e6ba1b3f359c64c707c4) matched all 297 within 5 × 10⁻¹². The deposit records 0.4.12. Agreement alone cannot identify its exact historical revision.

### P011 · Repeat-overlapping junctions

[Billing et al.](https://doi.org/10.1038/s41586-026-11048-8) used previously classified human tumor reconstructions. Extended Data Figure 10e reports repeat overlap at 134 of 28,682 ecDNA breakpoints. The comparison classes (BFB, complex non-cyclic and linear) had 163 overlaps among 51,596 breakpoints. The continuity-corrected test reproduced P = 0.000892. This check starts from the published counts.

### P042 · Breast tumor example

The [Figure 4 analysis](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_4/focal_amplifications.R#L35-L55) reads classifier profiles and selects ecDNA-positive records. The [paper’s](https://doi.org/10.1038/s41586-025-09812-3) version 1.2 applies to AmpliconArchitect. The classifier version is unspecified. For the [ten public edges](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Example_data/df_ecdna.tsv), the companion `ampliconarchitect endpoint-bins` operation and independent R counts both yielded zero endpoints in the three highlighted windows. These ten tumors cannot establish the study’s 387 positives among 1,364 tumors. Recomputing that result requires the full tumor classification ledger.

## Reproduce the public checks

Use Linux, Java 21, Python 3.11 or newer with assertions enabled and Rscript on PATH. Install the unmodified 0.4.11 Python sources and compatible dependencies including SciPy, Matplotlib and intervaltree. The runner expects the interpreter at `$AC/bin/python` and the [AmpliconArchitect references](https://github.com/AmpliconSuite/AmpliconArchitect#installation) under `$AC/data-repo/GRCh37`, including `file_list.txt`, its masks and gene annotations. Keep the sample-level inputs and results in a private directory. Use paths without whitespace.

Create `study/refs` and save the following three files under the indicated names. The [runner](../../../tools/literature/cohort_workflows/ampliconclassifier_check.py) verifies the expected SHA-256 digests. The P042 check separately fetches the pinned public example and Figure 4 code.

| Save as | Public source |
| --- | --- |
| `GLASS.tar.gz` | [2024 GLASS reconstructions](https://ampliconrepository.org/api/v1/projects/66e240e3b1ff50af56ec62a9/download/) |
| `R005.xlsx` | [R005 Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549044.1/41588_2024_1949_MOESM3_ESM.xlsx) |
| `Fig3A.ipynb` | [Saved Figure 3a notebook](https://raw.githubusercontent.com/hoonbiolab/panecmanuscript2024/a3c05758d4aaf617821477358351d39f4443abc2/python/figures_main/Fig3A.ipynb) |

From the repository root, set `AC` as above and use a fresh study directory. The first command prepares figure counts and runs direct similarity. Keep the prepared paths fixed.

```sh
umask 077
python3 -B tools/literature/ampliconclassifier_study_prepare.py --runtime "$AC" --stage "$PWD/study"
python3 -B tools/literature/cohort_workflows/ampliconclassifier_check.py --runtime "$AC" --stage "$PWD/study" --jar omicsmatic.jar --out checked
```

Read `checked/comparison.json` for R005 retention, the 38 GLASS comparisons per implementation, P011 and P042 checks, five paired or single-amplicon controls and six diagnostic cases. The runner also checks 18 individual entropy values on two public reconstructions. The separate 1,039-reconstruction version comparison above used retained research archives and is outside this command.
