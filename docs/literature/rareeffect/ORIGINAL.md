# Original RareEffect fitting and scoring

`rareeffect original` runs the archived SAIGE program for a single gene and either a quantitative or binary trait. It requires a PLINK 1 BED/BIM/FAM prefix, a SAIGE group file and the matching step-1 `modglmm` RDA. `rareeffect original-score` uses the archived PRS program to apply the fitted effects to a PLINK cohort. It retains the source's separate LoF, missense and synonymous scores and their sum.

The paper archive identifies commit `365deeff9149fc2b5a66da8fa3799637bcb30af3`. All 481 archived files matched the Git blobs for tag **v1.5.2**. The tag **1.5.2** points to a different commit and differs in both model fitting and scoring. The installed R package reports 1.5.2 in either case. The adapter therefore verifies the original script hashes and compares the installed function bodies and arguments to the published source before using an input. This qualification used R 4.6.2, and all 18 functions in the central model source matched. [Paper](https://www.nature.com/articles/s41588-026-02705-9) · [Zenodo 20933696](https://zenodo.org/records/20933696) · [Tagged source](https://github.com/saigegit/SAIGE/tree/v1.5.2) · [Source comparison](ORIGINAL-SOURCE.json) · [Runtime versions](ORIGINAL-RUNTIME.json)

## Running the two operations

```sh
java -jar omicsmatic.jar rareeffect original \
  --bfile cohort --groups genes.group --gene LDLR --chrom 19 \
  --null-model model.rda --trait quantitative --out ldlr-fit

java -jar omicsmatic.jar rareeffect original-score \
  --bfile target --groups genes.group --gene LDLR \
  --effects ldlr-fit/original/result_effect.txt --out ldlr-score
```

The defaults use a MAC threshold of 10, preserve all three annotation classes with the source's within-class ultra-rare collapse rule, and leave adaptive ridge disabled. Use `--mac-threshold`, `--collapse-lof`, `--collapse-mis`, `--collapse-syn` and `--adaptive-ridge` to change these choices. Scoring accepts an optional `--exclude-variants` file through the archive's `--commonVariantsToExclude` option. Keep marker identifiers and allele coding consistent across cohorts. The upstream standalone scoring table uses MarkerID and BETA and cannot infer strand or resolve allele swaps from those columns.

**First BIM marker warning.** In archived SAIGE v1.5.2 the PLINK reader skips seeking for zero-based marker index zero. If that marker occurs after another request in annotation order, its bytes may come from a different variant. This can change fitted effects, their uncertainties and gene variance estimates, or class and total scores. The adapter names the affected marker in `WARNINGS.md`. To obtain an independently checked result, use native RareEffect on validated genotypes or regenerate the aligned BED/BIM/FAM together with a genuine unscored leading marker and rerun. Preserve the original output for comparison. The separately checked public APOC3 analysis observed this issue in real scores. [Controlled ordering tests](ORIGINAL-CURSOR.json) · [APOC3 evidence](STUDY-APOC3.json)

The usual runtime root is `$HOME/.local/opt/omicsmatic/rareeffect/1.5.2`. Select another qualified installation with `--runtime-dir`, or specify its `--rscript`, `--r-library`, `--script` and `--source` paths. Use a fresh output directory. **Exit 3 means the analysis was skipped.** Restore the specified inputs or the paper-matched runtime, or select a gene represented in the group file and BIM. **Exit 2 means the analysis failed.** Review `WARNINGS.md` and the preflight or execution log in `diagnostics/`. Check the declared trait and chromosome against the null model and group. A successfully completed score can contain all zeros if the fitted identifiers do not match the target. Check its warnings and allele/marker coverage before interpreting it. [Diagnostic controls](ORIGINAL-DIAGNOSTICS.json)

## Scientific output

| File under `original/` | Interpretation |
| --- | --- |
| `result_effect.txt` | Variant or collapsed-class effect, standard error, allele counts and frequency. BETA is reported on Allele2. A pooled row has an `_UR` ID and source-defined missing allele and position fields. |
| `prediction-error-variance.tsv` | The square of the original printed standard error. Eight instrumented fits supplied 57 in-memory prediction-error variances. The maximum absolute difference was 5.83 × 10⁻¹⁶. |
| `result_h2.txt` | Variance contribution, signed contribution, adjusted variance parameter and number of fitted columns for each class and the combined gene. A pooled class counts as one fitted column. |
| `result_LDLR_score.txt` | For the example gene LDLR, one row per target participant, with three class scores and their sum. |

The source uses the minor-allele-coded fitted effects for gene direction. It weights by allele count across LoF effects when present and uses all classes when LoF is absent. It subsequently reverses a variant effect when necessary to report the ALT-allele coefficient. A controlled reorientation of rs21 reversed its coefficient, complemented its allele count and preserved the signed variance in both model families. [Unrounded and orientation checks](ORIGINAL-UNCERTAINTY.json)

## Scope of the comparisons

Direct and packaged runs covered both source-provided simulated null models and their original GENE1 group. Additional controlled inputs reused the example genotypes to assess all three classes, a reoriented retained allele, complete class collapse, adaptive ridge and the scoring exclusion option. The controlled annotation assignments exist solely to exercise those model branches.

The independent analyses used measured GEUVADIS LDLR expression in 445 participants and recorded sex as an autosomal binary control in 2,504 participants from 1000 Genomes. The expression fit retained one pooled component and returned 11 nonzero participant scores. The binary control retained six components and returned 79 nonzero scores. Both models used the original SAIGE step-1 program with common variants away from LDLR. The 399-SNP panel samples ten GRCh37 autosomal intervals across 2,504 public participants. Expression was adjusted for sex and population indicators and the binary control for population indicators. The regional panel and these two public endpoints qualify the model-fitting and scoring software. The study used a different cohort and phenotype set. Individual-level products and the fitted human null models are retained privately. [Full comparison](ORIGINAL-COMPARISON.json) · [Scientific retention](ORIGINAL-RETENTION.json)

Eleven paired profiles produced 33 byte-identical upstream tables, including 74 variant or collapsed-class effects, 44 variance rows and 11,949 individual score rows counted across runs. The same participants occur in multiple controlled runs. Six additional diagnostics cover missing input, absent gene, mismatched chromosome, mismatched trait, wrong source and unmatched scoring effects.

## Reproducing the checks

1. Restore the three public reference objects using the exact `gcloud storage cp` argument arrays in the reference receipt. They contain the paper software, 11 public build sources and the measured common-variant reference panel. Verify the downloaded sizes and SHA-256 values. Install into an empty build directory on Linux with the provided installer and the receipt's R dependencies. [Reference objects](ORIGINAL-REFERENCES.json) · [Installer](../../../tools/literature/rareeffect/original_install.sh)
2. Extract the paper ZIP into `WORK/source/SAIGE-main` and create `WORK/fixtures`, `WORK/exports` and `WORK/direct`. Recover the measured `expression/` and `binary/` input directories from the [fit reference manifest](FIT-REFERENCES.json) or the private scientific retention on the authorized host. Run `original_human_null.py WORK --input-root INPUTS` to regenerate the 399-SNP panel and both saved SAIGE models. Supply `--reference-panel RESTORED_PANEL` to use the verified reference VCF directly. Run `original_three_class.py WORK` and repeat with `--flip-retained`. [Human null models](../../../tools/literature/rareeffect/original_human_null.py) · [Three-class controls](../../../tools/literature/rareeffect/original_three_class.py)
3. Run `original_direct.py WORK --jar FINAL.jar` and `original_diagnostics.py WORK FINAL.jar`. The former runs the two unmodified source scripts directly and by way of the JAR with identical options. For the independent PEV check run `original_export_cases.py WORK` on the original, controlled and public human models, then `original_uncertainty.py WORK`. [Comparison driver](../../../tools/literature/rareeffect/original_direct.py) · [Diagnostics](../../../tools/literature/rareeffect/original_diagnostics.py) · [PEV capture](../../../tools/literature/rareeffect/original_export.R) · [PEV comparison](../../../tools/literature/rareeffect/original_uncertainty.py)
