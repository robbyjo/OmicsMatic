# Adrenal bulk RNA-seq signature scoring with corto

The human adrenal atlas used `corto::ssgsea` to score four gene sets in 79 TCGA adrenocortical tumors and two cholesterol gene sets in 274 GTEx adrenal samples. The TCGA notebook used corto 1.2.2 and the GTEx notebook used 1.2.4. Both required at least two measured genes per set. OmicsMatic implements their unweighted scoring operation in Java. [Published study](https://www.nature.com/articles/s41588-026-02737-1) · [Original analysis notebooks](https://doi.org/10.5281/zenodo.20258071)

```sh
java -jar omicsmatic.jar signature-score --method corto-ssgsea \
  --matrix adrenal-expression.tsv.gz --gene-sets adrenal-signatures.gmt \
  --cohort-scale true --min-size 2 --out adrenal-scores
```

Supply a tab-separated expression matrix with one row per sample. The first column is `sample_id` and the remaining columns are measured gene identifiers. Plain text and gzip matrices are accepted. Each GMT row contains a set name, description and member identifiers separated by tabs. The GTEx analysis used versioned Ensembl identifiers and the TCGA comparison used gene symbols. [Study inputs and methods](literature/corto/SOURCE-ROLES.json)

By default the command centers and scales each gene across the supplied cohort. Supply all samples and the full measured gene background in the same run. Use `--cohort-scale false` to rank unscaled values. Within each sample, the algorithm averages ascending tied ranks and applies the standard normal quantile to each rank divided by the number of nonmissing ranks plus one. A set’s score is the sum of its matched normal scores divided by the square root of the number of matching feature rows. The default `--min-size 10` counts unique measured identifiers. Repeated GMT members count once. If the same identifier labels several expression columns, each matching column contributes to the score. [Original R comparison and controls](literature/corto/SCORING-CONTROLS.json)

`scores.tsv` follows input sample order and GMT set order. The original scaled R matrix loses the sample axis labels. The Java output records the supplied sample IDs in that same order. `manifest.yaml` records inputs, output checksums and scoring options. [Packaged implementation and tests](literature/corto/JAVA-QUALIFICATION.json)

## Warnings and required actions

- **No surviving set or incompatible dimensions.** The command exits 2 and records the reason in `WARNINGS.md`. Check the identifiers, matrix orientation and set-size threshold. Supply at least two genes. For a single sample, choose `--cohort-scale false` if unscaled scores answer the intended question. Rerun in a new directory.
- **Incomplete gene coverage or missing ranks.** Check `coverage.tsv` and `unmatched.tsv` for dropped sets and missing members. A missing rank contributes zero while the matched feature stays in the set denominator. Constant genes can produce missing ranks after scaling. A set retained with zero matches at `--min-size 0` yields `NaN`. [Missing-data controls](literature/corto/SCORING-CONTROLS.json)
- **Other scoring methods in the corpus.** Three reviewed papers used UCell and four used GSVA. The T-cell study specified the Poisson kernel in GSVA 1.40.1. Select the method named in the paper when reproducing its scores. [Paper-by-paper attributions](literature/corto/SOURCE-ROLES.json)

## Agreement with the adrenal study

**GTEx adrenal tissue.** All 274 samples from 268 donors were retained, along with all 63,856 measured feature rows. The two cholesterol signatures matched 26 obtaining and 18 consumption features. Java reproduced all 548 regenerated scores from both original corto releases within 8.89 × 10⁻¹⁶. Each of the three calculations also matched all 29 values displayed by the notebook, including the score correlation of 0.6382706. The notebook analyzed 106 female and 168 male samples. Those counts include repeated samples from five donors. [GTEx comparisons](literature/corto/GTEX-STUDY.json) · [Reference generations and restore instructions](literature/corto/GTEX-REFERENCES-GCS.json)

**TCGA adrenocortical tumors.** The public matrix contains 20,530 genes and 79 tumors. It matched 203 of 232 progenitor markers, 933 of 1,042 cell-cycle genes, 23 of 25 cholesterol-obtaining genes and all 13 cholesterol-consumption genes recovered from the authors’ notebooks and R data. Each expression scale produced 316 scores. Across both original corto releases, the largest Java–R difference was 5.86 × 10⁻¹⁴ on the supplied UCSC Xena log scale and 5.51 × 10⁻¹⁴ after inverting that scale. [Tumor score comparisons](literature/corto/TCGA-COMPARISON.json) · [Source inputs](literature/corto/TCGA-PREPARATION.json) · [Archived tumor score tables](literature/corto/TCGA-RESULTS-GCS.json)

**The authors’ tumor expression intermediate remains unavailable.** Their reported cholesterol score correlation was 0.605909. The two public matrix reconstructions yielded 0.573579 and 0.532991. All five reported correlations have comparisons on both scales. Replaying the tumor figure requires the authors’ `TCGAdataSurv.rds` or its complete preprocessing history. [Original notebook and data provenance](literature/corto/TCGA-SOURCE-LOCK.json) · [Archived reference inputs](literature/corto/TCGA-REFERENCE-GCS.json)
