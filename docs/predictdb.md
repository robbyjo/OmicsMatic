# Train and evaluate PredictDB expression models

Use `predictdb --method train-v7` to fit transcriptome prediction models with the original GTEx v7 elastic-net trainer. Use `predictdb --method imputability` to select models from deposited SQLite performance tables. The aortic-valve study used the training operation. The brain study used cross-validated model performance to select imputable genes across cell types in each ancestry. [Aortic-valve study](https://doi.org/10.1038/s41588-025-02417-6) · [Single-nucleus brain study](https://doi.org/10.1038/s41586-026-10836-6)

## Train an autosomal model

```sh
java -jar omicsmatic.jar predictdb --method train-v7 \
  --genotypes genotypes.tsv --expression expression.tsv --covariates covariates.tsv \
  --genes genes.tsv --variants variants.tsv --chromosome 18 --seed 40612 --out training
```

Supply tab-separated files. The expression, dosage and covariate matrices have sample IDs in the header after the identifier column, and one gene, variant or covariate per row. Dosages count ALT alleles. Use matching R-compatible sample IDs and variant IDs. The trainer aligns samples by their IDs.

- `genes.tsv` supplies `chr`, `gene_id`, `gene_name`, `gene_type` and the one-based strand-aware `tss`. The command selects protein-coding genes and constructs one-megabase windows on both sides of the TSS. The chosen reference build must match the variants.
- `variants.tsv` supplies `chr`, one-based `pos`, `varID`, `rsid_dbSNP150`, `ref_vcf` and `alt_vcf` for the selected chromosome. Genotype QC and imputation-quality filtering take place before this command. Supply the covariates needed for the cohort. The valve paper used age, sex, smoking status, 60 PEER factors and five ancestry PCs.
- The v7 trainer applies its 1% allele-frequency cutoff, removes strand-ambiguous SNPs, adjusts expression for covariates, and runs five outer folds and ten inner folds with elastic-net alpha 0.5. The required seed makes the original fold allocation reproducible with the same R and package versions.
- `results/models.tsv` contains every attempted gene and the original 24 summary fields. The full fitted weights, covariances, run size and package versions accompany it. `decisions.tsv` applies the original strict mean-correlation > 0.1 and Stouffer P < 0.05 thresholds. `model.db` contains the selected genes and weights for downstream PrediXcan-family tools. The v7 profile leaves the model's q-value field empty. [Original v7 training and filtering scripts](https://github.com/hakyimlab/PredictDB_Pipeline_GTEx_v7/tree/54dad648f93665d74d45fb6d21887b67e46ee6ff/model_training/scripts)

The authorized Linux host has the original training script in `~/.local/opt/omicsmatic/predictdb/54dad648/gtex_v7_nested_cv_elnet.R`. For another authorized system, obtain the pinned script from the authors and supply its path with `--training-script`. The SHA-256 is `feff22265fd7bdd286ecdd9d1b715595cbfa5978f82e5789a3e901d571b41ec1`. Install R with glmnet, dplyr, reshape2 and RSQLite. Use `--rscript` for an alternate R installation. The public repository provides usage instructions. Its redistribution terms remain unverified. Obtain the original script from the authors on each authorized host. [Pinned upstream script](https://github.com/hakyimlab/PredictDB_Pipeline_GTEx_v7/blob/54dad648f93665d74d45fb6d21887b67e46ee6ff/model_training/scripts/gtex_v7_nested_cv_elnet.R)

## Evaluate model performance by ancestry

```sh
java -jar omicsmatic.jar predictdb --method imputability \
  --models models.tsv --fdr within-ancestry --out brain-selection
```

The model list has three tab-separated columns headed `ancestry`, `model` and `database`. Use one row per model and resolve relative database paths beside the list. Each SQLite `extra` table supplies gene IDs, predictor counts, cross-validated R², raw P and deposited q. The Java reader supports both original SNP-count column spellings.

With `within-ancestry`, supply **all tested cell types and genes for each ancestry**. The command applies Benjamini–Hochberg to all reported P values in that ancestry before checking the SNP count or R². A subset defines a different correction family. With `deposited`, the command uses the q values already in each model. Both modes select R² ≥ 0.01, q ≤ 0.05, and at least one predictor. The detail table retains every input gene, its two q values and its decision. The count table gives the denominator and selected and unassessable counts per model. [PsychAD model deposit](https://doi.org/10.5281/zenodo.17435917)

## Validation and access limits

**Brain study — model selection differs from the published gene lists.** OmicsMatic evaluated 1,101,534 gene-model pairs across 94 deposited models. An independent R calculation agreed with every Java selection in both FDR modes. Ancestry-wide BH selected 219,410 pairs. Tables S7–S9 list 211,098 pairs, of which 211,080 appeared in the Java selection. Of the 8,330 additional Java selections, 8,250 belong to three oligodendrocyte precursor cell (OPC) models absent from the gene-level tables. Another 18 pairs appeared only in the publication. To check a specific result, look up its ancestry, model and gene ID in `paper-gene-comparison.tsv.gz`. Use the published tables when reporting the authors’ gene lists. [Study and supplements](https://doi.org/10.1038/s41586-026-10836-6) · [Comparison archive and restore commands](literature/predictdb/REFERENCE-GCS.json)

All 211,098 listed pairs had matching predictor counts. Their displayed q values agreed with the deposited per-model values to within 5 × 10⁻⁸, and 2,597 exceeded 0.05. Recomputing q across an ancestry uses a different set of tests. Protein-coding status also affects how the tables compare. For example, the European endothelial list has 422 entries, of which 392 are protein-coding, exactly the 392 reported in Table S4. Restricting the published lists to coding genes recovered the summary count for 25 of the 94 models. [Counts for each model](literature/predictdb/MODEL-COUNTS.tsv)

Figure 1b groups European-ancestry protein-coding genes by the cell-type hierarchy. The reconstruction applied that restriction after FDR adjustment and counted distinct genes within each level. The subclass count shows the largest difference. For category comparisons, `figure1b-comparison.tsv` records ties for highest R² separately. The original donor-level model fits remain open. Retraining requires paired PsychAD genotypes, expression and covariates. Consult the AD Knowledge Portal for access to the single-nucleus data. [Model deposit](https://doi.org/10.5281/zenodo.17435917) · [AD Knowledge Portal](https://doi.org/10.7303/9618136)

| EUR hierarchy level | Ancestry-wide BH | Published gene lists (S7–S9) | Published Figure 1b |
| --- | ---: | ---: | ---: |
| Class | 11,030 | 10,901 | 11,021 |
| Subclass | 9,679 | 9,670 | 11,052 |
| Pseudobulk (snBulk) | 8,966 | 8,959 | 8,959 |

On the public GEUVADIS control, OmicsMatic and a direct call to the original v7 trainer produced byte-identical model summaries, weights, covariances and sample/seed records for 445 matched donors. USP14 retained 29 predictors and THOC1 retained four. Independent calculation from the dosage matrix agreed for all 445 covariance entries, with maximum absolute difference 5.00 × 10⁻¹⁶. The control used 295 chromosome 18 variants and the two genes' deposited TSSs. Validation ran with R 4.6.2 and glmnet 5.0. The valve paper reports R 4.1. [GEUVADIS input release](https://github.com/broadinstitute/tensorqtl/tree/0c4db65a0cdc47f3b824ae530b89d270ef5e0096/example/data)

**The original aortic-valve training analysis requires approved cohort data.** The paper analyzed 484 valve donors. Its public Supplementary Table 9 lists 192 significant association results from 10,574 genes tested. Applying the paper’s additional colocalization threshold (PP4 > 0.75) recovers its 66 prioritized genes. The underlying valve RNA data are controlled under dbGaP accession phs003541.v1.p1, and individual Quebec cohort genotype data require approved access from the investigators. [Original cohort and access requirements](https://doi.org/10.1038/s41467-024-46639-4)

**Warnings and required actions.** Exit 3 records a skipped analysis. Supply the missing upstream script, R package or SQLite runtime named in `WARNINGS.md` or `training.log`, then rerun into a new output directory. Exit 2 reports malformed inputs, a changed source, or a failed run. Check identifiers, paths and the recorded diagnostic. A successful analysis with incomplete performance values preserves those rows as `unassessable`. A training run with zero qualifying models preserves the full training summaries and a prominent warning.

## Replay the public comparisons

Restore the reference objects into a fresh directory using the generation-pinned commands. [Reference recovery](literature/predictdb/REFERENCE-GCS.json) Install PLINK 2, Python with openpyxl, and R with data.table and jsonlite in addition to the training packages. Run the study script with the packaged JAR as its first argument. Its optional second argument selects the original training script. The replay checks the Zenodo archive against its DOI checksum and checks each SQLite member while extracting it. Both FDR modes are compared independently with R, and each gene-level result is reconciled with the published tables. [Study replay](../tools/literature/predictdb_study.sh)
