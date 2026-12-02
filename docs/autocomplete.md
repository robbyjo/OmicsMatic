# AutoComplete phenotype imputation

Use `autocomplete` to train the archived AutoComplete 1.0.0 autoencoder, fill missing numeric traits in a target cohort, or apply its fitted weights in Java. Training runs the authors’ Python and PyTorch implementation on CPU. Applying a fitted numeric model needs only the OmicsMatic JAR. [Method paper](https://doi.org/10.1038/s41588-023-01558-w) · [Authors’ software deposit, CC BY 4.0](https://doi.org/10.5281/zenodo.8243106) · [Matching source and demo](https://github.com/sriramlab/AutoComplete/tree/de78189c60a2bb6009727b67d0fcc0a45e08612c)

## Fit and predict

On Windows x64, use Python 3.11 or newer to install the archived sources and pinned CPU packages in a private directory. Select a new output directory for each analysis. Run these commands from the project checkout with the executable JAR on the indicated path.

```powershell
python tools/literature/install_autocomplete.py --allow-install --environment private/autocomplete --report private/install-report
java -jar build/cli/omicsmatic-0.4.1.jar autocomplete --runtime private/autocomplete --input train.csv --target heldout.csv --id-column ID --seed 17 --out heldout-results
```

Supply UTF-8 CSV with one row per participant, a unique string ID and one or more numeric traits. Use empty cells for missing measurements. Target and training files must have the same named traits. Target columns may be reordered. Omitting `--target` imputes the original training cohort. Outputs preserve the target’s row order, ID spelling, column order and observed values. The source release infers binary traits from exactly two observed values in the sampled fit data.

`results/draw-001/imputed.csv` contains the completed target matrix. Its sibling `model.omac` contains the numeric network, trait order and normalization learned on the training split. `training-loss.json` contains the authors’ batch loss history. `results/fit.json` records trait classifications, seeds, row counts and filled cells for every draw. The top-level manifest records options and file hashes.

To apply one of those models to another target cohort on any supported Java platform:

```powershell
java -jar build/cli/omicsmatic-0.4.1.jar autocomplete --model heldout-results/results/draw-001/model.omac --input second-cohort.csv --id-column ID --out second-results
```

## Multiple imputation for GWAS

```powershell
java -jar build/cli/omicsmatic-0.4.1.jar autocomplete --runtime private/autocomplete --input train.csv --target original-participants.csv --id-column ID --seed 0 --imputations 10 --out ten-draws
```

Each draw fits a separate network to participants sampled with replacement. Target rows stay fixed across draws. The first draw uses the supplied seed and each subsequent draw adds one. Run the same association model on each draw, align estimates and standard errors by variant, allele and trait, then pool the estimates and their variances with Rubin’s rules. The `mi-pool` command handles the pooling step. Each draw remains available for inspection.

The archived defaults include 200 epochs, batch size 2,048, copy-mask probability 0.3 and learning rate 0.1. This adapter defaults to one CPU thread and seed zero. The first 80% of fit rows train the network and the final 20% supply validation loss. `--train-fraction` controls this positional split. Set `--copy-mask`, `--epochs`, `--learning-rate`, `--batch-size`, `--depth`, `--encoding-ratio`, `--momentum` and `--threads` to match a chosen analysis. The method paper used different copy-mask settings across panels. The public simulated-data shell tutorial uses one epoch. [Study methods](https://doi.org/10.1038/s41588-023-01558-w) · [Tutorial](https://github.com/sriramlab/AutoComplete/blob/de78189c60a2bb6009727b67d0fcc0a45e08612c/tutorials/phenotype_demo.sh)

## Warnings and required actions

- **Binary scores can exceed one.** The archived implementation applies a sigmoid and then multiplies by the training standard deviation and adds the mean. Interpret these source-scale values as imputation scores. A calibrated probability analysis requires separate evaluation.
- **Training skipped, exit 3.** Read `WARNINGS.md` for the missing runtime or package. Run the private installer where permitted and pass its environment directory with `--runtime`. If installation is unavailable, skip training. An existing `.omac` model can still be applied in Java.
- **Analysis failed, exit 2.** Inspect `WARNINGS.md` and the last exception in `external.log` when present. Check trait names, unique participant IDs, finite values, training variance, split size and timeout. After correcting the cause, choose a new output directory. A failed draw prevents publication of the entire set of imputed matrices.

## Qualification and paper coverage

The packaged command was compared with a direct run of the authors’ archived release using their public simulated biobank. The comparison covers 200,000 fit rows and 100,000 held-out rows across 15 traits, with an independent native Java reapplication of the same fitted model. A separate 2,048-participant test compares ten bootstrap fits individually. The qualification includes the count and squared correlation for deliberately hidden observations in each trait. Where too few paired observations vary to calculate a correlation, the report uses a null. [Comparison results](literature/autocomplete/QUALIFICATION.json) · [Versioned reference objects and restore instructions](literature/autocomplete/REFERENCE-GCS.json)

Two papers used AutoComplete for imputation. The LTPI paper discussed AutoComplete and ran SoftImpute as its comparator. All three used SoftImpute. The toolbox also supports its study-specific ALS wrapper and penalty tuning. The qualification uses simulated phenotypes. The private study cohorts, GWAS results and paper-specific power claims have not been replicated. [SoftImpute command](softimpute.md) · [Depression phenome study](https://doi.org/10.1038/s41588-023-01559-9) · [AutoComplete study](https://doi.org/10.1038/s41588-023-01558-w) · [LTPI study](https://doi.org/10.1038/s41588-025-02370-4)
