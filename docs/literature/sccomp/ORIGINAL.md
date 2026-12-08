# Original sccomp model

`sccomp original` runs the GPL-3 Bioconductor 3.21 release of sccomp 2.0.0 with CmdStan. It calls `sccomp_estimate`, optionally calls `sccomp_remove_outliers` for the original two-stage refit, then calls `sccomp_test`. The comparison runtime used R 4.5.3, cmdstanr 0.9.0 and CmdStan 2.36.0. The stable release was available on April 15, 2025. P228 describes a sum-constrained beta-binomial model without recording its exact software version or invocation. [Bioconductor release](https://bioconductor.org/packages/3.21/bioc/html/sccomp.html) · [Original source](https://bioconductor.posit.co/packages/3.21/bioc/src/contrib/sccomp_2.0.0.tar.gz) · [Runtime record](ORIGINAL-RUNTIME.json)

## Fit and test

```bash
java -jar omicsmatic.jar sccomp original \
  --counts abundance.tsv --composition '~donor+condition' --variability '~1' \
  --method hmc --cores 2 --seed 719 --out fit
```

Use `--counts` with a long TSV or gzipped TSV containing `sample`, `cell_group`, `count`, and all formula covariates. Each sample needs one row for every group. Enter a zero for a measured absence. Include samples as biological replicates and encode pairing or batch in the design where supported by metadata. sccomp tests coefficients on the model's logit scale. It uses the R factor ordering from the input and formula. Verify the fitted coefficient name and reference level in `results.tsv`.

Use `--proportions` with the same identifiers and a numeric `proportion` column for the original continuous beta likelihood. Each sample's group proportions must sum to one within `sqrt(.Machine$double.eps)` (about 1.49 × 10⁻⁸). The caller preserves supplied proportions. In 2.0.0 the original fitting function replaces zeros with the smallest positive proportion when any zero is present. Exact ones reach the original model and can affect sampler initialization. Check `WARNINGS.md` and the private `caller.log` for boundary cases. A count file consisting entirely of zeros and ones triggers FAIL2 because the original package infers a continuous model from its maximum. Supply original sample-level cell counts to fit the count model.

The default fitting method is the original Pathfinder approximation. `--method hmc` requests Hamiltonian Monte Carlo and `--method variational` requests variational inference. The original code allocates HMC chains based on the requested precision, available cores and sampling cap. `--max-sampling-iterations` is an upstream cap rather than a per-chain draw count. The false-positive rate defaults to 0.05 and the tested absolute coefficient threshold defaults to 0.1. An empirical pH0 or FDR equal to zero means that all retained draws passed the directional test in this fit. Results depend on the number of draws.

## Read and restore the results

- `results.tsv` contains original scalar columns. The `c_` fields refer to composition and the `v_` fields to variability.
- `posterior-draws.tsv.gz` records the tested coefficients by cell group, parameter and global draw, with chain and iteration taken from the raw Stan draw object. The composition draw is `beta`; the variability draw is the negative of `alpha_normalised`, the sign convention in the original R test.
- `observations.tsv` preserves the source observation table. With `--remove-outliers true`, its `outlier`, `truncation_down` and `truncation_up` columns show which measured abundances were flagged. `fit-status.tsv` records the fitted likelihood and count of flagged observations.
- Original run CSVs and the R fit are under `original/`. The 2.0.0 R helper can lose chain labels, and CmdStan R objects retain fit-time file paths. The adapter keeps the raw files and a relative index so that saved fits can be reopened after a directory move.

```r
source("fit/original/restore.R")
model <- restore_sccomp("fit/original")
sccomp::sccomp_test(model, percent_false_positive = 5,
                    test_composition_above_logit_fold_change = 0.1)
```

**Check warnings before interpreting the output.** HMC divergences, maximum depth, low E-BFMI, high or missing R-hat, and Stan's invalid-proposal messages are surfaced when observed. A sporadic rejected proposal can occur during exploration. Examine its frequency alongside the chain diagnostics. Approximate fits report the method. A missing or incompatible sccomp runtime produces SKIP3 with restoration instructions. An unusable input, unreportable model or timeout produces FAIL2. Inspect the private log and retry in a new output directory after correcting the cause.

## Public mouse validation and published study methods

The public validation uses the mouse spleen FACS annotations from Tabula Muris. The source table contains 1,697 cells from six mice annotated as B cells, T cells or macrophages. Each animal supplies one biological replicate. The benchmark fits sex as a predictor of composition using the observed integer counts and, separately, their within-animal proportions. [Tabula Muris publication](https://doi.org/10.1038/s41586-018-0590-4) · [Versioned original annotation](https://github.com/czbiohub-sf/tabula-muris/blob/dedd8352d4348150e199162f966f7442976acdd3/00_data_ingest/03_tissue_annotation_csv/Spleen_facs_annotation.csv)

Both packaged mouse fits reproduced the direct original effect tables byte-for-byte and recovered the same results after relocation. All 126,000 raw values from the two final Stan fits agreed. The native posterior test reproduced all 90 reported statistics to within 8.89 × 10⁻¹⁶. The count fit included the original outlier refit. [Mouse validation and reference restoration](ORIGINAL-MOUSE.json) · [Mouse scientific archive](ORIGINAL-MOUSE-RETENTION.json)

Seventeen mouse-only controls checked prerequisite skips, design errors, abundance units, timeout recovery and boundary behavior. Direct and packaged HMC both failed to produce draws when an observation contained an exact unit proportion. A separate zero-proportion control completed and surfaced the original minimum-positive replacement. [Mouse diagnostic results](ORIGINAL-MOUSE-DIAGNOSTICS.json)

P228 describes testing the relative abundance of organoid cell classes with a sum-constrained beta-binomial model. P145 reports a group-effect analysis of neural cultures adjusted for experimental date. The public mouse validation exercises model behavior independently of these reported human-study results. [P228](https://doi.org/10.1016/j.ajhg.2025.07.020) · [P145](https://doi.org/10.1038/s41588-026-02709-5)

## Software restoration

The reference receipt contains the exact GCS generations, SHA-256 checksums and restoration commands for the released package, CmdStan, cmdstanr, instantiate and the explicit Linux dependency lock. Restore the lock and sccomp source archive. Run `original_runtime.py ROOT --mamba /path/to/micromamba --lock /path/to/linux-64.explicit` to recreate the user-owned environment and compile the three unmodified Stan programs. Select that environment with `--rscript PREFIX/bin/Rscript --cmdstan PREFIX/bin/cmdstan`. The optional `--r-library` selects an R library containing the pinned package. [Reference inventory](ORIGINAL-REFERENCES.json)
