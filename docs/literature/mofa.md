# Multi-omics factor analysis

[R026](https://doi.org/10.1038/s41586-024-08165-7) integrated paired measurements across experimental conditions. The [authors' Figure 3 script](https://github.com/vonMeyennLab/AT_memory/blob/5a96a81af74d04bd3c3a5655aed3476e9ac9c6f1/Rscripts/Epigenetics/1_MOFA/MultiOmicsFactorAnalysis.R) selects variable features separately for six assays. It fits a single MOFA model across all samples and adds condition and experiment labels for interpretation.

```sh
java -jar omicsmatic.jar mofa prepare --input vst.tsv --samples samples.tsv --out prepared
python -m pip install -r docs/literature/mofa/requirements.txt
java -jar omicsmatic.jar mofa fit --input vst.tsv --samples samples.tsv --python python --out fit
```

Use an isolated Python environment for the fit. The [tested dependency versions](mofa/requirements.txt) use Python 3.14. Preparation runs in Java and needs no Python. Both commands start from the same input files and write to a fresh output directory.

## Input and pairing

Use UTF-8, tab-separated tables with headers.

* `samples.tsv` has columns `sample`, `condition`, `experiment`. One row identifies each biological replicate. The order of this table defines the model's sample order.
* `vst.tsv` starts with `view` and `feature`, followed by exactly those sample IDs as columns. Reserve the names `view`, `feature` and `sd` for output fields. Each row gives a feature's variance-stabilized measurements. Supply at least two modalities. Feature IDs must be unique within each modality. Views follow first appearance. To use the study order, supply TRAP, ATAC, H3K4me3, H3K27me3, H3K27ac and H3K4me1.
* A missing replicate within a modality is literal `NA` across all its features. A sample must appear in at least one modality. Check all warnings about missing pairs. The command fails for partial missingness or unmatched samples.

Prepare values upstream with the appropriate assay-specific filtering and DESeq2 variance stabilization. In the authors' script, features need at least ten reads summed over samples. TRAP gene names also undergo annotation and filtering. The command expects the resulting matrices before feature ranking. It does not infer preprocessing choices from raw counts.

## Results and checks

Java ranks features by decreasing sample standard deviation across observed replicates within each view. Ties keep input order. The default retains up to 3,000 variable features per assay. Use `--top` to change this limit. Check `selected.tsv`, including `sd`, and the paired `samples.tsv` before interpretation. Constant rows are dropped with a warning.

The fit step calls [mofapy2 0.7.5](https://pypi.org/project/mofapy2/0.7.5/) with Gaussian views, five factors, view scaling and weighting, slow convergence and seed 42. Override the seed with `--seed`. Allow more time with `--timeout` in seconds. Five factors require more than five samples and at least five selected features in total.

For unspecified settings we used [MOFA2 defaults near publication](https://github.com/bioFAM/MOFA2/blob/12bde390fedf174731caa437e2b6239d0e90f67a/R/prepare_mofa.R) and the [R to Python interface](https://github.com/bioFAM/MOFA2/blob/12bde390fedf174731caa437e2b6239d0e90f67a/R/run_mofa.R). The single group is centered. Training uses single precision, automatic relevance determination on weights only, no spike-and-slab priors and up to 1,000 iterations. The paper's exact Python backend version is unknown.

* `scores.tsv` gives five factors per sample with the metadata. Condition and experiment are annotations and do not enter training.
* `weights.tsv` gives signed feature weights with original IDs by modality. `model.hdf5` stores the full model and input data. Its feature IDs carry a one-based view number and colon to distinguish repeated IDs across modalities. Protect it like the original inputs.
* `variance.tsv` reports percentages of variance explained per factor and jointly, by view. The joint value comes from the full fit. The factor columns follow the saved model's descending summed variance contributions. Latent factor signs can reverse between runs. Check the model before comparing scores across fits.

**Warnings.** Check `WARNINGS.md`, `provider.log`, `versions.txt` and convergence before drawing conclusions. A fit can reach the iteration limit without convergence. **SKIP3** means restore the input files or install the pinned requirements in the selected Python environment. **FAIL2** means inspect the diagnostic and fix pairing, values, feature counts, runtime or model errors. Retry with a new output directory.

## Verification

```sh
python docs/literature/mofa/verify.py --java JAVA_EXE --jar JAR_PATH --python PYTHON_EXE --work NEW_DIR --receipt NEW.json
```

Use executable paths for the verifier. It exercises reordered columns, overlapping feature IDs across six views, two missing replicates, 32 paired samples, the 3,000-feature cutoff, and skip and failure cases. A smaller fit capped at 58 features per view uses unequal view sizes. The comparator independently ranks numeric arrays and checks scores, loadings and variance percentages against the direct upstream posterior, using relative and absolute tolerances of 1e-6. The synthetic fixture uses unequal factor strengths and requires convergence within the paper-style iteration cap. During development the equal-strength, low-noise fixture reached the iteration cap. Its estimates still agreed with the direct provider, and the command reported a convergence warning. The numerical agreement alone cannot establish convergence. This test cannot establish the biological findings or reproduce the study's exact latent axes.
