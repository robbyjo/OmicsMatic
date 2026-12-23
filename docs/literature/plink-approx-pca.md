# Fit seeded approximate genetic principal components in Java

Use this command to fit ancestry covariates on a prepared PLINK BED fileset and optionally score held-out people. It reads autosomal biallelic diploid hard calls. The native run needs Java 17 or later. The [original PLINK route](../../examples/plink-tools/PCA.md) remains available.

**Before using the scores**, check the fitting roster, frequency reference, allele orientation, relatedness exclusions and LD pruning. Review `eigen-quality.tsv` for every retained component. A small residual measures agreement with the eigenvector equation. A different leading subspace can still pass that test. Compare independent seeds and, where feasible, [fit exact PCA](plink-genetic-pca.md). [PLINK 2](https://www.cog-genomics.org/plink/2.0/strat#pca) recommends the approximate algorithm for more than 5,000 samples. The small controls below exercise the calculation.

## Run a five-component example

From the repository root, run the following command with the built JAR. Choose a new output directory on every run.

```sh
java -jar build/cli/omicsmatic-0.4.1.jar plink-tools --task pca --engine native --algorithm approx --pca-weights plink2 --components 5 --seed 17 --maximum-relative-eigen-residual 0.01 --pca-missing mean --missing-genotypes allow --bfile examples/plink-tools/pca/known --samples examples/plink-tools/pca/samples-all.tsv --variants examples/plink-tools/pca/panel.txt --project-samples examples/plink-tools/pca/targets.tsv --genome-build unspecified --chromosome-scope autosomes --unresolved-alleles error --minimum-reference-calls 2 --out build/pca-approx-17 --no-config --no-log
```

* Supply a BED prefix with matching BIM and FAM files. List each original FAM pair exactly once in the tab-separated [sample table](../../examples/plink-tools/pca/samples-all.tsv). The columns are `fid`, `iid`, `fit` and `frequency_reference`. Mark each role `yes` or `no`. A projected person in the frequency reference contributes to the fit through the estimated frequencies.
* Supply one unique original BIM ID per line in [the marker list](../../examples/plink-tools/pca/panel.txt). Fitting follows BIM and FAM order. Select the genome build explicitly. Use `--missing-genotypes error` to reject missing calls or `allow` to center them at zero after mean imputation. The reference must supply sufficient calls and nonzero variance at every selected marker.
* Omit `--project-samples` for a fit alone. Otherwise give a two-column [target table](../../examples/plink-tools/pca/targets.tsv) with tab-separated `fid` and `iid`. Each pair must belong to the same fileset and be outside the fitting group. Keep individual-level tables private.

## Read the results and act on failures

| Result | What to check |
| --- | --- |
| Completed with warnings | Read `WARNINGS.md`, `sample-reference.tsv` and `variant-reference.tsv`. Check fitted and reference membership, missing calls and the seed in `manifest.yaml`. |
| Fitted components | `eigenvectors.tsv` and `eigenvalues.tsv` contain the retained PCs. `spectrum.tsv` describes the compressed problem. Do not use its sum as total genetic variance. |
| New scores | `projected.tsv` follows the requested target order. Check the observed count. Review partially imputed scores and omit unscored targets with no observations. Use `projection-weights.tsv` for scoring. PLINK-style `variant-weights.tsv` uses different scaling. |
| **FAIL2** | Check the first rejected marker, roles, rank, component count, resource limit or reported residual. For a residual failure review the panel, compare seeds or run exact PCA. Avoid relaxing the cutoff solely to get output. |
| **SKIP3** | Restore the missing input, check paths and retry in a new directory. For an upstream comparison, supply an intact sealed PLINK runtime. The native command runs independently. |

The native workflow writes the failure or skip to standard error, `WARNINGS.md` and `analysis-status.json`. No result TSVs are released on these failures.

## What the approximation computes

For M markers and N fitted people, let Z have rows of standardized first-BIM-allele counts. Each observed dosage is centered by 2p and divided by √(2p(1−p)), where p is the counted-allele frequency in the declared reference. Define G = ZᵀZ / M.

The [single-thread PLINK 2 start](https://github.com/chrchang/plink-ng/blob/1efd90f09cf43c6ec6eb44bb76a11963c7c5d69d/2.0/plink2_random.cc#L29-L119) uses one positive integer seed and a Gaussian matrix Ω with 2K columns. The [range calculation](https://github.com/chrchang/plink-ng/blob/1efd90f09cf43c6ec6eb44bb76a11963c7c5d69d/2.0/plink2_matrix_calc.cc#L7790-L8032) collects ZΩ through ZGᴷΩ. Java streams the marker rows and uses thin singular value decompositions to find a basis Q and decompose ZᵀQ. The squared singular values divided by M give the compressed eigenvalues. No dense N by N relationship matrix is required. Random thinning before PCA, multiple seed words and parallel random streams can change the start.

For each fitted vector v and eigenvalue λ the command checks ‖Gv−λv‖₂ / (λ‖v‖₂) on the full selected panel. The required tolerance lies strictly between zero and one. Projection uses Zv / (Mλ). Applying this transform to the training genotypes would yield Gv/λ. For a unit v, the distance from v equals the reported relative residual. A large residual can therefore make fitted and projected coordinates hard to compare.

**Plan memory and work first.** With q = 2K(K+1), at least q markers are required. The sketch and compressed matrix each have q columns. The native fit checks 3MNq and (M+N)q² separately against `--maximum-quality-products` (default 500,000,000). Metadata and numerical allocations are bounded by `--maximum-retained-mib` (default 512) and half the JVM heap. Projection separately caps the panel at 100,000 markers, the target matrix at 25 million cells and scoring at 500 million products. Split the target list into smaller disjoint batches for target-dependent limits. Keep exactly the same fit, reference, seed and panel. Use the original workflow if the fit exceeds available resources.

## Evidence and scope

[The P191 paper and notebooks](plink-approx-pca/P191.md) describe a 20-component European-ancestry fit and a later 10-PC GWAS adjustment. The paper gives a 50 kb pruning window. The deposited command specifies 50 variants. The exact roster, seed and transformation into covariates are unresolved. The study used controlled All of Us data. The following comparisons test the computation on different inputs.

* Two seeds and two frequency masks exercise the committed hard-call fixture. The repeat run at seed 17 must give identical TSV files.
* Two seeds fit 344 people from the [chromosome 1 control](plink-genetic-pca.md) and project 145 others. The panel contains 2,839 markers selected from 779,354 records. Its 80 kb spacing provides a reproducible check without certifying linkage equilibrium. At seed 17 the fifth PC has relative residual 0.020607. A 0.01 cutoff correctly rejects that run. The comparison also reports the 0.05 run and its agreement with an independent exact decomposition.
* The 20-PC control uses 1,024 artificial samples and 1,100 markers, hence 840 sketch columns. Its explicit seed 17 and work limit of five billion are validation settings. The [aggregate results](plink-approx-pca/RESULTS.json) include two PLINK builds, the full-panel checks, signs and comparisons with exact PCA. Columns may change sign. The verifier preserves sample, component and allele order.

**Large-panel weight warning.** A separate artificial panel with 5,120 fitted samples and 512 markers used the default work limit and five PCs. All 25,600 coordinates and five eigenvalues met the comparison limits below. **16 of 5,120 weight values** (eight REF/ALT pairs) fell outside those limits. The largest excess over the last-place rounding interval was 3.71 × 10⁻⁹ or less. See `stress.differences` under `validation` in the result record for the marker, component, row and both numbers. The verifier reports these separately and stops if the excess exceeds 10⁻⁸. Use the original program for exact printed weights. This stress test uses artificial calls without a defined ancestry signal. It is a numerical check only.

## Repeat the checks

Use Python 3.11 with NumPy 1.26.4, the [four public inputs](plink-genetic-pca.md) and a [sealed PLINK home](../../examples/plink-tools/PCA.md). The verifier reads the public inputs from one directory and makes a new private output directory. It verifies their hashes. It compares eigenvalues, fitted scores and both allele weight rows using six-significant-digit rounding plus absolute numerical allowances of 1e−10 for eigenvalues and 1e−9 for the other fields.

```sh
python tools/literature/plink_approx_pca/verify.py --jar build/cli/omicsmatic-0.4.1.jar --inputs INPUTS --home PLINK_HOME --out NEW_CHECK
```

The optional historical check uses the Linux binary in [the notebook’s image](https://hub.docker.com/v2/repositories/biocontainer/plink2/tags/alpha2.3_jan2020/). See the result record for the retrieved image and binary digests. The authors did not pin a binary digest. From the generated `NEW_CHECK/control` directory, run the following with that binary and one BLAS thread.

```sh
plink2 --bfile panel --pca 20 approx --seed 17 --threads 1 --memory 640 --out historical
```

Repeat the verifier using a fresh output directory and `--legacy NEW_CHECK/control`. It checks the two pinned historical reports before comparing all coordinates and eigenvalues. Without this option the historical check is labeled skipped. Only the modern adapter checks allele weights.
