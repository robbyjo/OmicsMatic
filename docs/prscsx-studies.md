# PRS-CSx for cross-population polygenic scores

PRS-CSx combines ancestry-specific GWAS summary statistics and linkage disequilibrium (LD) references to estimate SNP effects. OmicsMatic runs the original Python sampler, checks each allele and population against eligible input variants, and writes one weight file per population and shrinkage setting. Java commands score target genotypes and fit or apply a linear combination of those scores. [Upstream software](https://github.com/getian107/PRScsx)

## Fit ancestry-specific weights

Install the runtime once in a new directory with Python 3.12 and pip. The installer obtains the pinned source files and verifies their SHA-256 hashes. The validated Linux runtime is at `~/.local/opt/omicsmatic/prscsx`. The two studies leave the exact PRS-CSx revision unspecified. The profiles select documented historical implementations. [Runtime versions](../src/main/resources/org/jlinalg/omics/prscsx-runtime.json)

```sh
python3.12 tools/literature/install_prscsx.py --home "$HOME/.local/opt/omicsmatic/prscsx"
java -jar omicsmatic.jar prscsx fit --home "$HOME/.local/opt/omicsmatic/prscsx" \
  --profile v1.1.0 --ref refs/1kg --manifest gwas.tsv --bim target.bim \
  --chrom 22 --phi study-grid --seed 73 --out fit
```

Use a tab-delimited manifest with one row per discovery population. Paths are relative to the manifest. Each summary file has the five whitespace-delimited fields `SNP A1 A2 BETA SE` or the corresponding `OR` and/or `P` form. Sample size is the discovery GWAS size. If several studies represent the same ancestry, harmonize and meta-analyze them before fitting.

```text
pop	n_gwas	sumstats
EUR	80000	EUR.tsv
AFR	20000	AFR.tsv
```

Choose a single 1000 Genomes or UK Biobank panel directory containing its SNP information table and extracted population LD directories. Select comma-separated autosomes or `--chrom all`. The default Gibbs settings are 1,000 iterations and 500 burn-in iterations per input population, with thinning every five iterations. `--phi study-grid` runs all four values from the BridgePRS comparison. `--phi auto` estimates global shrinkage, and a positive numeric value fixes it. Raw output is under `work/`. The verified scoring files and input hashes are available after a successful fit. [Reference sources, exact object generations, checksums and restore instructions](literature/prscsx-studies/REFERENCE-GCS.json)

## Score individuals and combine ancestry scores

```sh
java -jar omicsmatic.jar genotype-score --bfile target \
  --weights fit/weights/phi-0.01-EUR.tsv --genome-build GRCh37 --missing error --out score-eur
java -jar omicsmatic.jar prscsx combine --train train.tsv --scale-from scaling.tsv \
  --apply validation.tsv --out selected
java -jar omicsmatic.jar prscsx combine --coefficients selected/coefficients.tsv \
  --scale-from scaling.tsv --apply independent.tsv --out transferred
```

Score each required population and setting with the same target allele conventions. Join the score sums by participant identifier. Score tables start with a unique `sample` column, followed by columns such as `phi-0.01/EUR` and `phi-0.01/AFR`. Training tables also require `phenotype` as the second column. Use the same score columns and order throughout. The example genome build must agree with your actual data.

The command standardizes each column using the supplied reference mean and sample standard deviation. For each candidate setting it fits an intercept and ancestry-specific slopes in the training set, selects the largest training R², and applies its slopes to separate validation participants. The outputs include the scaling parameters, model R² values, chosen coefficients, the weighted score, and the prediction including the fitted intercept. To transfer slope weights, supply a table with columns `column` and `coefficient` and reuse the original scaling reference. A transferred weighted score has no fitted intercept.

## Study interpretation

- **BridgePRS comparison (P076).** The authors compared four shrinkage settings, used standardized ancestry scores to select a model in a target test set, then evaluated it on separate validation data. Their sensitivity analysis compared 1000 Genomes and UK Biobank LD. The public chromosome 22 benchmark supplies distinct ancestry GWAS and disjoint groups of 1,000 participants for model selection and validation. In this benchmark the training group supplies the scaling reference. [Nature Genetics study](https://doi.org/10.1038/s41588-023-01583-9) · [Authors’ example data](https://github.com/clivehoggart/BridgePRS/tree/618466fb89cec63bd53148a50c0bf2bdd8931d1a/data)
- **Multiancestry Alzheimer’s disease scores (P128).** The authors meta-analyzed EADB and FinnGen European statistics using GWAMA, ran PRS-CSx against ancestry-matched 1000 Genomes panels, scored three sets of posterior weights with PRSice2 without clumping, and standardized each score in ADSP. They used ADSP means and standard deviations again in independent ADGC data. Their covariate-adjusted ADGC logistic associations supplied separate combination weights. The authors deposited 1,070,111 final variant weights and one scaling record. Reproducing the ADSP and ADGC cohort results requires their underlying inputs. [Nature Genetics study](https://doi.org/10.1038/s41588-026-02722-8) · [Authors’ deposited scores](https://github.com/nkurniansyah/Alzheimer_PRS/tree/588cf099df008eb80872dea40a04a477a06510a2)

## Warnings and recovery

- **Exit 3 — analysis skipped.** Install the pinned runtime with the command above or point `--home` to an existing installation. When installation is unavailable, record the skip. An admitted weights directory requires exit 0.
- **Exit 2 — analysis failed.** Read the diagnostic on standard error and, for sampler runs, `WARNINGS.md` and the logs under `work/`. Check GWAS headers, sample sizes, a single reference type, allele coding and matching population files. For model combination, check sample IDs, independent training and validation sets, and nonconstant score columns. Correct the inputs and use a new output directory.
- **Coordinate discrepancies.** The sampler harmonizes by variant identifier and alleles. Check any reported reference/target position differences before coordinate-based downstream analyses. Provide an explicit seed for reproducible posterior comparisons.

To repeat the software comparison, restore the benchmark archive and extract its members to an example directory. Restore the two panel directories as described above, then run the installed PRS-CSx Python with `tools/literature/prscsx_studies/qualify.py --home RUNTIME --jar JAR --work NEW_DIRECTORY --data EXAMPLE --panels PANEL_PARENT`. The shortened upstream example uses 200,000 as the declared discovery size for both input files.

The verification record contains hashes of the original posterior files, the independent genotype-score comparison and the model-selection results. [Qualification](literature/prscsx-studies/QUALIFICATION.json) · [Study passages](literature/prscsx-studies/SOURCE-ROLES.json)
