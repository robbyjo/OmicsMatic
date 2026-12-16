# MegaPRS single-trait weights

`megaprs fit` calculates LD from a reference panel, then fits multiple models to signed GWAS summary statistics using the original Linux LDAK executable. Java checks the panel, aligns effect alleles, runs both stages and verifies every coefficient and posterior probability before publishing results.

**Choose a model using independent tuning samples and evaluate it on a separate test set.** These are candidate effect estimates for research. The command does not produce calibrated individual risks, select a winning model or estimate clinical performance.

## Research scope

[R037, Population-specific polygenic risk scores for people of Han Chinese ancestry](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675292/) used MegaPRS as one of five single-trait methods accounting for variation across markers. The authors reserved 80,000 TPMI participants for model training and tuning and 20,000 for validation. They used PLINK 2 to calculate scores. This implementation covers the weight estimation step of [MegaPRS](https://doi.org/10.1038/s41467-021-24485-y) with [external model selection](https://dougspeed.com/megaprs-with-a-validation-dataset/). It uses the options below as explicit project choices. The validation fixture contains no participant data. The paper’s gene-level heritability analysis uses the separate [h2gene package](https://github.com/bogdanlab/h2gene).

## Install on Linux x86-64

The command requires a local [LDAK binary from the pinned commit](https://github.com/dougspeed/LDAK/tree/78573c112d47e1a5e93fa1aa9764cebcf1ad74a4) under its [upstream licence](https://github.com/dougspeed/LDAK/blob/78573c112d47e1a5e93fa1aa9764cebcf1ad74a4/LICENCE.txt). The filename is `ldak7.01.linux` and its startup banner says `Version 6`. The SHA-256 identifies the tested build. To download into a new local tools directory if installation is permitted, run

```sh
set -eu
mkdir -m 700 ldak-megaprs
curl -fL https://raw.githubusercontent.com/dougspeed/LDAK/78573c112d47e1a5e93fa1aa9764cebcf1ad74a4/ldak7.01.linux -o ldak-megaprs/ldak7.01.linux
echo 'c40268ad5e24d4de6ba64876e22411181f894e45637aad2f7ed89babcef7cbec  ldak-megaprs/ldak7.01.linux' | sha256sum -c -
chmod 700 ldak-megaprs/ldak7.01.linux
```

If local policy disallows installation, skip this analysis. No binary is bundled or downloaded by the command.

## Inputs and invocation

Use a QC-filtered, ancestry-matched PLINK 1 reference panel on the same genome build and strand as the summary statistics. Java checks identity and allele orientation. It cannot infer strand, ancestry, sample overlap, reference suitability or assembly from these files.

* `--bfile` is a prefix for variant-major BED, six-column BIM and six-column FAM files. Require unique FID/IID pairs, unique marker IDs, chromosomes 1–22 in ascending order, strictly increasing positions within each chromosome and uppercase, non-palindromic, biallelic SNVs. IDs may use up to 100 letters, digits or characters from `_:+.-`. Require variable genotypes, MAF at least 0.005 and call rate at least 0.80 for every variant.
* `--summary` is a plain or gzip-compressed table with the exact tab-separated header below. Include every reference marker exactly once in any order. Supply the signed Z for A1 and a per-marker integer sample size of at least two. A1 and A2 may be reversed relative to the BIM. The adapter negates Z for those markers. Any other mismatch fails the run. Filter both inputs to the same marker set in advance.
* `--her` is your estimate of SNP heritability on the analysis scale, in [0.01, 0.80]. The example value is illustrative. LDAK estimates the MAF power and inflation factor. Review both before using the weights.

```text
Predictor	A1	A2	n	Z
rs1001	C	T	10000	0.7133294045
rs1002	A	C	10000	-1.0361985866
```

```sh
java -jar omicsmatic.jar megaprs fit --binary ldak-megaprs/ldak7.01.linux \
  --bfile reference/panel --summary gwas.tsv.gz --her 0.20 \
  --model mega --window-kb 500 --timeout 7200 --out trait-weights
```

The default `mega` grid comprises 45 candidates spanning lasso, ridge, BayesR and elastic net. `--model bayesr` selects a 35-candidate BayesR grid. The default correlation window is 500 kb. Both LDAK stages use one thread and seed 42. The default timeout is 7,200 seconds per stage. The adapter sets `--skip-cv YES` and `--summary-imputation NO`. All required GWAS rows must already be present. The manifest stores the exact commands and hashes.

## Using and checking results

* `results.tsv` lists Predictor, BIM A1, BIM A2, Centre and one signed weight per Model column. Centre is the mean reference A1 count among called samples. For a centered score, sum each chosen coefficient multiplied by the target A1 dosage minus Centre, using the same allele convention throughout.
* `parameters.tsv` maps each Model number to upstream parameters. `probabilities.tsv` contains the matching LDAK posterior values. These values are model outputs for variants, never individual disease probabilities.
* `architecture.txt`, `correlations.txt`, the two stage logs and `manifest.yaml` document the fitted architecture, panel counts, model choices, reversed allele count and input/output digests. Intermediate reference files and aligned summaries are discarded. LDAK’s incidental `.imputed` table is excluded because its flags disagreed with the complete input on the synthetic check. Reversed and reference-oriented summaries gave identical weights.
* **Exit 0** publishes the complete matrices and a tuning reminder in `WARNINGS.md`. Inspect the warnings, especially inflation, before validation.
* **SKIP3** indicates a missing input or runtime, an unsupported platform or an executable that cannot start. Restore the required local files or use an authorized Linux x86-64 host.
* **FAIL2** indicates invalid data or options, an unrecognized binary, a failed or nonconverged fit, or inconsistent outputs. Correct the reported problem, verify the runtime checksum and retry with a fresh output path. For either analysis failure status, inspect stderr, `analysis-status.json` and `WARNINGS.md`. No partial weights are published. Invalid command lines or existing destinations can fail before a directory is created.

## Reproduce the synthetic check

On Linux with Python 3.11 or newer, Java and the pinned binary, run the [verification script](literature/megaprs/verify.py) in a private working area. It creates a fresh directory and leaves its reproducible comparison files there.

```sh
python3 -B docs/literature/megaprs/verify.py --jar omicsmatic.jar \
  --binary ldak-megaprs/ldak7.01.linux --out megaprs-check
```

The script generates synthetic LD blocks for 512 samples and 1,000 markers, reverses 143 allele pairs, compares each fitted matrix against a direct upstream run, negates all Z scores to check effect direction and tests missing and invalid prerequisites. The random associations serve as a numerical fixture. Their estimated inflation has no population interpretation.
