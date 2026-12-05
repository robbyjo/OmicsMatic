# Original LAVA 0.1.0 comparison

The psychiatric-disorders study reports LAVA 0.1.0. The authors' release tag resolves to commit `6f993a3ca3a3708e6237bd2835449282ee65b901`. The original R package ran on the released 1000 Genomes PLINK reference, sample-overlap matrix and three GWAS summary files for depression, neuroticism and BMI. The test selects the first and third loci demonstrated in the release README. [Study](https://doi.org/10.1038/s41586-025-09820-3) · [Tagged source and original example](https://github.com/josefin-werme/LAVA/tree/6f993a3ca3a3708e6237bd2835449282ee65b901) · [Input hashes and restore URLs](ORIGINAL-INPUTS.json)

| Original locus | Chromosome | Effective SNPs | Retained PCs | All trait pairs | Pairs after screening at univariate P < 10⁻⁸ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 100 | 1 | 2,231 | 260 | 3 | 0 |
| 266 | 2 | 2,362 | 269 | 3 | 1 |

All 18 deterministic numbers displayed for these comparisons in the release README matched exactly. These comprise six observed-scale local heritabilities, six univariate P values, three genetic correlations and three squared correlations. Neuroticism and BMI formed the one pair passing the strict screen at locus 266, with local genetic correlation 0.106949. Univariate screening selects pairs for testing. The reported bivariate P then tests the correlation between the selected traits. [Independent comparison with the published example](RELEASED-VIGNETTE.json)

**Expect resampling variability in bivariate intervals and P values.** Under seed 42, the largest absolute difference from the original unseeded README at locus 266 was 0.00540 for a correlation confidence limit and 0.00189 for a bivariate P value. For repeatable comparisons, set the same R seed, preserve locus and phenotype order, and use the same numerical runtime. [Comparison details](RELEASED-VIGNETTE.json)

## Packaged command

The packaged command matched all five populated original tables byte for byte across the all-pairs, screened and univariate-only runs. These contained 18 univariate and seven bivariate rows across the three modes, or 267 fields including identifiers and locus metadata. All mode-specific SNP and PC counts matched. The screened command reported that no pair passed at locus 100. The univariate-only command produced a header-only bivariate table. [Packaged results, exact commands and SHA-256 hashes](ORIGINAL-VS-PACKAGED.json)

## Private runtime and reproduction

The authors' README documents installation from GitHub. The tagged package declares “All rights reserved.” Obtain original files from their upstream locations for private use. The project publishes the installer, comparison programs and file digests. Its private runtime uses R 4.6.2, LAVA 0.1.0, snpStats 1.60.0, matrixsampling 2.0.0 and keep 1.0. [Source and installed package hashes](ORIGINAL-RUNTIME.json) · [Original installation instructions](https://github.com/josefin-werme/LAVA/blob/6f993a3ca3a3708e6237bd2835449282ee65b901/README.md)

On Linux, start in the project checkout and choose an empty private working directory. The following commands prepare the original inputs and run the source controls.

```sh
project=$(pwd)
work=$(mktemp -d)
prefix="$HOME/.local/opt/omicsmatic/lava/0.1.0"
scripts="$project/tools/literature/lava"
python3 "$scripts/install_original.py" --prefix "$prefix" --scratch "$work/sources"
src="$work/sources/LAVA-6f993a3ca3a3708e6237bd2835449282ee65b901"
python3 "$scripts/prepare_controls.py" --source "$src" --output "$work"
cd "$src"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for mode in all screened; do
    "$prefix/bin/Rscript" --vanilla "$scripts/original_control.R" "$mode" \
        "$work/selected.loci" "$work/direct-$mode"
done
python3 "$scripts/check_vignette.py" --source "$src" --work "$work"
# Set JAR to the absolute path of the built OmicsMatic executable JAR.
python3 "$scripts/compare_adapter.py" --jar "$JAR" --wrapper "$prefix/bin/Rscript" \
    --source "$src" --work "$work"
```

The benchmark covers two source examples. Separate evidence is required for each paper's original summary statistics, LD panel, trait selection and sample-overlap correction.
