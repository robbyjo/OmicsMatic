# Oxford SNPTEST 2.5.6 for additive association

P107's deposited EADB scripts select `-frequentist 1 -method newml` with case/control status, covariates and sample exclusions. The interaction job also supplies `-interaction e4_interact`. The author-provided genotype argument is a variable. Its file suffix and individual study inputs are unavailable. [EADB analysis scripts](https://doi.org/10.5281/zenodo.21358786) · [Source roles and cohort attributions](PAPERS.md)

**Original execution pending authorization.** Archive identity and license were verified. Packaged native analyses have been checked against independent R calculations. The exact original 2.5.6 association output and EADB carrier-interaction design still require a licensed runtime comparison.

## Original software and license

**Each user needs permission to use the Oxford Genetics Software Suite within the scope of its noncommercial academic terms.** The bundled license names SNPTEST, requires indemnification of the University of Oxford, and sets conditions on copying, modification, transfer and source provision. The project distributes its own launcher and installer. Users obtain and retain their original software privately. [Oxford distribution and licensing notice](https://www.chg.ox.ac.uk/~gav/snptest/) · [Older Oxford site and technical documentation](https://mathgen.stats.ox.ac.uk/genetics_software/snptest/snptest)

The January 2021 CentOS 7.8 x86-64 Oxford link returned HTTP 403. A pinned SickleInAfrica archive records the original Oxford download and preserves the complete tarball. A second independent image contains a byte-identical binary and license. [Oxford archive listing](https://www.chg.ox.ac.uk/~gav/resources/) · [SickleInAfrica archive](https://hub.docker.com/r/sickleinafrica/snptest) · [Independent 2.5.6 image record](https://hub.docker.com/r/multitude5286/snptest)

| Artifact | Bytes | SHA-256 |
| --- | ---: | --- |
| snptest_v2.5.6_CentOS_Linux7.8-x86_64_dynamic.tgz | 9,127,193 | `c2c829def961dd2f6377c388d8aa22cab17945961c47e39c4a94493466c0a52e` |
| snptest_v2.5.6 executable | 5,379,504 | `fe687e940d66022b8846fcc102a2d34cc4307e83caa6d4783fb75e643b2cd859` |
| Oxford LICENCE | 2,939 | `b37e95a7d7da476d36e1e411da303a1156e3de4390cd5067ad0906012b3bc420` |

After reviewing and accepting the terms, use a new private directory. The installer defaults to Oxford. Supply `--archive FILE` for a local licensed tarball or `--academic-archive` for the verified historical copy. Configure the executable with `--snptest` or `SNPTEST_BIN`.

```sh
python3 tools/literature/snptest/install_original.py --accept-private-academic-terms --academic-archive --out private-snptest
export SNPTEST_BIN="$PWD/private-snptest/distribution/snptest_v2.5.6"
```

## Association methods

| Original operation | Computation |
| --- | --- |
| `newml-original` | Fits the observed-data genotype-probability model for the additive case/control test with the release's newer fitting code. It supports genotype-by-covariate interaction. |
| `expected-original` | Replaces uncertain genotypes with expected genotype dosage before association testing. Individuals with identical dosage may have different probability vectors. |
| `score-original` | Uses the original missing-data score-test implementation under the null, including upstream handling of problematic information estimates. |
| `ml-original` | Directly maximizes the observed-data likelihood with the older optimizer. This method has its own convergence behavior and output fields. |

Oxford documents each algorithm's test and parameterization. [Oxford technical methods](https://mathgen.stats.ox.ac.uk/genetics_software/snptest/snptest.v2.pdf) · [Original command reference](https://www.chg.ox.ac.uk/~gav/snptest/)

```sh
java -jar omicsmatic.jar snptest newml-original --gen cohort.gen --sample cohort.sample --pheno outcome --covariates age,sex,PC1 --minimum-predictor-count 1 --hwe --out additive
java -jar omicsmatic.jar snptest newml-original --vcf cohort.vcf.gz --gp-field GP --sample cohort.sample --pheno outcome --covariates age,sex,PC1 --interaction carrier --exclude-samples omit-db.txt --exclude-samples omit-stratum.txt --minimum-predictor-count 1 --out interaction
```

Pass the ordered Oxford SAMPLE with one `--gen`, `--bgen` or `--vcf` input (VCF defaults to GP). Repeat `--exclude-samples` to pass multiple exclusion lists. For `newml-original`, `--min-samples` sets `-lower_sample_limit`. The `--minimum-predictor-count` option controls expected minor allele count. Inspect `associations.out`, `screen.log` and `original.log` for model-specific tests and warnings.

**SKIP3** means a prerequisite is unavailable. Point to the authorized 2.5.6 binary, restore the indicated input or named shared library, and use a new output directory. **FAIL2** identifies invalid inputs/options, a failed or timed-out process, or a missing association table. Read `WARNINGS.md` before retrying. On completed runs, `rows_without_valid_additive_test_pvalue` records every missing or invalid p-value. A partial or entirely NA table produces a prominent warning that gives the affected count and points to original per-variant comments and convergence diagnostics. All original rows remain available in `associations.out`.

## Validation with publicly observed human genotypes

The benchmark uses 503 publicly observed 1000 Genomes participants and 128 chromosome 3 variants with minor allele frequency at least 0.10. Observed genotypes become one-hot probability triplets. Seed 260912 generates a modifier and 189 simulated cases and 314 controls from first-variant dosage, recorded sex and an interaction. The report preserves the model, input generations and checksums. [Pinned input generations, checksums and restore commands](../ibdseq/STUDY-REFERENCES.json) · [Benchmark provenance and numerical results](HUMAN-NATIVE.json)

Native and independent R fits completed all 256 variant–model combinations. Among 1,152 paired statistics, maximum absolute differences were 1.92 × 10⁻⁷ for the interaction coefficient, 2.92 × 10⁻⁷ for its standard error and 2.52 × 10⁻¹¹ for its 1-df p-value. [Native model and limits](NATIVE.md) · [Complete human benchmark](HUMAN-NATIVE.json)

Restore the public files named `eur-matched.vcf.gz` and `phase3.panel` using their pinned generations in the linked manifest. Then run the preparation and comparison in new directories.

```sh
python3 tools/literature/snptest/original_human_panel.py --vcf eur-matched.vcf.gz --panel phase3.panel --out panel
Rscript --vanilla tools/literature/snptest/original_human_reference.R panel human-reference.tsv
python3 tools/literature/snptest/original_human_native.py --omicsmatic omicsmatic.jar --panel panel --reference human-reference.tsv --out native-comparison
```

The original Oxford archive provides eight demonstration genotype and SAMPLE input files across two cohorts. Its manual presents command examples, model designs and output column names. A frozen per-variant 2.5.6 `newml` or interaction output table for those exact examples was not identified in the distributed examples or public author documentation.
