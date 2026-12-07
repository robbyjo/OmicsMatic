# Fine-map one locus with the original CAVIAR executable

`caviar original` combines signed Z scores and an LD correlation matrix to obtain marginal causal posteriors and a credible set. The P104 authors reported CAVIAR 2.0.0 for single-causal fine-mapping of human brain eQTLs. The adapter supports original executables identifying themselves as 2.0 or 2.2. The exact study binary was unavailable. [P104](https://doi.org/10.1038/s41588-026-02733-5) · [Study scripts](https://doi.org/10.5281/zenodo.21226934) · [Original software](https://github.com/fhormoz/caviar)

```sh
java -jar omicsmatic.jar caviar original \
  --profile p104 --model-version 2.0 \
  --z locus.z.tsv --ld-variants dosage-alleles.tsv --ld signed.ld \
  --executable /path/to/CAVIAR --out new-locus
```

Select a locally compiled original with `--executable` or `CAVIAR_EXECUTABLE`. The command also recognizes `~/.local/opt/omicsmatic/caviar/VERSION/bin/CAVIAR` and the system PATH. The manifest records the binary SHA-256. The adapter checks both the advertised version and the analysis banner, because a historical 2.1 executable reports 2.0 under `-v`. [2.0 source](https://github.com/fhormoz/caviar/tree/3c97144cca75291557b9baa41639a8204dbd79f9) · [2.2 source](https://github.com/fhormoz/caviar/tree/135b58baffac92b5e9b45f8db78315a9b4d713bc) · [Runtime qualification](ORIGINAL.md)

## Match scores and LD

| Alignment | Inputs |
| --- | --- |
| `alleles` (default) | Z table with header `rsid chromosome position allele1 allele2 z`. Supply a separate `--ld-variants` table with the same columns except `z`, and a headerless signed LD matrix. All orders must match. `allele1` is the effect/dosage allele. |
| `ids` | Two-column ID/Z input with an optional `rsid z` header. Supply a separate one-column LD ID axis, or a labelled square LD table starting with `rsid`, then the same IDs on both axes. Confirm allele orientation from the source data. |
| `raw` | Two-column ID/Z and headerless numeric LD. The command assumes the LD rows and columns follow the Z-file order and reports that assumption. |

Use signed correlations. The reader checks dimensions, labels when supplied, symmetric LD, finite values and unit diagonal. Each included variant must have one unambiguous row. The manifest records input hashes and a diagnostic LD spectrum. A negative eigenvalue warning identifies a matrix whose precision and reference panel warrant review.

## Prepare P104 inputs from signed PLINK pairs

```sh
java -jar omicsmatic.jar caviar prepare-ld \
  --z gene-specific.z --ld-pairs locus.ld-pairs --profile p104 --out prepared

java -jar omicsmatic.jar caviar original \
  --z prepared/locus.z --ld prepared/locus.ld \
  --ld-variants prepared/ld-variants.tsv --alignment ids --profile p104 --out fitted
```

Generate signed PLINK `--r` pairs with columns `CHR_A BP_A SNP_A CHR_B BP_B SNP_B R`. The study used `--ld-window-r2 0 --ld-window-kb 5000 --ld-window 99999`. Supply gene-specific signed scores after the study's genomic interval and gene selection. P104 drops zero Z rows before looking up LD, keeps the last remaining Z for a repeated ID, and sorts retained variants by position. If multiple variants share a position, their order in the original Perl program depends on hash iteration. Java retains first appearance within a tie and warns. Every distinct pair in the resulting matrix must be present. The separate `standard` preparation profile retains zero Z values and omits the P104 peak gate.

The preparation writes the original Perl table layout to `source-labelled.tsv`, including its blank leading header cell. Use `locus.ld` for numeric input to the stock executable. Other products are `keyed-ld.tsv`, an ID axis in `ld-variants.tsv`, and the matching two-column `locus.z`. PLINK pair files omit allele labels. Verify the dosage allele used for signed correlations against the Z scores. [Source comparison on real PLINK data](ADAPTER-PREPARE-LD.json)

## Model settings and outputs

The standard profile defaults to the 2.2 model, at most two causal SNPs (one for a singleton), a causal prior of 0.01 per SNP and a credible-set target of 0.95. Change them with `--model-version`, `--max-causal`, `--gamma` and `--rho`. The P104 profile uses one causal SNP and defaults to version 2.0. It excludes exactly zero scores together with their LD rows and columns, requires a surviving LD pair, and skips the locus if maximum absolute Z is below 2. The two supported releases use different original likelihood implementations. [Native models](NATIVE.md) · [Study source comparisons](PAPERS.md)

| File | Contents |
| --- | --- |
| `posterior.tsv` | Each input variant, its normalized `set_weight`, marginal `causal_posterior` and selected flag. Set weights sum to one. The sum of marginal causal probabilities equals the posterior expected number of causal variants. |
| `credible-set.tsv` | Selected variant IDs in input order. |
| `count-histogram.tsv` | Posterior probability of each causal count, including zero. |
| `summary.tsv` | Variant count, model settings, credible-set size and cumulative selected weight. |
| `original/` | Source `caviar_post`, `caviar_set`, `caviar_hist`, `caviar.log` and executable output. Version 2.0 can emit headerless posterior rows. |

**Warnings and recovery.** Read `analysis-status.json` and `WARNINGS.md`. Exit 3 reports an unavailable input, an unavailable or incompatible executable, or an excluded P104 locus. Restore the missing file, select the requested release, or record the excluded locus. Exit 2 reports invalid input, a failed run or scientifically inconsistent output. Inspect signed alleles, LD and `diagnostics/original/external.log`. A process can exit zero while producing an invalid causal-count histogram. The original files are kept under diagnostics and the CLI publishes no analysis tables. Correct the cause and choose a fresh destination. [Packaged controls](ADAPTER-DIAGNOSTICS.json) · [Original runtime controls](ORIGINAL-COMPARISON.json)

## Independent LDLR locus

The independent comparison used measured GEUVADIS lymphoblastoid LDLR expression and matched 1000 Genomes genotypes from 445 participants. Each regression used alternate-allele dosage, sex and population covariates. The signed Z score comes from the two-sided t-test, and the signed LD matrix correlates covariate-adjusted dosages on the same participants. The analysis retained 70 common variants. Its maximum absolute Z was 2.112. Both original releases selected 65 variants at 95% coverage under the one- and two-causal models. The separate PLINK preparation comparison uses unadjusted observed dosages in the same participants and records the counted allele for each variant. P104 used brain eQTL results and its own genotype LD. [Locus and reference generation](ADAPTER-LOCUS.json) · [Packaged results](ADAPTER-HUMAN.json) · [Preservation](ADAPTER-RETENTION.json)
