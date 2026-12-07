# Native single-trait CAVIAR fine-mapping

Use signed association Z scores and signed genotype correlations from the same locus. Match genome build, variant IDs, positions and counted alleles across the two inputs. The default alignment checks the metadata for both axes before fitting. The LD matrix uses the ordering in the axis file.

```text
omicsmatic caviar finemap --z annotated-z.tsv --ld signed-r.tsv \
  --ld-variants ld-axis.tsv --profile p104 --out locus-results
```

The Z table has columns `rsid chromosome position allele1 allele2 z`. The axis file uses the same columns through `allele2`. An ID-keyed matrix can be used with `--alignment ids`. Explicit `--alignment raw` accepts a two-column original CAVIAR Z file and a square numeric matrix in the same row order. These last two modes require the operator to verify the allele orientation.

The P104 profile removes exactly zero Z scores on both axes and requires at least two retained variants and a maximum absolute Z of at least two. It defaults to the reported 2.0 model, at most one causal variant, prior probability 0.01 per variant, and a 95% cumulative set weight. The standard profile uses the 2.2 model and up to two causal variants by default. P104's public script and the article give different clues about the installed version. A comparison using the earlier executable is recorded in the [original software audit](ORIGINAL.md).

## What the probabilities mean

For a selected subset S, let z be its signed scores and R its signed LD submatrix after any reported diagonal adjustment. Let d be the release-specific effect variance and A = I + dR. The log Bayes factor is one half of d times the quadratic form z′A⁻¹z minus one half of log det(A). The null subset has log Bayes factor zero. The implementation enumerates every subset from zero to the requested maximum. It applies independent Bernoulli priors and normalizes over these allowed configurations. The reported log evidence uses the original, unrenormalized Bernoulli prior over the allowed configurations.

The marginal posterior inclusion probability (PIP) sums the probabilities of all configurations containing a variant. The sum of the PIPs is the expected number of causal variants. CAVIAR divides each PIP by this sum to obtain its set weight. It ranks the weights and includes variants until their cumulative weight reaches rho. Interpret the 95% threshold with care when the model allows more than one causal variant. The Java report also gives the probability that the set contains **every** causal variant, both including the null configuration and conditional on at least one causal variant.

| File | Contents |
| --- | --- |
| `posterior.tsv` | Each variant's set weight, PIP and selection status in input order |
| `credible-set.tsv` and `ranks.tsv` | Selected IDs in input order and the posterior ranking of every variant |
| `count-histogram.tsv` | Posterior distribution of the number of causal variants, including zero |
| `summary.tsv` | Set size and coverage, log evidence, number of configurations and LD diagnostics |
| `configurations.tsv` | Optional exact posterior and log Bayes factor per subset. The indices are one-based and an empty index field identifies the null |
| `WARNINGS.md` | Input assumptions, numerical qualifications, or corrective action for a failure or skip |

Choose `--configurations true` to save the full enumeration. The calculation grows with the sum of the binomial coefficients from zero through the selected maximum. Set `--max-configurations N` to reject a larger job before enumeration. The native API uses a dense LD matrix, reuses each subset's Cholesky factor for its children and accumulates posterior mass on the log scale.

## Release differences and warnings

Version 2.0 uses d = 5.7 and increases each diagonal by 0.1 until the full determinant is positive. Version 2.2 uses d = 5.2 and an increment of 0.01. Near singularity, the result of the original full-matrix determinant test can depend on floating-point arithmetic. Inspect the reported ridge and the positive-definiteness diagnostic. A singular selected LD submatrix can still have a finite native Bayes factor through A. Both original releases show numerical failures on a real IGAP two-causal example. The original adapter preserves those diagnostics, and the native output reports the separate finite calculation. Exactly equal native inclusion scores use input order to resolve ties. A boundary warning identifies ties that could change the selected ID. At rho = 1 the native set includes every variant.

A missing input or an ineligible P104 locus produces exit code **3**. Invalid input, an exceeded enumeration limit, or a numerical failure produces exit code **2**. Review the warning in the output directory, correct the input or settings and choose a new output directory to rerun. A skipped or failed fit produces no scientific result tables.

[Original 2.0 source](https://github.com/fhormoz/caviar/tree/3c97144cca75291557b9baa41639a8204dbd79f9) · [Original 2.2 source](https://github.com/fhormoz/caviar/tree/135b58baffac92b5e9b45f8db78315a9b4d713bc) · [Comparison on measured human inputs](NATIVE-COMPARISON.json) · [Study methods](https://doi.org/10.1038/s41588-026-02733-5)
