# Sparse marginal epistasis in Java

`sme fit` estimates a focal variant's aggregate interaction with a selected set of other variants. It accepts PLINK BED/BIM/FAM files and the HDF5 masks used by the original SME package. The primary result is a one-sided test of the focal interaction variance for a quantitative trait. P242 used trait-associated and functional annotations to define partner sets. The authors deposited SME 0.0.1 with their study. [Article](https://doi.org/10.1016/j.ajhg.2025.07.004) · [Study release](https://doi.org/10.5281/zenodo.15733563)

```text
omicsmatic sme fit --bfile cohort --phenotypes phenotype.txt --sample-key fid-iid --trait residual --mask partners.h5 --variants focal-ids.txt --trace-vectors probes.tsv --out sme-results
```

| Input | Interpretation |
| --- | --- |
| `--bfile` | Variant-major BED prefix with matching BIM and FAM. Use unique variant IDs. The full BIM supplies the additive background, including the focal variant. |
| `--phenotypes`, `--trait` | Whitespace-delimited table beginning with `FID IID`. With multiple numeric columns, select one with `--trait`. Supply a varying quantitative trait, using an externally adjusted phenotype when appropriate. The archived fitting function has no covariate argument. |
| `--sample-key` | `fid-iid` joins by exact FAM pair. Use `fid` when family IDs uniquely identify people. This supports the public example's FAM `2` and phenotype FID `2.0`. Ambiguous and missing matches stop the run. Sample tables may be reordered. |
| `--mask`, `--gxg-group`, `--ld-group` | The optional HDF5 file supplies an inclusion group (default `gxg`), an exclusion group (default `ld`), or both. Each present group needs a one-dimensional integer dataset named by the focal **zero-based BIM row**. Its values are zero-based partner BIM rows. Inclusion precedes LD exclusion. An LD-only mask starts from all variants. |
| `--variants` | Optional list of unique focal IDs, one per line in output order. Without it, every BIM row is tested. |
| `--trace-vectors` | Optional whitespace-delimited table beginning with `FID IID`, then one finite numeric column per probe. Supply the same vectors to reproduce a specific original random-trace fit. Without this option, Java computes deterministic trace expectations. |

## Matching an original run

SME 0.0.1 draws Gaussian vectors with Boost, filling each vector in FAM order. The exporter uses C++17 and Boost headers to reproduce a chosen seed and vector count, including samples later masked for missing phenotypes. [Exporter](../../../tools/literature/sme/trace_vectors.cpp) · [Original generator](https://github.com/lcrawlab/sme/blob/d94c885c3836b69e39cea984882056b727d7fb0b/src/initialize_random_vectors.cpp)

```sh
c++ -O2 -std=c++17 tools/literature/sme/trace_vectors.cpp -o trace_vectors
./trace_vectors cohort.fam 123 10 > probes.tsv
```

Java computes matrix-vector products directly and reuses additive products across focal variants. Exact traces require two dense sample kernels, with memory proportional to sample count squared. Supplied probes avoid those kernels. Both modes hold the standardized genotype data in memory. The blocked original implementation is available through `sme fit-original` for larger cohorts.

## Model

The source counts BIM allele 2, treats a missing BED call as zero, and standardizes genotypes from the full FAM mean dosage and Hardy–Weinberg variance. Phenotype `NA` and `-9` mark missing observations. Observed zeros contribute to the phenotype mean, but the source subtracts that mean only from nonzero values. The run reports how many observations use each convention.

The additive kernel averages standardized genotype outer products across all variants. The interaction kernel uses partner genotypes multiplied by the focal genotype. Without a mask its divisor is the number of variants minus one. With a mask the original counts membership **after LD exclusion and before clearing the focal bit**. A focal ID in the remaining set contributes to the divisor even though its self-interaction is removed. `diagnostics.tsv` gives the divisor and actual partner count. [Original mask](https://github.com/lcrawlab/sme/blob/d94c885c3836b69e39cea984882056b727d7fb0b/src/read_genotype_mask.cpp) · [Kernel construction](https://github.com/lcrawlab/sme/blob/d94c885c3836b69e39cea984882056b727d7fb0b/src/sme.cpp)

The moment equations estimate additive (`grm`), interaction (`gxg`) and residual (`error`) variance components. Both the additive–residual and residual–residual moments equal the observed sample count. Standard errors use the signed fitted components. PVE divides a component by their sum. The original one-sided test computes `1 - Phi(vc / se)`, which can round to zero for a large positive statistic. Randomized and exact trace modes can yield different estimates and P values. [Moment equations](https://github.com/lcrawlab/sme/blob/d94c885c3836b69e39cea984882056b727d7fb0b/src/compute_mom_components.cpp) · [Summary calculation](https://github.com/lcrawlab/sme/blob/d94c885c3836b69e39cea984882056b727d7fb0b/R/sme.R)

## Results and actions

- `results.tsv` contains the focal ID, **one-based** index, chromosome, position, P, PVE, variance-component estimate and SE. `components.tsv` gives all three components. The method retains negative estimates and PVE outside zero to one.
- **Read `WARNINGS.md` and `diagnostics.tsv`.** A negative sampling variance leaves the affected SE and P as `NA`. Empty partner sets and singular moment equations also have explicit per-variant statuses. Check the mask, genotype variation and sample size.
- A fixed homozygous genotype has zero scale under the original normalization. Native **FAIL2** identifies the first affected variant. Remove it explicitly and regenerate masks against the new BIM. Incorrect sample IDs, focal IDs and mask groups also produce specific diagnostics.
- The manifest records input hashes, sample and variant counts, trace settings and the number of finite interaction P values.

The packaged comparison covered four partner configurations with exact and stochastic traces, plus empty masks. All 144 component values from the four stochastic fits matched SME 0.0.1 within 4.45 × 10⁻¹⁵. Exact-trace checks used an independent dense R calculation. [Numerical qualification](NATIVE-QUALIFICATION.json)
