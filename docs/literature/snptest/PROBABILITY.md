# Checking genotype uncertainty in the Java association test

Two imputed variants can give every participant the same allele dosage while assigning different probabilities to the three possible genotypes. This control tests whether `snptest newml` uses those probabilities. The seed was 811619. Five of 960 generated participants had missing genotype probabilities, leaving 399 cases and 556 controls in every fit.

An independent R program evaluates the Bernoulli probability at genotypes 0, 1 and 2, weights each by its genotype probability, and maximizes the resulting observed-data likelihood. It uses three starting points, checks that the score converges, and compares the covariance obtained by differentiating that score with an independent objective-only numerical Hessian. A separate logistic regression uses expected dosage. Both adjust for age, sex and the carrier main effect. The full model adds the genotype-by-carrier coefficient.

| Input | Interaction using probabilities | Interaction using dosage |
|---|---:|---:|
| Probability set A | 0.8470 | 0.7705 |
| Probability set B with the same dosage per person | 0.8648 | 0.7705 |
| Set A with the allele labels reversed | −0.8470 | −0.7705 |
| Certain genotypes | 1.1477 | 1.1477 |

The comparator checks the sample counts and 64 estimates across both models (24 additive and 40 interaction), including coefficients, standard errors, covariance, log likelihoods and likelihood-ratio tests. Differences for P values are measured on the natural-log scale. The full results and the executable JAR identity are recorded in the [numerical comparison](PROBABILITY-COMPARISON.json).

A second control uses 128 genuine chromosome 3 variants from 503 European-ancestry 1000 Genomes participants. It uses reported sex, a seeded binary modifier and a simulated outcome with 189 cases and 314 controls. The original hard genotypes give one-hot probabilities, so ordinary logistic regression in R supplies an independent comparison across 1,152 values. These generated outcomes support software testing only. [1000 Genomes qualification](HUMAN-NATIVE.json)

## A case with no identifiable effect direction

Consider 100 people whose genotype probabilities are (0, 1, 0) and 100 whose probabilities are (0.5, 0, 0.5). Every person has dosage 1. With 20 and 35 cases in those groups, respectively, effects of +2.09519 and −2.09519 give exactly the same fitted event probabilities of 0.20 and 0.35. Both fits have log likelihood −114.784906. Applying an ordinary one-degree-of-freedom chi-square reference would give P = 0.01699 despite the nonidentifiable direction. The packaged regression requires a retained row with an explicit rank warning and missing beta and P. A second split record at the same rsID and position carries a different allele, has one missing genotype, and must yield a finite test in the other 199 people. The QC table must identify each allele separately.

## Repeat the probability comparison

Use R, Python 3.11 or later, and the JAR built from the recorded source. Use new directories for the reference and the Java output.

```sh
Rscript tools/literature/snptest/probability_reference.R probability-reference
python3 -B tools/literature/snptest/probability_compare.py --jar build/cli/omicsmatic-0.4.1.jar --reference probability-reference --out java-comparison > probability-comparison.json
```

For the authors’ software assignments, public results, and the private upstream runtime instructions, see the [cohort record](PAPERS.md), [GWAS comparisons](PUBLIC-SUMMARIES.md) and [Oxford setup](ORIGINAL.md).
