# Independent check of genotype-derived LD

The public LDheatmap examples contain 105 marker pairs among 60 HapMap CEU parents and 78 pairs among 90 CHB/JPT sample rows. Missing calls reduce the number of paired observations at some loci. These examples permit a genotype-level check separate from the Taiwan Biobank paper’s released r² matrices. [Package examples](https://sfustatgen.github.io/LDheatmap/reference/index.html) · [Taiwan study](PAPERS.md)

## Calculation

Like the original R data-frame method, the verifier estimates each marker’s allele frequency using all its observed calls. Only individuals with both calls contribute to a pair’s likelihood. With the two allele frequencies fixed, one joint haplotype frequency determines the other three. The verifier enumerates the pairs of haplotypes that could have produced each observed genotype. Double heterozygotes admit two possible phases.

The verifier uses rational polynomial arithmetic and Sturm’s theorem to locate all interior stationary points of the log likelihood. It evaluates those points and both feasible endpoints with 65-digit decimal arithmetic. Analytical checks cover linkage equilibrium, perfect coupling and repulsion, and two equally likely phases. [Independent Python implementation](../../../tools/literature/ldheatmap/likelihood_oracle.py)

On both HapMap examples, the packaged Java command reproduced all 366 original R values exactly at the precision of the exported doubles. All 183 pairwise counts of jointly observed individuals also agreed. [Paired numerical results and package hashes](LIKELIHOOD-COMPARISON.json)

## Original package comparison

For all 183 pairs, the joint frequency implied by LDheatmap 1.0-6 was within 0.0001221 of a global likelihood maximum. This diagnostic uses the default tolerance of R’s one-dimensional optimizer, expressed in joint-frequency units. The direct maximum lay on a feasible boundary in 155 pairs.

| Public example | Marker pairs | Boundary maxima | Largest joint-frequency difference | Largest r² difference | Largest absolute D′ difference |
| --- | ---: | ---: | ---: | ---: | ---: |
| CEU | 105 | 89 | 0.0000793 | 0.00109 | 0.00475 |
| CHB/JPT | 78 | 66 | 0.0000811 | 0.00161 | 0.137 |

The largest absolute D′ difference occurred for rs17867739 and rs28951983 in the CHB/JPT example. The minor-allele frequencies were 1.16% and 3.37%, and 86 rows had both calls. Moving the fitted joint frequency by 0.0000538 from the boundary changed absolute D′ from 1 to 0.863. The corresponding r² values were 0.000410 at the global maximum and 0.000305 in R. For rare alleles, normalization can turn a small optimizer displacement into a sizeable difference in absolute D′. The Taiwan study used r². [Original R exporter](../../../tools/literature/ldheatmap/likelihood_original.R) · [Original genotype likelihood](https://github.com/cran/genetics/blob/b96215a2ce0d9bac40f63d5747fb5f0efca2ce80/R/LD.R)
