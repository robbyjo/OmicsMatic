# R042 evidence and scope

[Genetic analysis of circulating metabolic traits in 619,372 individuals](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391353/) uses MRLocus and multiplicative random-effects IVW for the primary cis-Mendelian randomization analysis. The methods restrict candidates to the gene body with 200 kb flanks and MAF above 1%, and prune at exposure P < 5 × 10⁻⁸ and r² < 0.01 using Pan-UKBB European LD. The [released cis-MR code](https://github.com/ralf-tambets/EstBB-UKBB-metaanalysis/blob/238fe6707894ed29215994c4413a0a67cc9cc64f/code/MR/cis_MR.R#L87-L98) calls `extractForSlope` on four aligned vectors and passes the result to `fitSlope` for 10,000 iterations. This implementation follows that path. It has no colocalization prefit, IVW fit or second-stage sensitivity analysis. It supplies deterministic sampler settings and convergence checks.

The article specifies **strict** r² < 0.01. The authors’ [generic helper](https://github.com/ralf-tambets/EstBB-UKBB-metaanalysis/blob/238fe6707894ed29215994c4413a0a67cc9cc64f/code/MR/cis_MR.R#L35-L53) removes LD entries strictly above its limit. Here the program takes signed r, excludes |r| ≥ 0.1, and orders by increasing exposure P. A pair exactly on the boundary is excluded in accordance with the article. It keeps the first input row in a tie.

## Source identity

| Source | SHA-256 |
|---|---|
| [Public article XML v1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13391353.1/PMC13391353.1.xml) | `ba1393fe5055ea0deb5e730a85c8e5c3431ba05e192597c9df9c46fd0b9b6b0c` |
| Authors’ `code/MR/cis_MR.R` pinned above | `0c6b7d47826aec4ec5d7885009431113093727b51f731109cc02e35fc865d209` |
| [Windows R 4.6 x86-64 binary from R-universe](https://r2.ropensci.org/2f7b9abc4cbcc521f07cead1451168334e2c3921d4e059f5692d1cb91492fc97) | `2f7b9abc4cbcc521f07cead1451168334e2c3921d4e059f5692d1cb91492fc97` |

The package tested here is [MRLocus 0.0.26](https://github.com/thelovelab/mrlocus/tree/d3dd5068a107fc9891f100ada4017207453af08f). See its [slope documentation](https://thelovelab.github.io/mrlocus/reference/fitSlope.html). This is a local version pin. The paper's original runtime and random seeds are unverified.

## Reproducible check

[Run the synthetic example](../../mrlocus.md#run-a-synthetic-check) with the packaged command. [The checker](verify.R) starts from 16 synthetic variants, with outcome allele swaps, negative exposure effects and permutations of LD rows and columns. Three rows are outside the region or at MAF and P boundaries. The remaining 13 include a negatively correlated pair with r = −0.95. The checker requires the anticipated 12 leads in order and all expected signs. It constructs independent exposure and outcome vectors and compares both posterior rows to the native RStan summary, with maximum absolute difference under 10⁻¹⁰ across ten entries. Run both fits on the same machine, with the same library and seed. Sampling across platforms can differ.

This verifies a statistical workflow on synthetic data. No biobank genotypes, measured metabolic traits or study-specific biological estimates enter the check.
