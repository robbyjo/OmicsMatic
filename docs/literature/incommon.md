# INCOMMON for one tumor sample

[R018, Nature Genetics](https://doi.org/10.1038/s41588-026-02666-z) inferred total copy number and mutant copy multiplicity at mutations in targeted cancer panels. `incommon fit` estimates those states together with a shared tumor purity and per-copy read rate from prepared counts and resolved priors. This Java calculation is for research only. It requires no R, Stan or external service.

**Check WARNINGS.md before using estimates.** Each completed fit includes a warning about grid resolution. Refit with twice as many nodes in a fresh directory and compare probabilities, especially for close calls. Missing local input files give **SKIP3**. Restore the files and retry. Malformed rows, invalid priors, unstable numerical results or a panel exceeding the integration budget give **FAIL2**. Correct the indicated problem, increase `--nodes` for an unresolved peak or use the [upstream sampler](https://github.com/caravagnalab/INCOMMON) for a large panel or boundary problem. A skipped or failed analysis publishes no result tables. Check the exit code and `analysis-status.json`.

## Run a synthetic example

Save these tab-separated tables as `counts.tsv` and `prior.tsv`.

```tsv
sample	mutation	DP	NV
example	v1	14	3
example	v2	21	10
example	v3	9	0
```

```tsv
mutation	k	m	n
v1	1	1	3
v1	2	1	7
v1	2	2	4
v2	1	1	1
v2	2	1	2
v2	2	2	5
v3	1	1	8
v3	2	1	3
v3	2	2	1
```

```sh
java -jar omicsmatic.jar incommon fit --counts counts.tsv --prior prior.tsv --purity 0.6 --purity-error 0.1 --alpha-eta 4 --beta-eta 0.5 --k-max 2 --out fit
```

Expect the three joint calls `(2,1)`, `(2,2)` and `(1,1)` in mutation order, a mean purity near 0.48212 and a mean per-copy rate near 7.99051. These example priors are illustrative.

## Prepare a sample

Use one row per mutation with a unique identifier. Supply the complete set analyzed together in the sample. Splitting the mutations changes the inference because they share purity and rate. `DP` is positive integer total depth and `NV` is integer variant depth from zero through `DP`.

- Provide the purity prior mean as a fraction in (0, 1). Its standard deviation defaults to 0.05. Its variance must be positive and smaller than the mean times one minus the mean.
- Supply `--alpha-eta` and `--beta-eta` as the gamma **shape and rate**. For the authors' tables use `alpha_eta` and `beta_eta` from the relevant tumor type in `priors_eta`, with the upstream PANCA fallback.
- For each mutation provide every pair of total copies `k` and mutant copies `m` with `1 <= m <= k <= k-max` once. The default maximum is 8, giving 36 rows per mutation. Use positive Dirichlet weights from the lowercase `n` column. Rows may be unordered. The authors' [prior resolver](https://github.com/caravagnalab/INCOMMON/blob/9255146e1d667c168bd0ac777889b939b26f70d4/R/utils_new.R) selects gene and tumor type, then gene and PANCA, then an aggregate by gene role or overall if the role is unknown. Resolve these priors before running Java. In particular, check the tumor classification, gene mapping and panel coverage model.

`sample.tsv` contains posterior means and medians of purity and per-copy read rate (eta). `states.tsv` gives the marginal posterior probability of each joint state per mutation. `calls.tsv` reports the highest-probability pair and its probability. Exact ties use ascending `k`, then `m`. The authors' [classify routine](https://github.com/caravagnalab/INCOMMON/blob/9255146e1d667c168bd0ac777889b939b26f70d4/R/classify.R) calls the continuous medians `purity_map` and `eta_map`, and uses the most frequent sampled pair for the discrete call. Its median of draw-specific `z_km` values has a different meaning from the integrated probabilities reported here.

## Calculation and limits

The [upstream Stan model](https://github.com/caravagnalab/INCOMMON/blob/9255146e1d667c168bd0ac777889b939b26f70d4/inst/cmdstan/model.stan) uses a beta prior on purity `p`, a gamma prior on rate `x`, and one Dirichlet simplex per mutation. For each state let `D = 2(1-p) + kp`. Total depth has Poisson mean `xD`. Variant depth given total depth has binomial probability `mp/D`. Each simplex enters a single likelihood linearly and integrates to its prior mean. The resulting state factor at fixed purity is proportional to

```text
(n / sum_of_n_for_mutation) * (mp)^NV * (D-mp)^(DP-NV)
```

For any joint assignment the conditional gamma shape is `alpha_eta + sum(DP)`. Its rate is `beta_eta + sum(D)`. Integrating out the common rate contributes the conditional rate raised to the negative conditional shape. Forward and backward sums by total copy count evaluate state marginals without enumerating the whole assignment space. These reductions are exact for the stated model. The remaining purity integration is numerical.

Java uses log probabilities and midpoint quadrature on logit purity from -32 to 32, including the change of variable. The purity median interpolates within a cell. Bisection on the conditional gamma mixture yields the eta median. `--nodes` defaults to 4096 and accepts even values from 256 to 65536. The command checks normalization, endpoint mass, peak concentration and imbalance of alternating nodes. These checks cannot guarantee convergence. For `M` mutations, maximum `K` from 1 through 100 and width `W = 1 + M(K-1)`, the command requires `nodes * W <= 10000000` and `nodes * M * W * K <= 500000000`.

Coverage starts with prepared tables. Prior training and lookup, mutation filtering, CmdStan chains, diagnostics, predictive checks, gene dosage categories and clinical outcome analyses are outside this command. No patient-level clinical claims follow from this comparison.

## Reproduce verification

Use a source directory containing the raw bytes of `inst/cmdstan/model.stan`, `R/classify.R`, `R/utils_new.R` and `data/MSK_PAAD_output.rda` from [revision 9255146](https://github.com/caravagnalab/INCOMMON/tree/9255146e1d667c168bd0ac777889b939b26f70d4). Disable line-ending conversion when obtaining the files. The verifier checks their SHA-256 digests. The [paper's archived release 2.0.1](https://doi.org/10.5281/zenodo.20347233) and this revision share identical model, classifier and public example bytes. The utility file differs in CmdStan loading and documentation examples. The verifier pins the specified revision.

Run with Python 3, base R, an executable Java path and a packaged JAR. Choose a new work directory and receipt. Keep the work directory private. The receipt records aggregate comparisons and hashes.

```sh
python docs/literature/incommon/verify.py --java /path/to/java --jar omicsmatic.jar --rscript /path/to/Rscript --source /path/to/INCOMMON --work checks-incommon --receipt incommon.json
```

- [The independent R calculation](incommon/reference.R) enumerates all 27 assignments for the synthetic example. It evaluates the original binomial and Poisson densities and integrates with adaptive quadrature. Absolute errors must be below 1e-8 for the nine state probabilities, both means and the eta median, and 1e-5 for the interpolated purity median.
- [The verifier](incommon/verify.py) uses the first five whole samples in the public MSK PAAD fitted example with two to five mutations and complete gene-specific tumor or PANCA priors. Selection ignores posterior results. All 16 state calls matched. Maximum absolute purity median difference was 0.005213 or less and maximum relative eta median difference was below 0.478%. Doubling the grid changed state probabilities by less than 1e-12 in the tested run. Regression bounds are 0.01 for the absolute purity and relative eta differences, 1e-7 for state probability changes and 1e-4 for purity median changes on grid refinement.
- The saved example records four chains, 1000 warmup and 2000 sampling iterations. The pinned classifier defaults to four chains, 500 warmup and 1000 sampling iterations. Validation used the saved fits. No fresh CmdStan execution, convergence diagnostic or full cohort replication was performed. The verifier also checks missing and malformed inputs, prominent remediation and absence of partial tables.
