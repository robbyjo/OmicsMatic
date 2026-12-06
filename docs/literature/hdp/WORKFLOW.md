# Hierarchical Dirichlet-process mutational signatures

OmicsMatic can sample an original `hdp` 0.1.5 model, extract and align components from existing chains, calculate posterior summaries in Java, and assign relative signature probabilities to individual mutations. A sample can be a tissue specimen or a phylogenetic branch. Include its ancestors in the node table so the model shares information through the intended hierarchy. [Original package](https://github.com/nicolaroberts/hdp/tree/c78989b537a3b1c677a10df6c23725dca10bdac5) · [Studies and validation](PAPERS.md)

## Fit or extract

```sh
java -jar omicsmatic.jar hdp sample-original \
  --counts observations.tsv --nodes hierarchy.tsv --chains seeds.tsv \
  --initial-clusters 10 --burnin 5000 --draws 50 --space 200 \
  --rscript /path/to/Rscript --r-library /path/to/R-library --out sampled

java -jar omicsmatic.jar hdp extract-original \
  --posterior sampled/posterior.rds --categories sampled/categories.tsv \
  --nodes sampled/node-labels.tsv --cos-merge 0.90 --min-sample 1 --out extracted

java -jar omicsmatic.jar hdp summarize --category-counts extracted/category-counts.tsv.gz \
  --dp-counts extracted/dp-counts.tsv.gz --out java-summary
```

The first command shows the vignette's sampling settings. Choose the chain count, burn-in and spacing for your study. Use `sample-original` to save expensive chains before extraction. `fit-original` runs sampling and extraction together. `extract-original` also accepts a trusted original RDS containing an `hdpSampleChain`, an `hdpSampleMulti`, or a list of chains. When supplying a list, select independent chains for the same study model, with the same category order, frozen priors and concentration hyperparameters. The original extraction routine uses the first chain's sampling seed to align clusters. [Original examples and diagnostics](https://github.com/nicolaroberts/hdp/blob/c78989b537a3b1c677a10df6c23725dca10bdac5/vignettes/mutation_signatures.Rmd)

| Input | Format and ordering |
| --- | --- |
| `--counts` | Tab-separated header `sample`, then the named mutation categories. Each sample row contains nonnegative integer counts. |
| `--nodes` for fitting | Header `node`, `parent`, `cp`. List one root with parent `.` first. List each parent before its children. Each sample ID in the count table must name a node. Positive consecutive group IDs starting at 1 index the shared concentration parameters. |
| `--chains` | Header `chain`, `activation_seed`, `sampling_seed`. Each row defines one chain. Provide distinct activation seeds and distinct sampling seeds across chains. |
| `--priors` | Optional header `signature`, then the same ordered categories as the count table. Each prior row sums to one within the package tolerance of 0.001. Provide `--prior-pseudocount` for the common weight across signatures. `--prior-seed` defaults to 1. |
| Extraction sidecars | Single-column files headed `category` and `node` respectively. Supply the original axis order. The node list includes the root, any frozen prior nodes and grouping nodes. Fitting emits both files. The saved S4 object alone cannot verify biological label order. |

To fit an existing study initialization, replace the count and hierarchy inputs with `--state original-state.rds --categories categories.tsv --nodes node-labels.tsv`. Keep the chains and sampling settings. The worker activates the held-out nodes in each chain. Frozen priors, active ancestors and original hyperparameters remain in the supplied state. This also supports study-specific category pseudocounts or concentration priors that vary by group.

The prior option places a common parent above the study root and the frozen prior nodes. The prior root uses concentration group 1, the frozen priors share group 2 and the study groups start at 3. In a de novo fit the study root is the model root. The symmetric category pseudocount `--hh`, gamma concentration shape `--alphaa`, gamma rate `--alphab` and concentration update count `--cpiter` each default to 1. Set `--initial-clusters` to the actual value passed to the original `dp_activate`. A study script can add the prior count to its own initial-cluster parameter. The worker checks realized category counts at each observed node and each frozen prior.

`posterior-draws.tsv.gz` contains the sampled cluster counts and concentration parameters. `likelihood.tsv.gz` retains each chain's likelihood trace, including burn-in. `chain-settings.tsv` records seeds, burn-in, draws and spacing. Use all three to assess between-chain agreement and trends before interpreting components. Original extraction writes category and DP distributions, the aligned count draws and the proportion explained. The native command takes the aligned count draws as input. Preserve component zero and undefined intervals when reporting confidence. [Java summary definitions](NATIVE.md)

## Single-mutation attribution

```sh
java -jar omicsmatic.jar hdp attribute --profiles signature-profiles.tsv \
  --exposures sample-exposures.tsv --observations mutation-contexts.tsv --out attribution
```

The profile header starts with `category` and the exposure header starts with `sample`. Both tables must contain the same distinct signature names. Java matches the columns by name. For sample *s* and category *c*, each signature's probability is proportional to its profile value for *c* multiplied by its exposure in *s*. Use category probabilities and comparable exposure values on the scale used by the study. The output header follows the profile signature order. An observation file has columns `sample` and `category`. Output rows preserve its order and repetitions, allowing results to be joined back to the original mutation records by position. Omitting the observation file yields every sample–category combination. A zero denominator yields `NaN` for every signature and a warning with the affected row count. [P036](https://doi.org/10.1038/s41586-025-09792-4)

For example, if a measured category has profile probabilities 0.25 and 0.50 for two signatures, and a sample has respective exposures 12 and 2, the signature weights are 3 and 1. The output probabilities are 0.75 and 0.25. Include every signature in the desired denominator. If an author omits an unassigned component from a published table, normalizing the displayed components gives probabilities conditional on that displayed set. [Treatment-study validation](PAPERS.md)

## Runtime and warnings

**Exit 3 — analysis skipped.** Supply the file named in `WARNINGS.md` or install the original R package and its dependencies in a library visible to the chosen `Rscript`. The original code and build instructions are available from the authors. The inherited C sampler carries research and education terms. The original runtime qualification records the actual compilers and libraries. [Source and license](https://github.com/nicolaroberts/hdp/blob/c78989b537a3b1c677a10df6c23725dca10bdac5/LICENSE) · [Runtime qualification](ORIGINAL.md)

**Fresh fits with prior signatures require a compatible R installation.** The original initializer passes a matrix to a test that expects a single class. Use the qualified R 4.0.5 environment. R 4.6.2 supports extraction from previously sampled prior-conditioned chains. The original prior constructor also uses a vector-to-diagonal conversion that assumes at least two signatures. The client checks the rounded category totals because upstream can silently simplify equal-sized samples. See the recorded versions and controls before changing runtimes.

**Exit 2 — analysis failed.** Inspect `runtime-error.txt`, `runtime.log` and `WARNINGS.md`. Correct axis order or dimensions, hierarchy, inputs, model settings or the reported runtime failure. Retry in a fresh output directory. `--timeout-seconds` sets a wall-clock limit for the R process. Its default of zero allows long scientific jobs to finish. Retain `manifest.yaml`, `runtime.tsv` and `installed-hdp-files.tsv` alongside scientific results to identify the inputs and the actual installed runtime.
