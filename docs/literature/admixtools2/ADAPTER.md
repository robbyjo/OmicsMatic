# Running ADMIXTOOLS 2

OmicsMatic's six `*-original` commands invoke the R package **admixtools 2.0.0**, released under tag **v2.0.1**, from commit `b9be65b5e62144c94467ac7868b754a6a00b0e68`. The package is GPL-3. Its fitted objects and tables retain the original statistics, model identifiers and uncertainty. `graph-constraints` runs in Java and reports the maximum number of admixture events on root-to-leaf paths. For historical C executables, use the separate `admixtools` family. [Upstream release](https://github.com/uqrmaie1/admixtools/tree/b9be65b5e62144c94467ac7868b754a6a00b0e68)

## Install and select R

Restore the tested software and dependencies using the original runtime record in this directory. To install from the immutable source checkout into your own library, install its DESCRIPTION dependencies, including the compiled R dependencies, then run the following commands.

```sh
R CMD INSTALL --library=/path/to/R-library /path/to/admixtools-b9be65b5e62144c94467ac7868b754a6a00b0e68
R_LIBS=/path/to/R-library Rscript --vanilla -e 'stopifnot(as.character(packageVersion("admixtools"))=="2.0.0"); invisible(lapply(c("admixtools","jsonlite","digest","igraph"),loadNamespace))'
```

Use `--rscript /absolute/path/to/Rscript` and optionally `--r-library /absolute/path/to/R-library`. The adapter also recognizes `ADMIXTOOLS2_RSCRIPT`, the installed Linux launcher `~/.local/opt/omicsmatic/admixtools2/2.0.0/bin/Rscript` and system `Rscript`, in that order after the command-line option. At launch it verifies the package version, a recorded Git commit when present, and twelve pinned R function signatures/bodies. This protects against another snapshot with the same package version. RDS readers accept trusted local scientific objects.

## Inputs

Genotype input uses a prefix and its complete Eigenstrat or PLINK triplet. Supply one population label per line for `--populations`, `--left` and `--right`. Population spelling and order matter. For model fitting, select one of the following inputs.

| Option | Required input |
| --- | --- |
| `--geno-prefix PREFIX` | Genotypes and release-matched population definitions in the corresponding sidecars |
| `--f2-rds FILE` | Original numeric population × population × genomic block array, with ordered population labels and source block-length labels |
| `--f2-dir DIR` | Original directory created by `admixtools::extract_f2` with its population-pair and block metadata |

Graphs accept an original qpGraph text file, a TSV with first columns `from` and `to`, or an original igraph, edge matrix or data-frame RDS. The source can use `lower` and `upper` edge bounds where applicable. A TSV filename ends in `.tsv` or `.tsv.gz`. Two compared graphs must have the same leaves. Constraints use a TSV with `pop`, `min`, and `max`. Enter `NA` for an open endpoint. The source counts the maximum number of two-parent nodes on any ancestral path to the named leaf. A maximum of zero excludes admixture anywhere on its path. Dates and archaeological priors require separate evaluation.

## Commands

In the examples, `RUN` stands for `java -jar omicsmatic-0.4.1.jar admixtools2`. Every output path must be new. Original commands accept `--seed N` to set the R RNG and `--timeout-seconds N` to limit elapsed time. Without these options the upstream defaults apply.

```sh
RUN f2-original --geno-prefix panel --populations pops.txt --maxmiss 0.2 --out blocks
RUN qpadm-original --geno-prefix panel --target Target --left sources.txt --right outgroups.txt --allsnps true --return-f4 true --out adm
RUN qpwave-original --f2-rds blocks/f2-blocks.rds --left full-left.txt --right outgroups.txt --out wave
RUN qpgraph-original --f2-dir precomputed --graph scaffold.graph --numstart 20 --seed 123 --out fitted
RUN find-graphs-original --f2-rds blocks/f2-blocks.rds --populations pops.txt --outpop Outgroup --numadmix 1 --max-admix 2 --admix-constraints constraints.tsv --stop-gen 100 --seed 123 --out search
RUN compare-graphs-original --f2-rds blocks/f2-blocks.rds --graph a.tsv --graph2 b.tsv --nboot 100 --numstart 20 --seed 123 --out compared
RUN graph-constraints --graph a.tsv --admix-constraints constraints.tsv --out topology
```

| Operation | Source and result |
| --- | --- |
| `f2-original` | `f2_from_geno` returns the original block object in `f2-blocks.rds`. `blocks.tsv` and `populations.tsv` identify its axes. Options include `--blgsize`, `--maxmiss`, `--minmaf`, `--maxmaf`, `--maxmem`, `--auto-only`, `--adjust-pseudohaploid`, `--afprod`, `--transitions`, `--transversions` and `--remove-na`. The returned statistic follows the requested source settings, including the allele-frequency-product option. |
| `qpadm-original` | Original weights and rank tests in `weights.tsv`, `rankdrop.tsv` and `result.rds`. Additional source components are emitted when available. Source options include `--constrained`, `--fudge`, `--fudge-twice`, `--boot`, `--getcov`, `--return-f4` and `--allsnps`. For genotype input `--blgsize` and `--auto-only` configure site selection. |
| `qpwave-original` | Uses original `qpwave`; supplying quartet-specific SNPs or genotype filter overrides invokes its underlying `qpadm(target=NULL)` path. `rankdrop.tsv` and `result.rds` contain original rank tests. Additional controls are `--fudge`, `--boot` and `--constrained`. |
| `qpgraph-original` | Original `qpgraph` results in `score.tsv`, `edges.tsv`, `f3.tsv` and `result.rds`. Fit options include `--numstart`, `--diag`, `--diag-f3`, `--lsqmode true\|false\|2`, `--constrained`, `--f3basepop`, `--allsnps` and `--return-fstats`. |
| `find-graphs-original` | Runs upstream `find_graphs`. `models.tsv` describes each generation/candidate, score, ancestry and constraint status. `edges.tsv` identifies every fitted candidate by replicate and model. `best-graph.rds` and `best-edges.tsv` represent the best finite eligible candidate; `result.rds` preserves the full original return, one list entry per independent search when repeating. |
| `compare-graphs-original` | Calls `qpgraph_resample_multi` with both graphs on the same bootstrap blocks, then `compare_fits`. `paired-scores.tsv` preserves train and held-out scores. `comparison.tsv` returns the source estimate and uncertainty. `--score-type test` is the default; `train` compares in-sample scores. At least two bootstraps are required. `result.rds` preserves both original resampled fits and comparison. |

Use `--allsnps true` only with genotypes. It computes each requested quartet on its available markers. A precomputed population-pair array cannot recover those site sets. The released method's rank-test P value tests a rank restriction, and the admixture weights and their uncertainty depend on populations, marker selection and covariance. An unconstrained fit can legitimately produce weights outside zero to one.

For a search from a fixed admissible topology, pass `--init-graph`; the original infers the initial admixture count and outgroup from that graph. Without an initial graph, `--numadmix` configures the starting count, and `--max-admix` caps changes when enabled. Additional controls include `--numgraphs`, `--stop-gen2`, `--stop-score`, `--stop-sec`, `--plusminus-generations`, `--reject-f4z` and `--opt-worst-residual`. P071 calls its search “findGraphs” and reports a stop setting of 100 generations. The verified R API exports `find_graphs`. P180's 250 reported replications correspond to `--replicates 250` independent searches. The R RNG advances between replicate calls. Use `--numstart` for optimizer starts and `--nboot` for paired block resamples in the operations that accept them. The lowest search score can depend on the seed and stopping parameters. A comparison of identical score vectors can return the upstream empirical P-value floor; the warning identifies this tie.

## Runtime evidence and recovery

`analysis-status.json` contains `exit_code` and `status`. On success, `original-result.json` identifies the invoked R function, settings, metrics and SHA-256 of every promoted scientific product. `runtime.log` holds original messages, and `WARNINGS.md` identifies issues including discarded/nonfinite observations or unreportable estimates when reported. Input snapshots cover full genotype triplets, original graph/list inputs and every regular file in a precomputed input directory. Choose a new output directory outside the precomputed input for a clean restore layout.

- **0** means the requested source fit produced checked products. Read all warnings and inspect returned rank tests, blocks, edge residuals and constraints before interpreting it.
- **3** means an input, executable, dependency or the pinned R implementation was unavailable. Restore the named input or install the pinned package into the selected R library, then use a new output path.
- **2** means input validation, the original statistical analysis or scientific postflight failed. Review `WARNINGS.md`, `runtime-error.txt` and `runtime.log` if present, check population overlap, marker informativeness and valid degrees of freedom, and retry in a new directory. Failed and skipped analyses publish only diagnostics.

Direct source reconstruction and run parameters are in `tools/literature/admixtools2/adapter_checks.R` and `adapter_diagnostics.py`. The independent upstream fixture suite and the two applied study controls are documented in this directory. [Upstream method documentation](https://uqrmaie1.github.io/admixtools/)
