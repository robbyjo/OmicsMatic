# Tracer posterior diagnostics

Use `tracer summarize` to estimate the effective sample size (ESS) of parameters from a sampled posterior. Use `tracer plot` to inspect their sampling history and marginal distribution. Both commands run in Java on plain or gzipped scalar trace logs.

```sh
java -jar omicsmatic.jar tracer summarize --log primates.log --ess-threshold 200 --out diagnostics
java -jar omicsmatic.jar tracer plot --log primates.log --parameter TreeHeight --out tree-height
```

Read `chains.tsv` first to check the state range and burn-in. By default, each chain drops `floor(floor(last_state / 10) / sampling_interval)` rows. Supply `--burnin-states N` to set burn-in explicitly in chain-state units. In `ess-check.tsv`, an ESS of exactly 200 fails the example's strict threshold. An undefined ESS yields `NA`. Inspect traces and agreement across independent chains when assessing convergence. [Summary tables and warnings](NATIVE.md) · [Plot guide](PLOTS.md)

To compare replicates, make a text file with one log path per line. Paths are relative to the list file. The following example produces per-chain summaries and a pooled estimate for compatible chains. Check their provenance and review individual estimates before using the pooled result.

```sh
java -jar omicsmatic.jar tracer summarize --logs runs.txt --combine true --ess-threshold 200 --out replicates
```

## Published uses and validation

A human population study in *Nature* (P041) reports using Tracer 1.7 and an ESS threshold above 200 for its mitochondrial analysis. The study's original posterior chain was unavailable for numerical replay. P002 supplies a second, bibliographic method attribution. The catalog records the evidence for each use. A separate supplement search covered 14 PDF attachments from six human population and ancient-DNA studies, including optical character recognition of all 24 image-only pages. [P041 Supplementary Note 7, PDF page 25](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf#page=25) · [Catalog evidence](SOURCE-ROLES.json) · [Supplement coverage](SUPPLEMENT-SCREEN.json)

On two published primate tutorial traces, 11 of 25 parameters passed ESS > 200 in the shorter log and all 25 passed in the longer log. Across the qualification cases, 2,534 numerical values agreed exactly with each of Tracer 1.7.0, 1.7.1 and 1.7.2. The original-release comparison records version-dependent behavior for constant parameters. [Original release results](ORIGINAL.md) · [Packaged Java checks](BUILD.json) · [Reference files and restoration](REFERENCES.json)

**If a run is skipped or fails**, read the console diagnostic and `WARNINGS.md` when an output directory was created. Exit 3 indicates a missing input. Restore the indicated file and retry. Exit 2 indicates an invalid request or input. Correct the reported issue and use a fresh output directory. [Detailed handling](NATIVE.md)
