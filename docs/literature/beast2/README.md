# BEAST 2 phylogenetic MCMC

Use `beast2 run-original` to run a trusted, self-contained BEAST model and retain its original posterior output. OmicsMatic supports the upstream 2.6.0 and 2.6.7 Java engines used in the reviewed papers. Set the analysis model, chain length and logger frequencies inside the XML. Select the matching engine, seed and number of threads on the command line. [Adapter options and runtime restoration](ADAPTER.md)

```sh
java -jar "$OMICS_JAR" beast2 run-original --release 2.6.0 \
  --beast-jar "$BEAST_JAR" --xml study.xml --seed 128 --threads 1 --out new-result
```

A successful run writes the XML's declared traces and posterior trees under `logs/`, an upstream `run.state` checkpoint, `runtime.log`, and a manifest recording the engine release, input checksum, seed and verified sampling schedule. The adapter checks each requested logger through its final scheduled sample and the checkpoint through the final chain state. Existing results are protected. To summarize a posterior tree sample, pass its tree log to the existing TreeAnnotator command. [TreeAnnotator guide](../treeannotator/README.md)

**When execution is skipped**, read `WARNINGS.md` in the chosen output directory. Exit 3 means an input, matching runtime or model dependency was unavailable. Restore the release JAR or supply a compatible self-contained model and retry in a new directory. Exit 2 reports an invalid input or execution failure. Inspect `runtime.log` when present. A prepared model can also be supplied as `.xml.gz`. [Diagnosis and recovery](ADAPTER.md)

## Evidence

- Four full, release- and seed-matched comparisons use a published calibrated mitochondrial alignment of 12 primates. All 500,100 sampled parameter values, 4,004 ordered trees, and four final checkpoints matched direct execution. [Calibrated tutorial and original author results](ORIGINAL.md)
- Two ten-million-state primate regressions exercise relaxed-clock and Bayesian skyline models, with an additional independent direct seed for each. All 196,043 sampled parameter values matched the project adapter's corresponding direct execution. [Published regression expectations and calculations](PRIMATE.md)
- The historical Australian human mitochondrial analysis used BEAST 2.6.0. Its original XML and samples were unavailable in the study’s public materials. The catalog records the original paper's use and links the separately validated published figure. [Methods and study availability](../treeannotator/PAPERS.md) · [Catalog source audit](SOURCE-ROLES.json)
- The packaged command was checked on Windows and Linux. The Windows benchmark matched 170,017 parameters from the original engine on the same host. [Build and tests](BUILD.json) · [Failure and skip checks](ORIGINAL-DIAGNOSTICS.json)
