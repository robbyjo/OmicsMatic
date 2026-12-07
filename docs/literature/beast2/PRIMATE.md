# Six-primate posterior regression checks

Two of the BEAST 2.6.0 authors' original regression models use 768 aligned positions from human, chimpanzee, bonobo, gorilla, orangutan and siamang. One uses an uncorrelated lognormal relaxed clock. The other tests a Bayesian skyline prior. These controls exercise two model components reported in the human mitochondrial catalog study. Each control has its own original XML and its own published numerical expectations. [Relaxed-clock XML](https://github.com/CompEvol/beast2/blob/0c8adafd01daf237fd0320f643c6a04c08cfa78b/examples/beast2vs1/testUCRelaxedClockLogNormal.xml) · [Skyline XML](https://github.com/CompEvol/beast2/blob/0c8adafd01daf237fd0320f643c6a04c08cfa78b/examples/beast2vs1/testBSPNoClock.xml)

We ran each unchanged 10-million-state XML directly with the original engine at seeds 128 and 129, then used the packaged adapter at seed 128. BEAST's framework declares seed 128. Seed 129 provides a separate check on Monte Carlo variability. Both XMLs request parameter traces and a final state checkpoint. Their logs contain no sampled trees. The 12-primate calibrated tutorial separately checks complete posterior trees. [Original regression framework](https://github.com/CompEvol/beast2/blob/0c8adafd01daf237fd0320f643c6a04c08cfa78b/src/test/beast/beast2vs1/TestFramework.java) · [Calibrated tutorial](ORIGINAL.md)

| Model | States logged | States retained after 10% burn-in | Parameters per log record | Packaged values identical to seed-matched direct run |
| --- | ---: | ---: | ---: | ---: |
| Bayesian skyline | 10,001 | 9,001 | 17 | 170,017 / 170,017 |
| Uncorrelated lognormal clock | 1,001 | 901 | 26 | 26,026 / 26,026 |

With both seeds, all 16 skyline and 14 relaxed-clock reference means fell within the release's tolerance of twice the sum of the published and observed Monte Carlo standard errors. Across all 60 parameter/seed comparisons, the smallest effective sample size was 384, above the upstream criterion of 100. The independent calculation applied the original 2,000-lag cap and positive paired autocovariance stopping rule. The full comparison retains each mean, Monte Carlo standard error, effective sample size and source target. [Clock expectations](https://github.com/CompEvol/beast2/blob/0c8adafd01daf237fd0320f643c6a04c08cfa78b/src/test/beast/beast2vs1/ClockModelTest.java) · [Skyline expectations](https://github.com/CompEvol/beast2/blob/0c8adafd01daf237fd0320f643c6a04c08cfa78b/src/test/beast/beast2vs1/TreePriorTest.java) · [All results](PRIMATE-COMPARISON.json)

For example, the seed-128 relaxed-clock rate coefficient of variation averaged 0.1540 (Monte Carlo standard error 0.00448), compared with the upstream expectation of 0.1565. The seed-128 skyline root height averaged 0.06211 in the XML's own time scale, compared with 0.06219 in the source. These values describe the six-primate controls. [Original settings and results](PRIMATE-COMPARISON.json)

## Reproduction

Restore the nine reference files to `$REFS` and the original 2.6.0 application JAR to `$BEAST_JAR` using the generation-pinned commands. Supply absolute paths for `$REFS`, `$BEAST_JAR`, `$OMICS_JAR` and a new `$WORK` directory. Run the shell block from the repository root. The 2.6.0 engine keeps the literal `$(seed)` in the two original trace filenames, so each command uses its own directory. [Reference generations](PRIMATE-REFERENCES.json) · [Original runtime recovery](ADAPTER.md)

```sh
mkdir -p "$WORK/packages" "$WORK/packaged"
for model in testBSPNoClock testUCRelaxedClockLogNormal; do
  for seed in 128 129; do
    group=direct
    if [ "$seed" = 129 ]; then group=independent; fi
    mkdir -p "$WORK/$group/$model"
    ( cd "$WORK/$group/$model" &&
      java -Xmx1g -Djava.awt.headless=true -Dbeast.user.package.dir="$WORK/packages" \
        -cp "$BEAST_JAR" beast.app.beastapp.BeastMain -java -threads 1 \
        -seed "$seed" -statefile run.state "$REFS/$model.xml" >console.txt 2>&1 ) || exit 1
  done
  java -jar "$OMICS_JAR" beast2 run-original --release 2.6.0 --threads 1 --seed 128 \
    --xml "$REFS/$model.xml" --beast-jar "$BEAST_JAR" --out "$WORK/packaged/$model" || exit 1
done
python3 -B tools/literature/beast2/primate_regression.py --refs "$REFS" \
  --direct "$WORK/direct" --independent "$WORK/independent" --packaged "$WORK/packaged" \
  --jar "$OMICS_JAR" --report "$WORK/comparison.json"
```
