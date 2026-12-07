# Comparison with the released Tracer statistics

The historical short primate run passed the Australian mitochondrial study’s strict ESS cutoff for 11 of 25 parameters. The longer published run passed for all 25. Each of the three original Tracer releases returned the same result. P041’s Supplementary Note 7 specifies Tracer v1.7 and effective sample sizes exceeding 200. Its underlying chains remain governed, so these results validate the calculation on an independent, openly licensed mitochondrial tutorial. [P041 article and supplements](https://doi.org/10.1038/s41586-023-06831-w) · [Public tutorial](https://taming-the-beast.org/tutorials/Introduction-to-BEAST2/)

| Original tutorial input | Logged draws | State interval | Retained draws | Parameters with ESS >200 | Posterior ESS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Historical short | 5,001 | 200 | 4,501 | 11/25 | 260.968 |
| Historical long | 10,001 | 1,000 | 9,001 | 25/25 | 2,387.230 |
| Updated short | 5,001 | 200 | 4,501 | 10/26 | 277.130 |

The authors provided these three complete files. The two historical files use the same 12-primate tutorial and include its human–chimpanzee ancestral age. The later tutorial revision changed its model and trace schema. A separate technical check selects seven identically named log-density columns from each short file and exercises the original program’s combined-chain statistics on their retained draws. Five and four of the seven pass individually, and six pass in the combined display. Assess biological comparability of independently produced chains before pooling analyses. The full historical short and long runs have different sampling intervals, which all three original releases reject for joint analysis. [Historical tutorial files](https://github.com/Taming-the-BEAST/Introduction-to-BEAST2/tree/816c32c66ee2ff7e18f0cf6bb93f4a657a9cc72e/precooked_runs) · [Later tutorial files](https://github.com/Taming-the-BEAST/Introduction-to-BEAST2/tree/5bd82fa6a0dae938934a52b031922a640972b3b0/precooked_runs)

## Original estimates and edge cases

The comparator loads the original authors’ distributed `lib/tracer.jar` from each Linux archive for 1.7.0, 1.7.1 and 1.7.2. It calls `LogFileTraces.loadTraces`, `analyseTrace` and `getCorrelationStatistics` for each input, and `tracer.traces.CombinedTraces` for combined runs. The reference estimates come directly from those binaries. Its outputs include the mean, Monte Carlo standard error, standard deviation, variance, order statistics, geometric mean where defined, 50% and 95% HPD intervals, 95% equal-tail interval, autocorrelation time and effective sample size. The categorical and integer checks also exercise mode and frequencies. [Original releases](https://github.com/beast-dev/tracer/releases) · [Tracer documentation](https://beast.community/tracer) · [Scientific comparison](ORIGINAL-COMPARISON.json)

Across ten input cases, the packaged tool matched all 2,534 comparable numerical fields exactly against each original release. Each comparison covered 151 retained parameter rows and 69 category-frequency rows, with every applicable strict ESS decision matching. In the categorical boundary case, the common label accounts for 190 of 200 draws and exhausts the 95% credible set. [Numerical results by release and input](ORIGINAL-COMPARISON.json)

- Tracer’s default burn-in is one tenth of the final logged state. The short run discards 500 draws and the long run discards 1,000. An explicit burn-in of 100,099 states on the historical short log still discards 500 draws because the source uses integer division by the 200-state sampling interval.
- A 200-draw alternating control returns ESS exactly 200. The strict paper criterion excludes it. Inspect traces and compare runs when judging convergence.
- On a constant trace of 2.5, Tracer 1.7.0 returns ACT 0 and ESS 1. Releases 1.7.1 and 1.7.2 return undefined ACT and ESS. Some internal slots for constant or categorical values contain zero without an initialized statistic. The native summary designates unavailable fields as `NA` and warns on a constant trace.
- In a designed two-chain check, the same category names first occur in different orders. When 1.7.2 pools integer category codes using the first chain’s names, it reports 160 forest, 159 grass and 163 lake observations. Counting the two input chains by their category names gives 156, 162 and 164. The CLI preserves the two single-chain frequency tables and warns when it omits this ambiguous combined category. The corresponding numerical traces still combine.

## Reproduce the comparison

Restore the seven public objects with the exact generation-scoped commands in the manifest. Each object was read back in full and checked against its SHA-256. Five objects have new immutable locations and two reuse prior verified generations. The three software distributions together contain the original runtime JARs with the matching SHA-256 values in the comparison receipt. [Reference restoration](REFERENCES.json)

```bash
# Run in a clean Linux directory with Java, javac and Python 3.
# Put the recovered originals under refs/ using the filenames from REFERENCES.json.
for v in 1.7.0 1.7.1 1.7.2; do
  member=$(tar tzf "refs/Tracer_v${v}.tgz" | awk '/(^|\/)lib\/tracer\.jar$/ {print}')
  tar xOzf "refs/Tracer_v${v}.tgz" "$member" > "refs/Tracer_v${v}_tracer.jar"
done
python3 "$REPO/tools/literature/tracer/original_cases.py" refs source
python3 "$REPO/tools/literature/tracer/original_compare.py" \
  source "$OMICS_JAR" native comparison.json
```

Both comparison drivers require new output directories. The first provides complete row-level source estimates, category counts and original rejection messages. The second invokes the user-facing command, verifies the full parameter list and checks each applicable statistic against each release. [Original analysis driver](../../../tools/literature/tracer/original_cases.py) · [Packaged comparison driver](../../../tools/literature/tracer/original_compare.py)
