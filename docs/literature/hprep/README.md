# HPRep replicate concordance

HPRep measures how similarly two HiChIP or PLAC-seq libraries capture contacts at the same genomic distance from an anchor. In the developing human cortex study, the authors used it to compare biological replicates of four glial cell types. The study reports correlations greater than 0.9 among replicates after sampling roughly ten million usable reads per library. [Cortex study](https://doi.org/10.1038/s41586-026-10987-6) · [HPRep methods](https://doi.org/10.3390/cimb43020082)

## Run HPRep

1. Prepare chromosome-specific MAPS `reg_raw` tables and the peak anchor list for each library. Each chromosome needs separate AND and XOR tables. In the AND class both bins overlap anchors. In the XOR class one bin does.
2. Normalize each library using the original positive-Poisson model or the explicitly requested negative-binomial model. Supply the original R script and its required packages. Inspect the fitted counts and diagnostics before scoring.
3. Create a tab-separated manifest with columns `sample`, `normalized` and `anchors`. Each row describes one library. Relative paths resolve from the manifest directory.
4. Run Java scoring with a documented fixed smoothing width, or train the width on chromosome 1 using two named libraries and a seed. Compare each pair within each chromosome. [Scoring inputs, examples and output columns](NATIVE.md)

```sh
java -jar omicsmatic.jar hprep original-normalize --reg-dir library-regression-tables \
  --sample library_A --script /path/to/HPRep/bin/HPRep/normalize_bins.R \
  --resolution 10000 --chromosomes 22 --out normalized-A

java -jar omicsmatic.jar hprep score --samples samples.tsv --resolution 10000 \
  --range 1000000 --chromosomes 22 --tune-first library_A --tune-second library_B \
  --seed 12345 --out native-scores

java -jar omicsmatic.jar hprep original --samples samples.tsv --resolution 10000 \
  --range 1000000 --chromosomes 22 --tune-first library_A --tune-second library_B \
  --seed 12345 --script /path/to/HPRep/bin/HPRep/HPRep.R --out original-scores
```

The seed, tuning pair and bin width above are example settings. The upstream authors recommend a pair from different biological conditions for tuning when available. Within each distance stratum HPRep drops entries where both samples are zero. The final score is a weighted average across strata. Java writes the actual trials used to choose the smoothing width, so runs with different tuning settings can be compared. [Original manual](https://github.com/yunliUNC/HPRep/tree/e4182f2cd828cfba46c9587a3894f752fafbfa82)

**Skipped analysis (exit 3).** Read the run diagnostic and restore the named input, script or R package. For an original run, use source from the documented revision and an R installation that can load its dependencies. **Failed analysis (exit 2).** Check the reported chromosome and library, input columns, model fit, and whether both tuning libraries contain usable chromosome 1 data. Correct the cause and retry in a fresh output directory. Record any change of regression family.

## Published software benchmark

The developers supply a reference table for four mouse PLAC-seq libraries at 10-kb resolution. Java selected smoothing width seven with the supplied seed and calibration pair. All 114 chromosome-specific scores matched the published table within 1.56 × 10⁻¹⁵. The comparison covers six library pairs and 19 autosomes. [Original example results](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/example/example.results.txt) · [Measured comparison](PUBLISHED-BENCHMARK.json)

## What the paper provides

The Methods distinguish the replicate comparison at roughly ten million usable reads per library from significant-interaction calling on roughly 60 million usable AND/XOR reads per merged cell type. The reported 2-kb resolution and 2-Mb range apply to MAPS interaction calling. The paper leaves the HPRep bin width, smoothing width, calibration pair, software version and random seed unspecified. The original HPRep script accepts a minimum bin width of 5 kb. [Study methods](https://doi.org/10.1038/s41586-026-10987-6) · [Original software](https://github.com/yunliUNC/HPRep/tree/e4182f2cd828cfba46c9587a3894f752fafbfa82)

Extended Data Fig. 1f shows a 12-by-12 heatmap with a color scale. It displays library labels and clustering, without numerical coefficients in the cells. The authors’ code README calls the panel 1d. Supplementary Table 1 connects the published replicate labels to all 12 public library identifiers. The first microglia library, IJ361, pooled material from three individuals. The table records processing depth and MAPS settings. An exact comparison for the 66 distinct library pairs shown would require the authors’ numerical HPRep output. [Panel audit](P046-FIGURE.json) · [Figure-label and library crosswalk](P046-LIBRARIES.tsv) · [Source PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/PMC13668669.1.pdf)
