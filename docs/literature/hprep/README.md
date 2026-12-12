# HPRep replicate concordance

HPRep measures how similarly two HiChIP or PLAC-seq libraries capture contacts at the same genomic distance from an anchor. In the developing human cortex study, the authors used it to compare biological replicates of four glial cell types. The study reports correlations greater than 0.9 among replicates after sampling roughly ten million usable reads per library. [Cortex study](https://doi.org/10.1038/s41586-026-10987-6) · [HPRep methods](https://doi.org/10.3390/cimb43020082)

## Run HPRep

1. Run the existing `maps prepare` or `maps prepare-original` operation on each library’s long and short FEATHER contacts, genome build covariates and peak BED. The project’s original MAPS splitter and HPRep’s stage-one splitter are byte-identical. Use `hprep anchors` to generate the scored anchor list from the same peak BED. Each chromosome needs separate AND and XOR tables. In the AND class both bins overlap anchors. In the XOR class one bin does.
2. Normalize each library using the original positive-Poisson model or the explicitly requested negative-binomial model. Supply the original R script and its required packages. Inspect the fitted counts and diagnostics before scoring.
3. Create a tab-separated manifest with columns `sample`, `normalized` and `anchors`. Each row describes one library. Relative paths resolve from the manifest directory.
4. Run Java scoring with a documented fixed smoothing width, or train the width on chromosome 1 using two named libraries and a seed. Compare each pair within each chromosome. [Scoring inputs, examples and output columns](NATIVE.md)

```sh
java -jar omicsmatic.jar maps prepare --dataset library_A --bin-size 10000 --autosomes 22 \
  --range 1000000 --peaks peaks.bed --features genome-features.txt \
  --long-dir long-contacts --short-dir short-contacts --out library-regression-tables
java -jar omicsmatic.jar hprep anchors --peaks peaks.bed --resolution 10000 \
  --chromosomes 22 --out anchors-A

java -jar omicsmatic.jar hprep original-normalize --reg-dir library-regression-tables \
  --sample library_A.10k --script /path/to/HPRep/bin/HPRep/normalize_bins.R \
  --resolution 10000 --chromosomes 22 --out normalized-A

```

Repeat the preparation, anchor export and normalization for `library_B`, using its own input and output directories. Save the following as `samples.tsv` alongside both result directories and anchor exports. The separators are tabs.

```tsv
sample	normalized	anchors
library_A	normalized-A/normalized.txt	anchors-A/anchors.txt
library_B	normalized-B/normalized.txt	anchors-B/anchors.txt
```

```sh
java -jar omicsmatic.jar hprep score --samples samples.tsv --resolution 10000 \
  --range 1000000 --chromosomes 22 --tune-first library_A --tune-second library_B \
  --seed 12345 --out native-scores

java -jar omicsmatic.jar hprep original --samples samples.tsv --resolution 10000 \
  --range 1000000 --chromosomes 22 --tune-first library_A --tune-second library_B \
  --seed 12345 --script /path/to/HPRep/bin/HPRep/HPRep.R --out original-scores
```

Use the dataset suffix from the generated regression-table names. For each library, set the manifest’s anchors column to its generated `anchors.txt`. The HPRep helper includes the bin containing each peak endpoint. A peak ending exactly at coordinate 10,000 therefore includes the bin starting at 10,000. Each requested autosome needs at least one peak that crosses a bin boundary. [Anchor preparation and input diagnostics](ANCHORS.md) [MAPS input columns and file names](../maps/WORKFLOW.md) · [Verified original stage-one source](PREPARATION-SOURCE.json)

The seed, tuning pair and bin width above are example settings. The upstream authors recommend a pair from different biological conditions for tuning when available. Within each distance stratum HPRep drops entries where both samples are zero. The final score is a weighted average across strata. Java writes the actual trials used to choose the smoothing width, so runs with different tuning settings can be compared. [Original manual](https://github.com/yunliUNC/HPRep/tree/e4182f2cd828cfba46c9587a3894f752fafbfa82)

**Skipped analysis (exit 3).** Read the run diagnostic and restore the named input, script or R package. For an original run, use source from the documented revision and an R installation that can load its dependencies. **Failed analysis (exit 2).** Check the reported chromosome and library, input columns, model fit, and whether both tuning libraries contain usable chromosome 1 data. Correct the cause and retry in a fresh output directory. Record any change of regression family.

**Positive-Poisson model failure.** On the reconstructed chromosome 1 cortex inputs, VGAM 1.1-14 raised a missing-value error during estimation. The original positive-Poisson model completed for those same libraries with R 3.6.3, VGAM 1.1-3, MASS 7.3-51.4 and data.table 1.12.8. If the error occurs, run the original script in that documented environment and keep the same regression family for a comparable analysis. A negative-binomial run answers a separate model comparison. [Original requirements](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/README.md)

## Prepared-contact comparison

For chromosome 1 of the depth-matched human oRG library IJ356, native MAPS and the author’s HPRep splitter produced the same 28,750 AND and 224,328 XOR bin pairs. Every scientific field agreed within the declared tolerance when matched by genomic coordinates. The native table and pandas 2.2.3 use different row order and unnamed dataframe indexes. Join on the two genomic bin coordinates and anchor class when comparing outputs. [Preparation comparison](PREPARATION-COMPARISON.json)

Applying original positive-Poisson normalization to both preparations produced the same 248,335 fitted contacts. Observed counts were identical. Maximum absolute differences were 3.70 × 10⁻¹³ for expected counts and 2.16 × 10⁻¹³ for normalized counts. Both classes had identical printed AIC and BIC values. [Fit comparison](PREPARATION-FIT.json) · [Scientific archive](PREPARATION-ARCHIVE.json)

## Published software benchmark

The developers supply a reference table for four mouse PLAC-seq libraries at 10-kb resolution. Java selected smoothing width seven with the supplied seed and calibration pair. All 114 chromosome-specific scores matched the published table within 1.56 × 10⁻¹⁵. The direct R run reproduced the published file byte for byte. The packaged original command produced the same 114 coefficients after matching its long-format output to the published table by library pair and autosome. [Original example results](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/example/example.results.txt) · [Measured comparison](PUBLISHED-BENCHMARK.json)

## Observed-depth comparison

Across physical chromosomes 1 and 21, Java agreed with the original procedures on all 132 scores for the 66 pairs of public cortex libraries. The largest absolute score difference was 2.00 × 10⁻¹⁵. The original chromosome 1 run selected a smoothing half-width of six. The chromosome 21 source functions used that same width. All counts above 0.9 agreed, both within and between cell types. These two chromosomes used the observed library depths. The separate whole-autosome reconstruction sampled ten million eligible contacts per library. [Score verification](NATIVE-VALIDATION.json) · [Group comparison](P046-GROUPS.json)

## What the paper provides

The Methods distinguish the replicate comparison at roughly ten million usable reads per library from significant-interaction calling on roughly 60 million usable AND/XOR reads per merged cell type. The reported 2-kb resolution and 2-Mb range apply to MAPS interaction calling. The paper leaves the HPRep bin width, smoothing width, calibration pair, software version and random seed unspecified. The original HPRep script accepts a minimum bin width of 5 kb. [Study methods](https://doi.org/10.1038/s41586-026-10987-6) · [Original software](https://github.com/yunliUNC/HPRep/tree/e4182f2cd828cfba46c9587a3894f752fafbfa82)

All 12 replicate libraries have public 4DN processed contact files on GRCh38. The reconstruction used autosomal cis contacts, the study’s universal peak set, a declared eligibility rule and a recorded random seed per library. It selected ten million eligible contacts per library, 120 million across 264 chromosome–library combinations. The authors’ sampled records and random seeds remain unavailable. The study guide lists the input accessions, sampling population, normalization parameters and restore commands. [Study guide](PAPERS.md) · [Public library and contact accessions](P046-SOURCE.json) · [Per-library counts and sampling audit](P046-STUDY.json)

The original positive-Poisson models produced 30,831,157 normalized contacts. Native Java and original R independently chose a smoothing half-width of six 5-kb bins. All 1,452 pair-by-chromosome scores agreed within 2.78 × 10⁻¹⁵, with identical classifications above 0.9. Scores exceeded 0.9 in 201 of 264 within-cell-type comparisons and 152 of 1,188 between-cell-type comparisons. Averaging the 22 autosome scores equally for each library pair put 10 of 12 within-type pairs and 7 of 54 between-type pairs above 0.9. The largest difference between native and original means was 4.45 × 10⁻¹⁶. [Library-pair summaries](P046-GROUPS.json) · [Full original and native score comparison](ORIGINAL-STUDY-ARCHIVES.json)

Extended Data Fig. 1f shows a 12-by-12 heatmap with a color scale. It displays library labels and clustering, without numerical coefficients in the cells. The authors’ code README calls the panel 1d. Supplementary Table 1 connects the published replicate labels to all 12 public library identifiers. The first microglia library, IJ361, pooled material from three individuals. The table records processing depth and MAPS settings. An exact comparison for the 66 distinct library pairs shown would require the authors’ numerical HPRep output. [Panel audit](P046-FIGURE.json) · [Figure-label and library crosswalk](P046-LIBRARIES.tsv) · [Source PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/PMC13668669.1.pdf)

## Comparison with the published heatmap

The published image supports a comparison at 0.9 for 44 of the 66 library pairs. For each reconstructed pair, we took the unweighted mean of its 22 autosome scores. Among eight same-cell-type pairs visibly above 0.9 in the paper, seven also exceeded 0.9 in the reconstruction. Among different-cell-type pairs, three of five visibly above the threshold and all 31 visibly below it were on the same side in the reconstruction. Overall, 41 of the 44 classifiable pairs agreed. The other 22 plotted colors were indeterminate at the conservative color tolerance. Using the median across autosomes produced the same counts. [Figure extraction and sensitivity](P046-FIGURE-THRESHOLDS.json) · [Classes for all 66 pairs](P046-DISPLAYED-THRESHOLDS.tsv) · [Reconstructed comparison](P046-FIGURE-COMPARISON.json)

The authors’ original sample draw, numerical score matrix and chromosome aggregation would be needed to explain the three differences. Two off-diagonal cells have the same red as the diagonal, so that color alone does not establish a coefficient of one. The figure extraction uses the embedded image at its original resolution. To reproduce the comparison with depth-matched scores and the public class table, run the following from the repository root.

```sh
python tools/literature/hprep/compare_figure_classes.py \
  --libraries docs/literature/hprep/P046-LIBRARIES.tsv --scores native-scores/scores.tsv \
  --classes docs/literature/hprep/P046-DISPLAYED-THRESHOLDS.tsv \
  --figure-receipt docs/literature/hprep/P046-FIGURE-THRESHOLDS.json --out figure-comparison.json
```
