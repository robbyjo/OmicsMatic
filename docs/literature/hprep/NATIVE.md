# Native HPRep replicate similarity

The developing human cortex study used HPRep to compare H3K4me3 PLAC-seq biological replicates after sampling roughly 10 million usable reads per library. The authors report correlations above 0.9. The published 12-library heatmap shows a colour scale and sample order without exact printed pairwise coefficients. The publication labels the heatmap Extended Data Fig. 1f. Its released script index labels the panel 1d. The deposited code does not give the HPRep stage-3 invocation, smoothing width, tuning seed or rule for combining chromosome scores in the heatmap. The publication reports 2 kb bins and a 2 Mb range for MAPS interaction calling. The original HPRep executable accepts bin widths starting at 5 kb. [Study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13668669/) · [Published figure](https://www.nature.com/articles/s41586-026-10987-6/figures/6) · [Authors’ script index](https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/blob/353b9a93ec420b20c7cf2e2f3949e36759a3af04/ExtFig/README.md)

## Score a set of libraries

Generate each library’s anchor list with `hprep anchors` from its peak BED, or supply an existing compatible anchor file. [Anchor preparation](ANCHORS.md)

Prepare a tab-separated manifest with the exact header below. Each path may be absolute or relative to the manifest directory. The sample names also set the order in the wide result. Input files with a `.gz` extension are decompressed on read. Tabs or spaces can separate columns inside HPRep’s normalized and anchor files.

```text
sample	normalized	anchors
donor_A	A.10k.normalized.txt.gz	A.10k.anchors.txt
donor_B	B.10k.normalized.txt.gz	B.10k.anchors.txt
```

Each normalized input has the original header `Chr Bin1 Bin2 Obs_count Exp_count Normalized_count`. Use normalized counts from upstream stage 2 or a documented equivalent. HPRep stage 2 derives the counts from the log base 2 of one plus observed divided by expected contacts. Anchor lists accept either `chr start` or `chr start end`. Use the same columns and genome build for all libraries. The range must be a positive integer multiple of the resolution. Upstream accepts bin widths of 5, 10, 20, 25, 40, 50, 80 and 100 kb. [Original manual and example](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/README.md)

Supply a fixed smoothing half-width in bins when it is already known.

```sh
java -jar omicsmatic.jar hprep score --samples samples.tsv --resolution 10000 \
  --range 1000000 --chromosomes 22 --smooth 3 --out fixed-scores
```

For a new analysis, the authors recommend tuning with samples from different biological conditions. Specify both sample names and an integer seed to select a width on chromosome 1 and apply it to all requested chromosomes.

```sh
java -jar omicsmatic.jar hprep score --samples samples.tsv --resolution 10000 \
  --range 1000000 --chromosomes 22 --tune-first donor_A --tune-second donor_B \
  --seed 12345 --out tuned-scores
```

To score an explicitly scoped set of autosomes, add `--include-chromosomes chr1,chr21` with `--chromosomes 22`. This preserves original coordinates and labels and writes chromosomes in numeric order. Tuning requires chromosome 1. For a later score of chromosome 21 alone, supply the previously selected half-width with `--smooth`.

## Read the results

- **scores.tsv** has one stratum-adjusted correlation coefficient (SCC) per sample pair and chromosome. It also reports the union anchor row count, number of informative distance strata and sample-pair observations retained over those strata.
- **strata.tsv** gives Pearson correlation, unnormalized weight and retained observations at each genomic separation. **results.tsv** presents the SCCs in the original headerless wide format, with numeric chromosomes in ascending order. These outputs allow users to apply their own documented chromosome aggregation if a downstream plot requires one.
- **tuning.tsv** records the individual trials and mean SCC by width when tuning is requested. The run manifest records the chromosome column order, effective width and SHA-256 checksums of every sample’s input files.
- **WARNINGS.md** identifies duplicates and degenerate results. When a pair has no informative stratum, HPRep returns zero. Check the observation counts before interpreting a zero. A chromosome with no union anchors, or only one anchor row when positive smoothing is requested, cannot be scored by the original procedure. If a missing input produces exit 3, provide the missing file and rerun in a new output directory. Malformed inputs or an unsupported setting produce exit 2 and a diagnostic.

## Calculation

For each numbered autosome the scorer takes the union of full anchor rows across **every** sample in the manifest. Each row holds normalized contacts at the negative offsets followed by the positive offsets, omitting the anchor itself. A pair of anchor bins can contribute once from each endpoint. Missing contacts are zero. If a given anchor–partner slot has several assignments, the original uses the first row with this anchor in `Bin1` ahead of the first with this anchor in `Bin2`. Smoothing uses a symmetric moving mean clipped at both ends. It can span the join between the nearest upstream and downstream contacts.

For a distance stratum, the two signed offsets are pooled. Joint zeros are removed after smoothing. Each stratum Pearson coefficient contributes in proportion to its retained count multiplied by the geometric mean of the two population variances. The weight uses the original uncentered second-moment formula, which can give zero for nearly constant data. The reported score divides the weighted sum by the sum of valid weights. Undefined terms receive the same zero contribution as the original R summation. The Java code accumulates centered covariances online, so minor floating-point differences are expected. [Method paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8929028/) · [Pinned stage-3 implementation](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/bin/HPRep/HPRep.R)

The scoring command partitions normalized contacts by chromosome while reading the source files. Within a chromosome it constructs one sample’s full matrix at a time and streams all smoothed rows for pairwise comparison. Tuning additionally requires both chromosome 1 matrices in memory. Temporary chromosome files are removed on exit. Allow sufficient disk space for the normalized input contact rows and the current chromosome’s smoothed matrices.

The reproducible control uses `tools/literature/hprep/fixed_reference.R` to evaluate the original functions on the repository’s small input fixture. Use `tools/literature/hprep/native_compare.py` to compare the resulting table, or an original wide result file, with a packaged scoring directory. The checker verifies all input/output keys and reconstructs the SCC of each pair and chromosome from every output stratum. [Numerical comparisons](NATIVE-VALIDATION.json)

## Numerical controls

The four-library example distributed with HPRep covers two mouse embryonic stem cell libraries, two mouse brain libraries and 19 autosomes. With the authors’ seed (12345), 10-kb bins and 1-Mb range, Java and the original R run selected a smoothing half-width of seven bins. All 114 chromosome-specific scores matched the deposited table within 1.56 × 10⁻¹⁵. The independent checker reconstructed each result from the 11,400 distance-stratum records. [Deposited original results](https://github.com/yunliUNC/HPRep/blob/e4182f2cd828cfba46c9587a3894f752fafbfa82/example/example.results.txt)

A separate three-library control used original stage-2 normalized counts. All three chromosome scores matched within 5.0 × 10⁻¹⁶. The eight tested widths had matching mean scores within 4.45 × 10⁻¹⁶ and both implementations selected six bins. Eighteen fixed-width comparisons against the original R functions cover clipped smoothing, reversed and duplicated contacts, anchor union, negative correlations, joint zeros and constant strata. [Validation receipt](NATIVE-VALIDATION.json)

The private human result archive preserves the complete per-distance and tuning tables for the observed-depth chromosome subset and the depth-matched whole-genome reconstruction. Every archived table was read back at full length and checked by SHA-256. [Stratum and tuning archive](NATIVE-STUDY-ARCHIVE.json)

The native long and wide chromosome scores are retained in a second private archive. Both long tables match the precise input digests used for the figure comparison. [Score-table recovery verification](NATIVE-STUDY-SCORES-ARCHIVE.json)

The observed-depth human chromosome 21 comparison used the smoothing width of six selected independently by the original program on chromosome 1. All 66 library-pair scores matched the direct original functions within 2.00 × 10⁻¹⁵. For IJ351 and IJ356, all 200 distance-stratum counts matched, with a maximum Pearson correlation difference of 1.67 × 10⁻¹⁵. [Measured reference comparisons](NATIVE-VALIDATION.json)

## Human study comparisons

The two reconstructions use the same 12 PLAC-seq libraries and reference anchor definition. Each analysis trained its own smoothing width on physical chromosome 1 with the predeclared oRG/OPC sample pair IJ356 and IJ351, seed 12345, at 5-kb resolution and a 1-Mb range.

| Input population | Normalized contacts | Chromosomes | Matched sample-pair scores | Selected width (bins) | Maximum absolute difference from original |
|---|---:|---|---:|---:|---:|
| Observed sequencing depth | 5,392,557 | 1 and 21 | 132 | 6 | 2e-15 |
| Matched sequencing depth | 30,831,157 | All 22 autosomes | 1,452 | 6 | 2.78e-15 |

The independently reconstructed human results establish agreement with original HPRep on these inputs. The study reports a different level of aggregation in its heatmap. Its historical read selection and per-pair numerical matrix remain unavailable. All 200 chr21 distance-stratum counts for IJ351/IJ356 also matched an independent base-R calculation on matrices generated by the original functions. [Numerical comparisons](NATIVE-VALIDATION.json) · [Reconstructed cell-type comparisons](P046-GROUPS.json)
