# Copy-number timing and focal amplification in P042

Use the four Java 17 commands below to analyze **existing** research measurements. The calculations follow the [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/) and the authors’ scripts for [Figure 5](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_5/timing_analysis.R) and [Figure 4](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_4/focal_amplifications.R). The commands extend the [Sequenza workflow](sequenza.md) with independent study calculations. They do not run CancerVision, identify new variants, fit mutational signatures or establish clinical outcomes.

**Read `WARNINGS.md` and `analysis-status.json` before using any table.** Use a fresh directory for each invocation. Exit 3 means a required file was unavailable. Restore the named file and retry. Exit 2 indicates invalid data or options. Check the headers, assembly, specimen IDs and intervals. A successful run can have empty summaries. Check the exclusion reasons and missing measurements first. Keep all specimen files, output directories and logs private.

## Time variants within segments

Use tab-separated text with a header. Align all files to one assembly. P042 used hg38. Use positive genomic positions and `chr1` through `chr22`, `chrX` or `chrY`. Filter your cohort and reconcile [caller evidence](caller-comparison.md) first.

```sh
java -jar omicsmatic-0.4.1.jar sequenza timing --segments segments.tsv --mutations variants.tsv --signatures signatures.tsv --centromeres bounds.tsv --hrd hrd.tsv --out timing --no-config --no-log
java -jar omicsmatic-0.4.1.jar sequenza timing --calls fit/calls.tsv --purity fit/fit.tsv --mutations vaf.tsv --signatures single.tsv --out timed-fit --no-config --no-log
```

| File | Required columns | How to use it |
| --- | --- | --- |
| segments.tsv | `tumor_id #CHROM start_pos end_pos majCN minCN` | Supply nonoverlapping integer allele calls by specimen and chromosome. Only major > minor qualifies. |
| variants.tsv | `tumor_id #CHROM POS mutCN` | Combine quality-filtered SNVs and indels. Each row counts once, including repeated rows. Both endpoints are excluded. |
| signatures.tsv or single.tsv | `tumor_id v3_1` | Supply SBS1 as a percentage. Optional `v3_5` adds an SBS5 percentage and their sum for inspection. Use one row per specimen. |
| bounds.tsv | `chromosome exclude_start exclude_end` | Optional original centromere intervals. The program adds one million bases on both sides and removes segments contained entirely within those bounds. |
| hrd.tsv | `tumor_id prop` | Optional fraction on [0,1]. A value strictly above 0.2 sets the study bin to 1. Missing values stay unavailable. |
| vaf.tsv | `tumor_id #CHROM POS vaf normalCN` | When supplying `--purity`, give the allele fraction on [0,1] and the integer normal copy number per locus. This mode ignores any supplied `mutCN`. |

For a single [fit](sequenza.md#start-with-segments), use the paired `calls.tsv` and `fit.tsv` from the same analysis. The calls file has no sample ID. Supply exactly one signature row for that specimen and confirm the ID against the source. The importer converts the unprefixed fit chromosome to the study convention. It uses all `CALLED` allele pairs, including calls outside the fitting grid, and records the other statuses as `NO_ALLELIC_CALL`. With prepared segments, supply `tumor_id cellularity` for each sample if deriving mutation copies. Given purity ρ in (0,1], the calculation is `vaf × (ρ × (majCN + minCN) + (1 − ρ) × normalCN) / ρ`.

### Interpret the audit

* In `assignments.tsv`, PRE means mutation copy number above 0.75 × major copy number. The script calls every remaining assigned row POST. The Methods require a post-event value strictly above 0.75 and strictly below the cutoff. Both boundaries therefore remain UNCLASSIFIED under that rule. Inspect both columns. Check OUTSIDE, BALANCED, CENTROMERE and NO_ALLELIC_CALL before interpreting missing events.
* `segments.tsv` preserves every supplied segment, including those without eligible mutations. `trajectory.tsv` contains the positive-count events. The script multiplies both counts by SBS1 percentage divided by 100. The Methods also cite SBS5. Any shared positive weight cancels in the ratio of weighted pre-event counts to weighted total counts. The ratio alone cannot establish which signatures were used. Missing and zero weights yield undefined ratios.
* In `gaps.tsv`, the gap is the range of finite, non-endpoint ratios with major copy number at least two. No qualifying ratios yield NA. A single qualifying segment gives zero by definition. In `cumulative.tsv`, the separate plot filter requires over ten mutations and major copy number at least two. It includes endpoints, sorts by ratio, accumulates the ratios and appends a final point at one with unchanged cumulative sum. The anchor is not another segment.

## Replay prepared tables

```sh
java -jar omicsmatic-0.4.1.jar sequenza trajectory --input examples/df_trajectory.tsv --out trajectories --no-config --no-log
java -jar omicsmatic-0.4.1.jar sequenza peaks --input examples/df_amp.tsv --out peaks --no-config --no-log
java -jar omicsmatic-0.4.1.jar sequenza focal --input examples/df_focal.tsv --out focal --no-config --no-log
java -jar omicsmatic-0.4.1.jar sequenza focal --segments segments.tsv --tiles tiles.tsv --cohort cohort.tsv --centromeres bounds.tsv --out from-segments --no-config --no-log
```

**Trajectory.** Use an authors’ table or `timing/trajectory.tsv` with `tumor_id chrom start end majCN minCN n pre post pre_clock post_clock ratio segment`. The program checks the segment label (`chr1:100-300` format), counts, ratios, weights and overlaps before recomputing the summaries. Supply `--hrd hrd.tsv` to annotate gaps.

**Peaks.** Supply one row per annotated mutation with `chrom start end tumor_id mean_majCN #CHROM POS mutCN`. The autosomal peak interval must contain the mutation strictly. The cutoff uses 0.75 times the average of the supplied major copy numbers over mutation rows per tumour and peak. Add `--signatures signatures.tsv`, `--descriptors descriptors.tsv` with `Descriptor chrom start end` and `--centromeres bounds.tsv` for matched data. Check `peaks.tsv` for both count definitions and inclusion status. Each descriptor requires more than 30 groups and complete ratios. Selection uses strict bounds at the 10th and 90th percentiles with R type 7 interpolation.

**Focal scores.** Supply the authors’ summary columns `tumor_id segment narrowest_width narrowest_majCN narrowest_minCN highest_width highest_majCN highest_minCN n_segments` or compute them from segments and a `chrom start end` table of one-based hg38 5 Mb tiles, including short terminal tiles as appropriate. Supply `--cohort cohort.tsv` with `tumor_id cellularity tmb` to require membership, cellularity above 0.20 and mutation burden above 1,000. Supply the same centromere bounds as for timing. Summaries alone cannot recheck which source segments were removed.

Width is end minus start. Retain widths below 5 Mb and exclude fully contained centromeric segments. Count overlaps inclusively. Retain autosomal or X tiles without any padded centromere overlap and only contributions with more than one segment per tumour and tile. Review `excluded.tsv` and `contributions.tsv` before using `focal.tsv`. Each score sums major copies per Mb across contributing tumours. The Figure 4 script chooses the narrowest segment, the Methods text describes the highest copy number and the equation maximizes the ratio. The first tied segment wins. A summary can leave the maximum unknowable, in which case the corresponding total is NA. Supply the original segments to recover it.

## Verify against the public examples

Use Python 3.11 or newer with the standard library. From the project root, provide a Java executable path and the CLI JAR path. The [reference fetcher](sequenza/fetch.py) also downloads the Sequenza study references. If you already have the two pinned P042 files, place them in `refs` and skip the download. The [comparison](../../tools/literature/cna-timing/compare.py) checks their hashes and writes three private example tables for the replay commands above. The [independent controls](../../tools/literature/cna-timing/control.py) generate their own matched data, run a fit and test error handling.

```sh
python docs/literature/sequenza/fetch.py --out refs
python tools/literature/cna-timing/compare.py --refs refs --java /path/to/java --jar omicsmatic-0.4.1.jar --out comparison.json --examples examples
python tools/literature/cna-timing/control.py --java /path/to/java --jar omicsmatic-0.4.1.jar --out controls
```

Each authors’ table has ten example rows. The trajectory ratios agree for all ten segments, representing 629 pre-event and 1,246 post-event mutations. All nine qualifying gaps are singletons. The peak script assigns four pre-event and six post-event mutations. The Methods leave one of the latter unclassified. Two intervals match the supplied GISTIC table. No matching signature rows support peak ratios, and no matching HRD values support a trajectory group comparison. Three focal tiles pass the count filter. Two differ between the script and the highest-copy definition, and two lack enough information to determine the maximum ratio.

**Do not infer a cohort result from the examples.** The underlying private variant calls and complete matched histories are unavailable. The synthetic controls separately check 2,378 mutation rows across ten samples and 75 mutation copy numbers derived from a fitted specimen.
