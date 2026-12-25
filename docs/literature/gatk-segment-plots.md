# Inspect modeled copy-number segments

**Open `WARNINGS.md` first.** Check the contig names, sample, reported segment counts and any observations outside those segments. Allelic imbalance alone does not establish loss of heterozygosity (LOH). Do not use this display to assign clinical calls.

## Plot an existing fit

Run with Java 17 or newer. This step runs locally without GATK, R or a browser service. Start from the [modeled copy-number workflow](gatk-copy-number.md) and [genotyped heterozygous sites](gatk-hets.md). Supply the model and at least one of the two matching tracks. Use a new output directory.

```sh
java -jar omicsmatic-0.4.1.jar gatk-tools --method plot-modeled-segments \
  --segments sample.modelFinal.seg --ratios sample.denoisedCR.tsv \
  --hets sample.hets.tsv --sequence-dictionary reference.dict \
  --out review --no-config --no-log
```

Use the genotyped sites for the fitted sample. Substituting the unfiltered counts changes the number and order of observations. The model and tracks must agree on sample, dictionary, contig order and per-contig counts. Preserve original row order within each track. The optional SAM display dictionary can reorder or select model contigs with matching lengths.

- **Exit 3** means a requested file was unavailable. Provide the missing file or remove the optional track and rerun.
- **Exit 2** means invalid input. Read the specific failure in `WARNINGS.md`. Check SAM headers, selected sites, coordinate bounds, posterior quantiles and point counts against the model. Keep the failed run and use a fresh directory for the retry.
- **Exit 0** can include warnings. Check `OUTSIDE_SEGMENT` against the source ordering. Inspect `ZERO_DEPTH` sites in the depth inputs. Use `--maximum-copy-ratio Infinity` to view points marked `ABOVE_MAX`. For `HIDDEN_CONTIG`, check the display dictionary and `--minimum-contig-length` (default 1,000,000 bp).

## Review the outputs

Open **segments.html** locally. Select a contig or drag to zoom. Select a row to focus on that interval. The observations and posterior intervals can be toggled independently. **Keep plots private** when using sensitive data. The standalone file embeds measurement values and coordinates. Static versions are available as `segments.svg` and `segments.png`. The charts alternate point color by model segment. Set `--point-size-copy-ratio` (default 0.2) or `--point-size-allele-fraction` (0.4) to adjust marker size.

| File | Interpretation |
| --- | --- |
| `points.tsv` | One row per measurement. Copy ratios and their posteriors use 2 raised to the log2 value. Site fractions use alternate count divided by total count, with zero depth recorded as NA. |
| `posteriors.tsv` | Segment medians and 10th to 90th percentiles. Major-allele summaries mirror the minor ones with the percentile order reversed. A segment with zero points on a track has no box there. |
| `axes.tsv`, `contigs.tsv` | Vertical limits and cumulative horizontal offsets. Position is one-based. Copy-ratio interval midpoints round ties to even. The default ratio ceiling is 4. Infinity uses 1.05 times the largest observed ratio, including hidden contigs. |
| `source-draws.tsv` | Audit of GATK 4.1.9.0 R plotting calls before clipping. Its inclusive range also reads the next point at each boundary using the preceding offset (`EXTRA`) and one missing row per track (`PAST_END`). Use `points.tsv` for observation counts. The review charts draw each visible finite observation once. |

The display uses the model's point counts to assign observations in input order. A position outside its assigned segment is flagged and retained. Java checks display dictionary membership and widens the midpoint sum before rounding. These safeguards can differ from the upstream Java subset check and R integer overflow on very large coordinates.

## Evidence and limits

The [R006 human exome study](https://doi.org/10.1038/s41588-024-01929-x) describes GATK copy-number analysis and in-house visualization in [supplementary methods, page 10](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=10). The paper does not specify a plotting command or version for this step. We chose [GATK 4.1.9.0](https://github.com/broadinstitute/gatk/tree/9d5727df8db3a475b1ba5f9bff6bc92a322f5633/src/main/resources/org/broadinstitute/hellbender/tools/copynumber/plotting) as a software control. The individual study tracks were unavailable. The command does not run Churchill, fit new segments, identify LOH, or reproduce the authors' patient plots. Review [reported event totals](cna-burden.md) separately.

Recheck from the repository root with Python 3.10+, Rscript and the built JAR. `--download` fetches pinned software tests and plotting scripts, verifying each SHA-256 before use. Omit it when the files are already present. Use trusted upstream code and a new output path.

```sh
python tools/literature/gatk_cn/verify_plots.py --jar build/cli/omicsmatic-0.4.1.jar \
  --download --references gatk-plot-controls --out plot-check
```

[Recorded checks](gatk-plot-results.json) compare original R drawing coordinates, values, missingness, boxes and axis limits. The [R harness](../../tools/literature/gatk_cn/plot_reference.R) runs the original plotting writer and library with substituted input reading, graphics calls and device handling. It omits the full GATK launcher and pixel comparison. The combined control contains 6,811 ratios and 713 sites. The 7,528 source entries include two boundary repeats and two trailing missing entries. Twenty-seven ratio midpoints extend past the declared X segment and remain flagged.
