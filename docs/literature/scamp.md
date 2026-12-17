# SCAMP sleep statistics from one-minute activity records

[Fluri et al., AJHG, P196](https://pmc.ncbi.nlm.nih.gov/articles/PMC13504347/) analyzed fruit-fly activity records alongside their human genetics results. Figure 4B reports mean sleep bout duration during the dark period. The paper specifies four days, a 12-hour light phase followed by 12 hours of darkness and a minimum of five minutes of inactivity. Its SCAMP version is unspecified. The numerical reference here is [Vecsey's SCAMP 2024 v4](https://academics.skidmore.edu/blogs/cvecsey/?page_id=57), as recommended in the [SCAMP protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC11552080/).

## Run

```sh
java -jar omicsmatic-<version>.jar scamp sleep --activity counts.tsv --days 4 --out sleep-results
```

The command runs in Java. Supply a tab-separated file with the following columns.

| Column | Required values |
| --- | --- |
| fly | One distinct ID per animal, including across experiments. Keep each ID's rows together. |
| minute | Consecutive integers starting at 1 at lights on. Continue across days, ending at 5,760 for four days. |
| activity | Integer beam-crossing count for that minute, zero or greater. |

Provide a complete, quality-reviewed time series per animal, with any acclimation period already removed. Never fill unrecorded minutes with zero. Use a fresh output directory. The default is four days. For other complete records choose 1–366 days.

**Check warnings before using the estimates.** A completely silent trace remains in the output and is flagged for review. Verify the monitor record and exclusion decisions. An absent file gives SKIP3. Restore the file or skip the analysis. Invalid values, gaps, duplicate minutes and incomplete records give FAIL2. Correct the source and retry. Check `WARNINGS.md` and `analysis-status.json` when available.

## Reading results

For the Figure 4B phenotype, select `phase=dark` and `smeandur` in `averages.tsv`. This is the mean of the per-night means for each fly. Every night has equal weight, including a night with zero bout starts. Retain fly and experiment IDs for subsequent statistical comparisons.

The calculation follows the v4 `sleepcalc3` measurement series and the corresponding per-fly averages in `scamp.m`. A run of at least five consecutive zero counts is marked asleep from the first minute. Determine the runs over the entire record before splitting time. A bout spanning a boundary contributes its **full length and one start** to the period where it began. Total sleep and wake minutes are split at each boundary. Consequently, a period can contain sleep minutes and zero starts, and a single bout can exceed the period length.

* `half-hour.tsv` reports consecutive bins 1–48 within each day. The fields are total counts (`amean`), minutes asleep (`s30`) and transition probabilities (`Pdoze30`, `Pwake30`).
* `periods.tsv` reports light, dark and full-day values for each fly and day. The full day is scored independently from the two half-day summaries.
* `averages.tsv` reports per-fly means across days for each phase. Undefined values are printed as `NaN` and omitted from the means. An entirely undefined series retains `NaN`.

| Fields in periods and averages | Definition |
| --- | --- |
| stdur, atdur | Minutes asleep, minutes awake |
| sfreq, smax, smeandur, smedian | Number of sleep bouts starting in the period and maximum, mean and median length in minutes. All zero without a start. |
| afreq, wmax, ameandur | Corresponding wake count, maximum and mean. All zero without a start. |
| atcounts, oamean, namean | Total counts, counts per waking minute (zero if always asleep), counts per nonzero minute (undefined if none) |
| latency | One-based position of the first sleep minute. The entire bin length if no sleep occurs. |
| MeanWakeningsDur | (atdur − latency + 1) / afreq, with zero when afreq is zero. For a fully awake initial bin this can return one minute. |
| WSdiff | Maximum wake bout length minus maximum sleep bout length |
| Pdoze, Pwake | Fraction of active minutes followed by inactivity and fraction of inactive minutes followed by activity. Use raw counts, omit pairs across boundaries and retain undefined probabilities when no eligible pair exists. |

## Reproduce the reference check

Use Python 3.11 or later, [GNU Octave](https://octave.org/download.html) (tested with 11.3.0) and the [authors' public archive](https://academics.skidmore.edu/blogs/cvecsey/files/2024/02/Vecsey-Sleep-and-Circadian-Analysis-MATLAB-Program-SCAMP-2024_v4.zip) saved as `SCAMP.zip` in a source directory. The verifier checks its SHA-256 and extracts only eight numerical functions into a new work directory. Neither MATLAB nor Octave is required by the Java command itself.

```sh
python docs/literature/scamp/verify.py --java /path/to/java --jar /path/to/omicsmatic.jar --source /path/to/source --octave /path/to/octave-cli --work new-check --receipt check.json
```

The original functions executed under GNU Octave matched all 8,184 Java fields from eight synthetic four-day records, including 668 undefined values. The tests include complete inactivity, sustained movement, short interruptions and bouts spanning bin and day boundaries. The comparison covers the 21 numerical measurements, the associated per-fly period averages and error handling. It excludes the MATLAB GUI, circadian plots, raw monitor import and group-level inference. The study's original activity traces were unavailable for this comparison.
