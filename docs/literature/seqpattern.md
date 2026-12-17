# seqPattern numerical position profiles

[O’Dwyer et al. (P013)](https://doi.org/10.1038/s41586-024-08333-9) counted observations per record and displayed separate average position profiles. Their Methods specify smoothing widths of 3 and 10 for different analyses. [Reference 92](https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/#CR92) cites seqPattern 1.16.0. The release used at runtime is unconfirmed.

The Java commands accept numeric positions already assigned to a record or counts already aggregated at each position. They produce per-record counts, dense position summaries, non-overlapping window means and an SVG chart. They do not accept sequences, discover patterns or run a scanner.

## Reproduce the example

Run from the repository root with Java 17 or newer. Set the JAR path to the local build. The [example counts](seqpattern/example.tsv) and [series definitions](seqpattern/series.tsv) are synthetic.

```sh
java -jar omicsmatic.jar seqpattern average \
  --input docs/literature/seqpattern/example.tsv \
  --series docs/literature/seqpattern/series.tsv \
  --population 100 --length 123 --up 61 --window 3 --out profiles
```

![Two synthetic position profiles showing how to read a three-position window average](seqpattern/example.svg)

## Supply tab-separated tables

`--series` defines one to twelve curves in display order. Give each a unique `series` label and a positive integer `span`. Every record shares the same `--length`. A series of span S has valid starting positions 1 through length − S + 1. Positions are one-based, including in sparse inputs. A series with no observations stays visible.

| Mode | Input fields | Denominator |
| --- | --- | --- |
| `average` | `series`, `position`, `count` | Set `--population` to the full number of records, including empty ones. |
| `events` | `series`, `position`, `id` | Supply `--records` with a single `id` column listing each record once. |

```sh
java -jar omicsmatic.jar seqpattern events \
  --input events.tsv --series series.tsv --records records.tsv \
  --length 401 --window 10 --out per-record
```

In `events`, each row counts once, including repeated rows. Keep distinct series separate when interpreting the output. `record-series.tsv` gives counts per ID and series, including zeroes. `records.tsv` gives each ID's sum over all series. Its interpretation depends on whether those series should be added. In `average`, count rows at the same series and position are summed with a warning. Use nonnegative whole counts. Header-only observation tables represent zero occurrences.

## Check the calculation

1. The [public wrapper](https://github.com/bioc/seqPattern/blob/185849741f3b7999a886c31e77bdf9e2db943bc4/R/PlottingMethods.R#L226-L257) defaults to window 1. Unless `--up` is set, round half the common length to the nearest even integer in a tie. For example, lengths 9 and 11 give 4 and 6. The downstream extent is length minus the upstream extent.
2. `positions.tsv` divides each count by the population. Missing positions contribute zero. These are occurrences per record and can exceed one.
3. `profile.tsv` follows the [numerical plotting helper](https://github.com/bioc/seqPattern/blob/185849741f3b7999a886c31e77bdf9e2db943bc4/R/PlottingFunctions.R#L315-L372). Start at 1 and advance by the full window width. Clip the last block to the final valid position. Each row gives inclusive bounds, the relative midpoint `(start + end) / 2 − up − 1`, total count and mean frequency. Divide by the actual block width even when it is short. No half-span shift is applied.
4. `profile.svg` plots those means against the relative midpoints. A dashed line marks zero. A single curve is black. Multiple curves have a legend. The SVG uses the nominal limits and a positive scale of one for a completely empty plot, so margins and styling can differ from R.

For example, with length 11, span 4, population 4 and `--up 5 --window 3`, positions 1, 1, 3, 5 and 8 yield three points at −4, −1 and 1.5. Their frequencies are 0.25, 1/12 and 0.125. The last block contains just two positions.

**SKIP3** means a required file is missing. Restore it and retry in a fresh output directory. **FAIL2** means the invocation or data need correction. Check stderr and any `WARNINGS.md`. The command rejects out-of-range positions instead of allowing the named R vector to extend. It also rejects invalid spans, undeclared IDs, count overflow, more than 2,000,000 dense positions or more than 5,000,000 record-by-series cells. Failures and skips leave no numerical products.

## Reproduce the numerical checks

The [offline verifier](seqpattern/verify.py) needs Python 3.11 or later, Rscript and Java 17 or later. Put the three hash-pinned files listed in the verifier in one directory. No seqPattern installation is needed. The [R control](seqpattern/reference.R) evaluates only the numerical plotting helper and captures its line coordinates, limits and reference-line settings.

```sh
python -I -B docs/literature/seqpattern/verify.py \
  --source DIRECTORY --rscript RSCRIPT --java JAVA --jar JAR --out NEW.json
```

[The nine numerical cases](seqpattern/controls.py) cover 16 series, 127 positions and 54 windows. They include both reported window widths, empty profiles, explicit and default origins, unequal spans, duplicates and a final window shorter than requested. The verifier checks every plotted SVG point against its table and compares the two input modes.

A separate [figure geometry check](seqpattern/Geometry.java) uses the [published PMC PDF, page 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11798873.1/PMC11798873.1.pdf#page=2) and PDFBox in the packaged JAR. Use a full JDK.

```sh
java --class-path omicsmatic.jar docs/literature/seqpattern/Geometry.java PMC11798873.1.pdf
```

The check reads 4,747 vertices across 36 plotted lines in 18 panels. Of the consecutive within-path steps, 4,672 have horizontal distances between 2.999 and 3.064 axis units. There are 38 shorter edge steps. This supports a three-unit plotting grid. It cannot prove the smoothing rule or recover the original position counts. [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11798873.1/41586_2024_8333_MOESM4_ESM.xlsx) gives combination totals. The native operation was verified on numerical controls. The paper's original per-position profiles remain unreproduced.
