# SPIN state enrichment of existing epigenome signals

[The 4D Nucleome study (P003)](https://doi.org/10.1038/s41586-025-09890-3)
compares each mark's average signal in a spatial position inference of the nucleus
(SPIN) state with that mark's genome-wide average. The authors used ENCODE
ChIP–seq P-value signal tracks for H1 cells and reused Avocado-imputed tracks
for HFFc6 cells. See [Methods, processing of other epigenomic data, Fig. 4a
and Extended Data Fig. 6a](https://pmc.ncbi.nlm.nih.gov/articles/PMC12804090/).
`spin-tracks enrich` implements this comparison in Java. It takes existing
state calls and numerical tracks. Neither SPIN inference nor Avocado training,
prediction or signal conversion runs here.

## Run one cell type

```sh
java -jar omicsmatic.jar spin-tracks enrich --input HFF_SPIN_hg38.bed.gz --sizes hg38.sizes --assembly hg38 --tracks hff.tsv --missing covered --out hff-enrichment
```

Supply local UTF-8 tab-separated files. The first row of `hff.tsv` is required.
Use a unique mark per row. Paths are absolute or relative to the manifest.

```text
mark	source	path
H3K27ac	Avocado-4DNFIBNZ478I	4DNFIBNZ478I.bw
H3K9me3	Avocado-4DNFILJFE7WW	4DNFILJFE7WW.bw
```

- `--input` takes headerless BED4 or BED with additional columns, optionally
  gzipped. Give chromosome, start, end and state name. Supply a merged state
  BED or consecutive bins. The label comes from column four, so a bin index
  alone will not identify a state. The [authors' SPIN
  code](https://doi.org/10.5281/zenodo.17469228) includes `src/merge2bed.sh`.
- `--sizes` takes chromosome and length, one headerless row per chromosome in
  the analysis genome. Include regions without state assignments. Every
  track chromosome must appear, and BigWig lengths must agree exactly. The
  assembly string records your choice. Check coordinates and assembly before
  combining files. The command performs no lift-over or chromosome renaming.
- Each signal is a local full-resolution BigWig v4 (`.bw`, `.bigWig`) or
  headerless bedGraph with four fields (chromosome, start, end and finite
  numerical signal), optionally gzipped. Intervals in both states and signals
  are zero-based and half-open. Supply disjoint intervals ordered by start
  within each chromosome. BigWig records stream through one-megabase windows
  with no zoom approximation. Use the P-value **signal as distributed**.
  Track values are neither probabilities to invert nor calls to threshold.

For HFFc6 the 4DN catalog describes [SPIN states](https://data.4dnucleome.org/files-processed/4DNFITDBR2LR/),
[H3K27ac](https://data.4dnucleome.org/files-processed/4DNFIBNZ478I/) and
[H3K9me3](https://data.4dnucleome.org/files-processed/4DNFILJFE7WW/).
The two imputation records describe 25 bp P-value signals in their descriptions
and filenames, though their broad file type says “imputed signal fold change”.
Confirm the signal scale with the data provider before interpretation.
For a separate H1 run, pair [H1 states](https://data.4dnucleome.org/files-processed/4DNFI22FB8HD/)
with the appropriate observed H1 tracks.

## Read the results

For each mark and state, sum each signal multiplied by its overlap length in
bases and divide by the corresponding base count. Compute the same mean over
the full declared genome, including track intervals outside states. The output
score is `log2(state_mean / genome_mean)`. A score of 1 means twice the
genome average. This base-weighted calculation avoids giving short fragments
the same weight as long ones.

P003 leaves the treatment of gaps unspecified. The default `--missing covered`
uses only bases with recorded values, including explicit zeros. `zero` divides
by all bases, assigning zero to gaps. `error` requires complete track coverage.
The command preserves signed signal values and applies no pseudocount. An
uncovered state in covered mode, a negative state mean or a nonpositive genome
mean gives `NA`. With a positive genome mean, zero state means give `-Inf`.

- `enrichment.tsv` gives state intervals, lengths, covered bases, weighted sums,
  means and log2 enrichment. `heatmap.tsv` places marks in rows and states in
  columns in first-seen order.
- `genome.tsv` records each denominator's scope, signal coverage, genome mean
  and track SHA-256. Check genome coverage and assigned length before comparing
  runs. Inputs, source labels and assembly are user supplied.
- **Check `WARNINGS.md` and `analysis-status.json` before interpreting results.**
  Exit 0 may include coverage or undefined-value warnings. **SKIP3** means a
  local input is missing. Restore it or correct its path. **FAIL2** indicates
  invalid input or options. Check interval order, overlap, chromosome names,
  lengths and the missing policy. Retry in a new output directory. Failed and
  skipped transactions publish no result tables.

## Reproduce the numerical checks

Save the authors' [SPIN_JAWG.zip](https://zenodo.org/records/17469228/files/SPIN_JAWG.zip?download=1)
under a writable scratch directory. SHA-256 is
`2a724e3709bd99c0ae93a99b60afb4b15abb5d6138105e8b93196b171f15e62b`.
The Python 3 verifier uses the standard library and runs offline.

```sh
python -I -B -X utf8 docs/literature/spin-tracks/verify.py --source scratch --java /path/to/java --jar omicsmatic.jar --out new.json
```

An independent Python binary writer creates compressed BigWig tracks.
A per-base example checks both BigWig and gzipped bedGraph, gaps, explicit
zeros and genome signal outside the states. The authors' 9,238 chromosome 1
example bins span 230,931,422 covered bases. Their four numerical features
are squared and grouped by row index modulo nine to provide positive test
signals and synthetic labels. Python independently computes all 36 expected
scores from float32 values and compares both output tables within 1e-12.
The original HFFc6 track and state payload requests returned HTTP 403 during
validation. **The original HFFc6 heatmap remains unverified.** The example
features and synthetic groups support software checks only.
