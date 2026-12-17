# StainedGlass identity heatmaps

[P171](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447107/#Par45) used
[StainedGlass v0.6](https://github.com/vollgerlab/StainedGlass/tree/6d07bcb13fe7f0dc9329db424a178d4e62797b51)
to inspect tandem repeats in wheat centromeres with a 10,000-base window.
These commands visualize precomputed self-comparisons. The input must
already contain interval coordinates and percent identity. Neither command
generates alignments, calculates identities from sequences, or confirms
the biological interpretation of a repeat.

## Draw in Java

```sh
java -jar omicsmatic-0.4.1.jar stainedglass plot --input points.tsv --out view
java -jar omicsmatic-0.4.1.jar stainedglass plot --input points.tsv --scale shared --out shared
```

No R installation or network access is required. Use a tab-separated UTF-8
file with a header and no quoting. A `.gz` suffix enables gzip. This
small synthetic example uses the reported window size.

```text
q	q_st	q_en	r	r_st	r_en	perID_by_events
chrA	10000	20000	chrA	10000	20000	100
chrA	10000	20000	chrA	20000	30000	92
chrA	10000	20000	chrA	30000	40000	86
chrA	20000	30000	chrA	20000	30000	100
chrA	20000	30000	chrA	30000	40000	97
chrA	30000	40000	chrA	30000	40000	100
```

The original column names are also accepted.

```text
#query_name	query_start	query_end	reference_name	reference_start	reference_end	perID_by_events
```

* Use one header scheme, unique column names and complete rows. Other
  columns are ignored. Within each row the two names must match. Each
  distinct name gives one panel, in order of first appearance.
* Start names with an ASCII letter and use up to 64 letters, digits,
  underscores, dots or hyphens. Avoid trailing dots, case-only aliases,
  Windows device names and values that R might read as missing, logical or
  nonfinite. Rename both columns together if necessary.
* Supply nonnegative integer starts and strictly larger ends through
  2,147,483,647. Give identity as a decimal percentage from 0 through 100.
  Coordinates are preserved. The command does not fill gaps or mirror rows.

Open `square.svg` and `triangle.svg` for the plots. The legend gives the
identity range and count of each occupied class. Hover over a mark for
the percentage. `tiles.tsv` gives every square center and width, including
marks omitted at the axes. `vertices.tsv` gives the four original diamond
vertices before negative positions are censored. `bins.tsv` records class
boundaries, frequencies and colors. Unoccupied classes have color `NA`.

The [original R functions](https://github.com/vollgerlab/StainedGlass/blob/6d07bcb13fe7f0dc9329db424a178d4e62797b51/workflow/scripts/aln_plot.R)
use eleven equal-probability intervals with R type 7 quantiles. Repeated
breaks collapse, intervals close on the right, and the lowest value is
included. A constant vector gets class 1. The default `panel` scale fits
each panel independently. With `shared`, cut points are pooled, but the
reversed Spectral palette still uses the occupied classes in each panel.
Compare numeric boundaries before comparing colors across panels.

A square is centered at the two starts and uses the panel's largest
query width. Diamond coordinates use starts divided by the largest query
width across all panels. Java follows the source's per-panel rotation,
rescaling and R's seven-digit mixed-table formatting step. SVG layout,
legends and hover text are specific to OmicsMatic.

## Run the original plotter

If local installation is allowed, obtain the unmodified
[aln_plot.R](https://raw.githubusercontent.com/vollgerlab/StainedGlass/6d07bcb13fe7f0dc9329db424a178d4e62797b51/workflow/scripts/aln_plot.R)
with LF line endings. The adapter verifies SHA-256
`b5f9aba274dd7a658663c6ad4d92ae5471b276410cd114c8c1c092acf7a2af3e`.
Use R with ggplot2, dplyr, scales, RColorBrewer, data.table, cowplot, glue,
parallel, argparse and findpython. Point `R_LIBS_USER` to the library and
`PYTHON` to a Python 3 executable with argparse and json. Python must also
be available to the R worker. Supply an absolute `--rscript` path if
Rscript is outside PATH. When installation is prohibited, skip this
action and use the Java plot command independently.

```sh
java -jar omicsmatic-0.4.1.jar stainedglass original --input points.tsv --script aln_plot.R --out release
```

The adapter writes the normalized seven columns to `points.tsv`, invokes
the pinned R script with one worker, and checks the expected PDF and PNG
files under `results/plot_figures`. There are five combined pairs plus
two pairs per panel. These include the original histograms, both scaling
modes and the faceted view. Allow memory for the 600 dpi images. Use
panels with positive query starts to permit triangular scaling.

## Warnings and recovery

**Read `analysis-status.json`, `WARNINGS.md` and the console before using
results.** The manifest includes input and output checksums. Always retry
in a new directory.

* **SKIP3** means a required input, script, runtime or package is unavailable.
  Restore the indicated dependency in an authorized environment or leave
  the analysis skipped.
* **FAIL2** means invalid input, a script digest mismatch, plotting failure
  or an output collision. Correct the reported cause. Existing output is
  preserved.
* **NO_RESULT** means the input was header-only. Exit code 0 does not
  imply a figure exists.
* **WARNING** can indicate a single occupied class, a panel with no positive
  query start or boundary tiles outside the axes. Check `tiles.tsv` or
  `points.tsv`. A blank region can reflect clipping. When a triangular
  scale is undefined, the Java command omits that triangle.

## Verification

Run [verify.py](stainedglass/verify.py) twice in the same plotting environment,
with Python 3.11 or newer and pypdf. Replace `/path/to/Rscript` with the
absolute executable path.

```sh
python verify.py --script aln_plot.R --rscript /path/to/Rscript --out reference.json
python verify.py --script aln_plot.R --rscript /path/to/Rscript --baseline reference.json --jar omicsmatic-0.4.1.jar --out comparison.json
```

The verifier compares the native data with layers built by the original R
functions on 15 synthetic panels. It checks 1,475 tiles and 5,900 vertices
in each scaling mode, including irregular coordinates and ties. Colors
and bins must match exactly. The coordinate tolerances are 1e-7 absolute
and 1e-12 relative. A separate two-panel fixture checks all nine PNG file
digests and all nine PDF page boxes and decoded content streams against
direct R execution. These tests cover the visualization stage. The
original P171 comparisons were not reconstructed.

This product includes color specifications and designs developed by Cynthia Brewer (http://colorbrewer.org/).
Run `stainedglass --license` for the complete palette notice.
