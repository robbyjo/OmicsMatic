# MaxQuant TMT reporter calculations for P144

[Test enrichment and effect direction](binomial-enrichment.md) with exact binomial probabilities. Review the P144 correction mismatch and the P126 concordance denominator.

**Check MaxQuant settings and sample assignments before combining intensities.** [Native design and export checks](maxquant-workflows.md) cover the P144 deposit and independent DDA and MaxDIA controls. Licensed search validation is pending.

**The licensed MaxQuant integration is pending.** This Java workflow uses measured signals and assignments already exported by the study. Spectral search with Andromeda, peak assignment from instrument files, original search FDR estimation and identification by matching between runs were skipped. The separate [native protein inference](maxquant-inference.md) uses observed mappings and changes 212 matched group totals. Use the original assignments here for study reproduction. The commands do not require a MaxQuant installation. The separate [protein-group FDR workflow](protein-group-fdr.md) checks the running ratios and TMT results on retained P144 rows.

| Terminal result | Next action |
| --- | --- |
| **SKIP3** (exit 3) | Supply missing readable files. If obtaining them is prohibited or the study archive is unavailable, skip the affected analysis. |
| **FAIL2** (exit 2) | Check the message, filenames, IDs, sample channels, version and matrix. Use a fresh output directory. No partial measurements are published. |
| **NO_RESULT** (exit 0) | Check `summary.tsv` for missing or low PIF, absent positive signals and peptide selection. Do not interpret an empty signal as absence of a protein. |
| **WARNING** | Read `WARNINGS.md` and `analysis-status.json`. Keep controls, raw data and sample-level files in an appropriate private location. |

A malformed command or an existing output directory can issue a diagnostic only on standard error. The manifest records settings, input checksums and output hashes. Inputs are tab-separated UTF-8, optionally gzipped with a .gz suffix. Supply an uncompressed XML profile. Use Java 17+ and a fresh destination for each command.

## Review candidate scores and fragment masses

Use [maxquant-tmt fragments](andromeda.md#check-the-p144-export) with the original P144 settings and matching MS/MS rows. Check both candidate-order columns and retain ambiguous assignments. For supplied trial and hit counts, [maxquant-tmt score](andromeda.md#calculate-a-score-from-rank-counts) computes the calibrated 2011 probability score. The reported matches alone cannot supply the per-rank trials.

## Reconstruct protein quantities

The [Nature Genetics study](https://doi.org/10.1038/s41588-025-02374-0) used MaxQuant 1.6.14.0 with TMT10plex on MS2. Its [public PRIDE deposit](https://www.ebi.ac.uk/pride/archive/projects/PXD057390) includes the quantitative tables, software settings and lot information. The deposit specifies **unique peptides only**. Reporter normalization is disabled. This is one plex spanning the input fractions. There is no log transformation, additional scaling or imputation.

Set `JAR` to your OmicsMatic JAR. Use the unmodified public files or a complete export with compatible assignments. To start from the measured MS2 reporter intensities, supply all five files.

```sh
java -Xmx2g -jar "$JAR" maxquant-tmt aggregate \
  --msms inputs/msms.txt --mqpar inputs/mqpar.xml --evidence inputs/evidence.txt \
  --peptides inputs/peptides.txt --groups inputs/proteinGroups.txt \
  --peptides-used unique --out reconstructed
```

The program takes the following steps.

1. Read the ten raw `Reporter intensity 1` through `Reporter intensity 10` measurements from each match. Preserve the observed sample numbering. Ignore printed corrected values. The exported signals have already undergone peak measurement. No further injection-time multiplication is applied.
2. Apply the P144 correction below, then filter by the match's precursor ion fraction (`PIF`). A blank or literal `NaN` becomes MISSING_PIF. Values below the configured threshold become LOW_PIF. The inclusive cutoff in this implementation is 0.75 for P144. A channel count increments only for positive corrected signal.
3. Check the recorded MS/MS assignments in both directions. Sum accepted matches once per evidence row. Replace the linked feature intensities and counts. By default keep measured features without MS/MS IDs exactly once and report how many contributed. Use `--evidence-policy linked` to exclude these measurements. The absence of direct spectra does not imply the feature has zero signal.
4. Sum evidence by peptide using reciprocal IDs. Sum selected peptide measurements by protein group. Check unique and razor counts, group membership and the parallel `Peptide IDs` and `Peptide is razor` lists. Each peptide must have exactly one razor owner. No quantities are read from the protein report. Its IDs, membership and filtering flags supply the identification context.
5. Write `spectra.tsv`, `response.tsv`, `linked-evidence.tsv`, `peptides.tsv`, `assignments.tsv`, `protein-groups.tsv` and `summary.tsv`. The linked-evidence report is restricted to directly linked matches. By default the peptide and protein results also include measured unlinked evidence. Keep the reverse, contaminant and site-only flags for the separate [protein-groups](protein-groups.md) and [Perseus](perseus.md) analysis.

Two starting points use the study's own corrected measurements. Supplying `--evidence` without `--msms` uses the exported evidence signals for every row selected by the evidence policy. Omitting evidence uses peptide measurements directly. Both sum the raw, corrected and count columns separately and retain zero rows.

```sh
java -jar "$JAR" maxquant-tmt aggregate --peptides-used unique \
  --peptides inputs/peptides.txt --groups inputs/proteinGroups.txt \
  --evidence inputs/evidence.txt --out from-evidence
java -jar "$JAR" maxquant-tmt aggregate --peptides-used unique \
  --peptides inputs/peptides.txt --groups inputs/proteinGroups.txt --out from-peptides
```

For `unique`, the authoritative field is `Unique (Groups)` in peptides.txt. In P144, 777 nonunique peptides link to one surviving group. Counting links would misclassify them. For a separate sensitivity check, `--peptides-used razor` selects the designated owner, including shared peptides. This changes reporter counts in 1,208 groups. See the [Cox lab’s table definitions](https://github.com/cox-labs/coxdocs/blob/main/output_tables.qmd).

## Check the effect of evidence without MS/MS IDs

**Keep `--evidence-policy all` for the reported P144 reconstruction.** It is
the default. To test sensitivity to the link field, use `linked` on a
second run. Both policies require `--evidence` when specified explicitly.
Peptide-only input has no evidence-level links.

```sh
for policy in all linked
do
  java -Xmx2g -jar "$JAR" maxquant-tmt aggregate \
    --evidence inputs/evidence.txt --peptides inputs/peptides.txt \
    --groups inputs/proteinGroups.txt --peptides-used unique \
    --evidence-policy "$policy" --out "evidence-$policy" || exit $?
done
```

An evidence row is linked if it lists at least one valid integer in
`MS/MS IDs`. ID zero is valid. A row with several IDs contributes once.
The criterion is independent of the text in `Type`, the number of observed
reporter channels and any MS/MS count. With `--msms` and `--mqpar`, the
program checks reciprocal assignments and uses reconstructed MS2 values
after correction and PIF filtering. Without those files it relies on the
listed IDs and the deposited evidence intensities. The latter cannot check
those IDs against the underlying spectra.

The linked policy removes the measurements of unlinked rows from the sums
and keeps the original peptide identities, assignment rules, selection counts
and group flags. The command checks excluded measurements and links too.
A nonempty unlinked row must have a `MATCH` token in its hyphen-separated
type. A nonempty measurement has a positive raw value, corrected value or
reporter count. An empty result retains its audit tables and carries a
`NO_RESULT` warning. A malformed excluded row fails the run.

| File | How to read it |
| --- | --- |
| `evidence-types.tsv` | All evidence before peptide selection, grouped by literal type and presence of MS/MS IDs. |
| `group-evidence.tsv` | Two rows per protein group, including zeros, after unique or razor selection. Each selected peptide contributes once. |
| `protein-groups.tsv` | The chosen policy's final group sums. Use this table in [effects](tmt-effects.md). |

The two audit tables show row counts, nonempty counts and all 30 raw,
corrected and count totals. They retain the excluded contributions.
For each group sum only rows where `included` is true. Small differences
in the final digits can arise from the order of floating-point addition.
See `manifest.yaml` for the selected policy and input hashes.

**Interpretation limit.** Excluding a reporter measurement from fixed
identifications does not re-run a search with matching disabled. Avoid
using an absent link to infer how a peptide was identified. In the
[public study archive](https://www.ebi.ac.uk/pride/archive/projects/PXD057390),
all 1,907 nonempty unlinked rows carry the type `MULTI-MATCH-MSMS`. The
`MSMS` suffix alone would have misclassified those rows. The paper's
search remains subject to the [licensed runtime requirements](maxquant-workflows.md).

### Compare downstream decisions

Save the following as `profiles.tsv` alongside the two new directories.
Use the [three-group design and effects command](tmt-effects.md#run-the-comparison).
Check results on each profile's own panel and on their shared set separately.

```tsv
profile	policy	file
all	unique	evidence-all/protein-groups.tsv
linked	unique	evidence-linked/protein-groups.tsv
```

In P144, excluding unlinked measurements changed corrected intensities for
1,218 of 9,280 groups under the unique-peptide policy. One group (7358,
Q9H2K2) lost all ten corrected signals. It no longer met the complete-panel
requirement. These are sensitivity results using the study's exported
assignments. They do not establish whether any specific measurement was
correct or an association is biological.

On the same 8,557 proteins, excluding unlinked measurements added 7
t-test selections and removed 5. ANOVA added 12 and removed 8. These
counts use the specified design, thresholds and permutation draws.
See the [checked results and group IDs](tmt-evidence/RESULTS.json)
for separate results with each profile's own panel, razor peptides and
reconstructed MS2 measurements.

**Figure 3r has one discrepancy.** The original protein report and the
figure have 8,223 unique name matches. The remaining 335 points have no
one-to-one name comparison. BCAT2 has a calculated negative log10 p-value
of 0.8250174 and a plotted value of 0.82. This exceeds the 0.005 rounding
tolerance. The [figure check](tmt-effects.md) retains the original values.

### Reproduce the comparison

Use the eight files from `prepare.py` below and the original
[Figure 3r workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/41588_2025_2374_MOESM4_ESM.xlsx).
The [checker](tmt-evidence/verify.py) uses NumPy to reconstruct assigned
MS2 measurements, then sums from child rows independently of Java. It checks
all peptide and group values, both audit tables, counts and zero patterns.
The statistical comparison uses the existing [Perseus controls](tmt-effects/verify.py)
and .NET permutation draws with a 1e-7 absolute tolerance for numeric test
outputs. Decisions and membership must match exactly. The checker requires
Python 3.11 or later, NumPy, pandas, SciPy, openpyxl, PowerShell and the
built JAR. Use a new private output path and inspect `results.json`.

```sh
python -B docs/literature/tmt-evidence/verify.py --inputs inputs --figure Figure3r.xlsx \
  --jar "$JAR" --java /path/to/java --out private-comparison
```

## Historical and later correction models

```sh
java -jar "$JAR" maxquant-tmt spectra --msms inputs/msms.txt \
  --mqpar inputs/mqpar.xml --out linked
```

This computes the first two steps and the directly linked evidence sums. The P144 settings require a single TMT10 MS2 profile, 0.003 Da reporter tolerance, enabled PIF filtering, no extra base-peak or reporter-fraction threshold, and the label order 126C, 127N, 127C, 128N, 128C, 129N, 129C, 130N, 130C, 131N. The mass tolerance checks compatibility of the earlier peak measurement. It does not reassign peaks.

The historical response is inferred from the deposited raw and corrected values. All four manufacturer impurity offsets in `TMT-composition.rtf` for lot TE264412 match `mqpar.xml` across all ten channels. Each source column has central weight 100 and the four relative percentage weights. Divide by their total **including out-of-plex losses**. Assign each impurity to the channel of the indicated nominal mass shift and matching C/N series when it exists. Remove unmeasured channels from the equations, solve the active linear system and clip negative values to zero. A lone positive channel is passed through in this historical profile. The earlier [reporter-quant](reporter-quant.md) command uses a separate nonnegative least-squares fit on prepared centroids.

```sh
java -jar "$JAR" maxquant-tmt correct --input observations.tsv \
  --matrix response.tsv --out corrected
```

This separate operation implements the [2025 description](https://doi.org/10.1021/acs.jproteome.4c00869). Provide 1–32 channels, with exact shared labels in both tables. The measurements header begins with `id`. The matrix header begins with `channel` and contains true channels across the columns. Measured row names follow the same order. Supply nonnegative weights in a square matrix. Each row is normalized once. Zero observations remove the corresponding rows and columns. LU solves the reduced equations. Negative estimates are clipped without refitting. Singular active systems fail. The output is `corrected.tsv`. Do not substitute this model for the historical response above.

## Independent validation

Use Python 3.11+ with NumPy and pandas. The [pinned sources](maxquant-tmt/sources.json) identify the exact PRIDE byte ranges, CRCs and SHA-256 hashes. No licensed software, original study tables or raw spectra are distributed. A full local set of those files can be supplied with `prepare.py --local DIR`.

```sh
python docs/literature/maxquant-tmt/prepare.py --out inputs
python docs/literature/maxquant-tmt/verify.py --inputs inputs --jar "$JAR" --out comparison.json
```

The verifier derives the emission matrix from the RTF, independently solves each channel pattern in NumPy, and groups child rows using pandas. It tests all 1,024 active-channel patterns separately for the 2025 model. It checks the original arithmetic at the precision of the five-significant-digit exports, propagating half a final printed unit through the calculations. Counts and zero patterns are checked separately.

| From the study’s evidence measurements | Rows | Exact counts | Intensities within printed precision |
| --- | ---: | ---: | ---: |
| Peptides | 99,225 | 992,250 | 1,984,500 |
| Protein groups | 9,280 | 92,800 | 185,600 |

P144 includes 221,513 evidence rows and 335,307 linked spectrum matches. Of 20,903 evidence rows without MS/MS links, 1,907 carry measured signals. The unique-only selection includes 90,365 peptides. Of the 9,280 original groups, 8,914 have signal before downstream identification filters.

Of the 335,307 matches, 264,608 passed the precursor ion fraction (PIF) filter, 60,447 fell below 0.75 and 10,252 lacked a PIF value. Ten matches had only one positive channel before filtering. In all ten the deposited correction preserved the observation.

All 3,353,070 corrected spectrum intensities agreed within the propagated rounding bounds, with no changes between zero and positive signal. The largest absolute difference was 96.257 intensity units. The end-to-end comparison rebuilt 200,610 directly linked evidence rows, retained the unlinked measurements, and found no count discrepancies or intensities outside those bounds at the evidence, peptide or protein-group level. Agreement at exported precision cannot establish the original unrounded intensities or the internal algorithm used by MaxQuant.

For the separate 2025 correction, all 1,024 channel patterns agreed with the independent calculation to within 2 × 10⁻¹². That check included 458 negative estimates clipped to zero.

## Compare downstream selections

Use [maxquant-tmt effects](tmt-effects.md) to compare the exported protein groups with one or more reconstructed profiles. The P144 check traces the effects of peptide assignment and export precision through eligibility, normalization, permutation tests and Figure 3r. The licensed search remains pending.
