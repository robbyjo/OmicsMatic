# Reporter quantification from prepared measurements

**Check the iBAQ charge setting and zero counts.** The [Java measurement workflow](ibaq/evidence.md) reads paired settings, checks raw-file assignments and preserves undefined values. Five human exports supplied 51,635 numeric comparisons. P230 still lacks original linked features.

**Check MaxQuant settings and sample assignments before combining intensities.** [Native design and export checks](maxquant-workflows.md) cover the P144 deposit and independent DDA and MaxDIA controls. Licensed search validation is pending.

`reporter-quant` produces a `protein-groups.tsv` accepted by the existing [protein-groups command](protein-groups.md). Both stages run in Java. All tables are tab-separated UTF-8 with headers. Gzip inputs use the `.gz` suffix. Use a new output directory for each command.

**Scope and limitations.** The input already identifies the spectra, measurements and protein groups to include. The command performs no raw-file conversion, spectral search, peptide assignment, protein inference or identification error control. It runs neither MaxQuant nor Andromeda. MaxQuant remains pending. The checks below use synthetic measurements. The separate [human export comparison](ibaq/README.md#human-export-checks) documents abundance discrepancies despite agreement on theoretical counts. Original study results and vendor software equivalence are unverified.

## P144 · TMT10plex MS2

[Boscenco et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597822/) used MaxQuant 1.6.14.0 with an MS2 reporter tolerance of 0.003 Da, manufacturer correction factors and precursor ion fraction (PIF) filtering. Their methods do not give a numerical PIF cutoff or lot-specific factor table. **Supply the cutoff and actual lot certificate for your experiment.** The [P144 archive](maxquant-tmt.md) confirms 0.75 for that study and includes its lot factors. Use maxquant-tmt for the historical correction and group assignments. The generic NNLS calculation below is separate.

```text
java -jar omicsmatic.jar reporter-quant tmt --input peaks.tsv --assignments spectra.tsv --proteins groups.tsv --correction lot.tsv --basis total --min-pif 0.75 --out measured --no-config --no-log
java -jar omicsmatic.jar protein-groups tmt --input measured/protein-groups.tsv --design reporters.tsv --out filtered --no-config --no-log
```

### Inputs for a single plex

| File | Required columns and meaning |
|---|---|
| `peaks.tsv` | `spectrum`, `mz`, `intensity`. One row per positive m/z centroid with finite nonnegative intensity. Include only assigned MS2 spectra. Do not combine plexes. |
| `spectra.tsv` | `spectrum`, `protein_id`, `pif`. One unique spectrum ID per assignment. Use a prepared PIF between 0 and 1. Identify a protein group by its exact metadata ID, preserving semicolons. |
| `groups.tsv` | `Protein IDs`, `Unique peptides`, `Reverse`, `Potential contaminant`, `Only identified by site`. One row per group. Supply the original nonnegative unique count and flags as blank or `+`. The downstream command applies those filters. |
| `lot.tsv` | `channel`, `minus2`, `minus1`, `plus1`, `plus2`. Each source channel occurs once. Use the four **percentage** values for isotope offsets −2, −1, +1 and +2 in that order. A value of 5 means five percent. |
| `reporters.tsv` | Downstream design with `sample` and `group`. Each sample must name a corrected column exactly, for example `Reporter intensity corrected 0`. Use the experiment's assignments and the index mapping in `measured/channels.tsv`. |

The order for zero-based reporter indices is 126, 127N, 127C, 128N, 128C, 129N, 129C, 130N, 130C, 131. See [Thermo Fisher's TMT10plex mass table](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/MAN0016969_2162457_TMT10plex_UG.pdf#page=9) and the pinned [OpenMS channel definitions](https://github.com/OpenMS/OpenMS/blob/e88b12057c220219159457da333f936c6e5c63c0/src/openms/source/ANALYSIS/QUANTITATION/TMTTenPlexQuantitationMethod.cpp). Isotope offsets follow the affected channels specified by that table. They are not adjacent channel indices.

### Choose the lot basis carefully

* `--basis total` follows the [OpenMS total percentage convention](https://github.com/OpenMS/OpenMS/blob/e88b12057c220219159457da333f936c6e5c63c0/src/openms/source/ANALYSIS/QUANTITATION/IsobaricQuantitationMethod.cpp). The main isotope gets 100 minus the sum of the four percentages. Divide all five contributions by 100.
* `--basis relative` handles [certificates reporting the main isotope as 100](https://documents.thermofisher.com/TFS-Assets/CMD/Reference-Materials/PP-TMT-Multiplexed-Protein-Quantification-HUPO2015-EN.pdf#page=26). Divide each contribution, including the main value of 100, by 100 plus the sum of the four percentages. This option estimates total source intensity under the supplied five-component model.

Measured losses outside the ten reporters still reduce the main fraction. An `NA` offset is accepted only for an out-of-panel destination and contributes zero. Check for a certificate with additional isotope terms before using the four-offset model. No lot data are bundled or substituted.

### Processing and review

1. Within each spectrum, select the nearest positive peak satisfying |observed − target| **< 0.003 Da**, using decimal bounds. Equal distances favour lower m/z. Identical positions retain the first positive peak. The [OpenMS extractor](https://github.com/OpenMS/OpenMS/blob/e88b12057c220219159457da333f936c6e5c63c0/src/openms/source/ANALYSIS/QUANTITATION/IsobaricChannelExtractor.cpp) motivates the nearest-positive rule. Missing channels contribute zero to the measured vector.
2. A measured spectrum must have PIF **at least** the specified cutoff and at least one positive reporter. Review `spectra.tsv` for inclusion status, counts and relative residual norm. Excluded spectra have `NA` corrected values in `reporters.tsv`, which also records measured positions, candidate counts and raw values.
3. In `response.tsv`, rows are observed reporters and columns are source tags. For each included spectrum fit the nonnegative source vector minimizing the Euclidean residual of the predicted reporters. This follows the [OpenMS NNLS correction approach](https://github.com/OpenMS/OpenMS/blob/e88b12057c220219159457da333f936c6e5c63c0/src/openms/source/ANALYSIS/QUANTITATION/IsobaricIsotopeCorrector.cpp) using the project's active-set solver. Scaling by the maximum observed intensity during the fit preserves the original intensity units on output. Inspect large residuals before aggregation.
4. Sum the corrected spectrum values per supplied group and channel. Groups without retained spectra receive `NA`. This is an explicit summation rule. No additional normalization or automatic shared-measurement allocation is applied. The downstream TMT command removes flagged groups and those lacking unique peptides, then checks replicate completeness.

## P230 · iBAQ

For complete label-free exports, [reconstruct measured contributions](ibaq/evidence.md) before dividing by the observable count. Charge selection can materially change the result. Preserve P230's published values.

[Yoon et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11339613/) used MaxQuant 2.2.0.0 for label-free iBAQ quantification. The native calculation divides the sum of supplied linear intensities by the [number of theoretically observable peptides](https://pmc.ncbi.nlm.nih.gov/articles/PMC4510071/) for the group. Supply positive counts or [calculate and audit them from the matching FASTA](ibaq/README.md). Check the study’s measurement assignments before reconstructing published iBAQ values. Do not substitute observed row counts or the TMT unique-peptide field.

```text
java -jar omicsmatic.jar reporter-quant ibaq --input intensities.tsv --proteins counts.tsv --out abundance --no-config --no-log
java -jar omicsmatic.jar protein-groups ibaq --input abundance/protein-groups.tsv --design samples.tsv --out prepared --no-config --no-log
```

* `counts.tsv` provides unique `Protein IDs` and a positive integer `observable_peptides` per group.
* `intensities.tsv` contains `sample`, `protein_id`, `measurement` and `intensity`. Each numerical observation must have a unique measurement ID within its sample. Supply finite, nonnegative, unlogged values. Decide assignments and how to handle shared observations before export.
* `ibaq.tsv` audits the number of observed rows, sum, denominator and result. Blank or `NA` values are excluded. Groups with no observed intensity in a sample get `NA`. An observed sum of zero remains zero. The wide table uses sample names in first-observed order.
* `samples.tsv` supplies the downstream `sample` and `group` design. Downstream processing treats zero as missing and applies log2, two-thirds completeness per group and MinDet. Quantification alone does not perform comparisons or significance testing.

## Diagnostics and validation

**SKIP3** means a required local file is absent. Restore it and retry. **FAIL2** means invalid input, options or numerical fit. Check IDs, assignments, denominator counts, units, percentage basis and all ten correction rows. Review stderr, `analysis-status.json` and `WARNINGS.md`. Failed and skipped analyses publish no partial measurement tables. Zero retained spectra produce a prominent warning and missing group values.

For [independent verification](reporter-quant/verify.py), download the [pinned OpenMS channel source](https://raw.githubusercontent.com/OpenMS/OpenMS/e88b12057c220219159457da333f936c6e5c63c0/src/openms/source/ANALYSIS/QUANTITATION/TMTTenPlexQuantitationMethod.cpp) as `reference/TMTTenPlexQuantitationMethod.cpp` without changing line endings. Its SHA-256 is `4511beaec28be00b66303700f3eb9da219fdee04b65657241889b44888c3cf15`. The verifier parses the numerical channel table directly. Use Python 3.11 or newer with NumPy and SciPy (tested with NumPy 2.4.4 and SciPy 1.17.1).

```text
python -I -B -X utf8 docs/literature/reporter-quant/verify.py --source reference --java /path/to/java --jar omicsmatic.jar --out reporter-check.json
```

Synthetic controls include known mixtures, a constrained nonnegative solution, interfering centroids, a strict mass-window edge, PIF boundaries, missing values and flagged groups. The verifier compares 80 corrected channel values with SciPy NNLS across the two lot conventions, checks 24 iBAQ entries, runs both downstream handoffs and checks missing-file and invalid-denominator behavior.
