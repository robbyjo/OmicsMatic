# Genetic and transcriptomic concordance

`ldsc-tools rg-expression` measures whether pairs of traits with similar genetic effects also have similar expression changes. It runs in Java without R or Python. It joins **unordered trait IDs** and computes Spearman’s correlation across pairs, using average ranks for ties. The sign of each input is retained.

**Check `analysis-status.json` and `WARNINGS.md` before interpreting results.** Only `OK` rows in `concordance.tsv` carry estimates. A trait can occur in several pairs. An ordinary significance test assuming independent pairs would ignore this dependence. The command reports descriptive coefficients without that test.

## Connect the two analyses

1. Prepare signed genetic correlations from [LDSC batch analysis](ldsc-batch.md). Use `correlations.tsv`. Inspect `pairs.tsv` first for skipped or failed associations. Select at least three unique traits and supply one finite genetic estimate per unordered pair, with columns `trait1`, `trait2` and `rg`. A `status` column, if present, must say `OK`. Extra genetic pairs, missing pairs and duplicates fail validation. Estimates outside the unit interval are flagged and kept as given.
2. Supply raw expression similarities. Either use one table with columns `assay trait1 trait2 rho` or list square expression matrices using `--matrices`. A matrix list has columns `assay file`. Paths resolve relative to the list. Each file needs a first column named `id`, unique matching row and column names, symmetric values and diagonals of 1 or `NA`. All requested traits must be present. The list can point directly to `raw.tsv` from `complexheatmap prepare-correlations`. Avoid the display file `matrix.tsv`, which substitutes zero for undefined correlations. If a subclass lacks a disorder, use the long table so that absent comparisons can be identified.
3. Use matching trait IDs in both inputs and specify the complete genetic panel with `--traits`. A pair may be reversed. Repeated, self or malformed pairs fail. Additional expression pairs outside the panel are counted separately and ignored. Use tab-delimited UTF-8 files, optionally gzip-compressed with a `.gz` suffix.

With three traits, the genetic file could contain

```text
trait1	trait2	rg
A	B	0.1
A	C	0.4
B	C	0.7
```

The corresponding expression file might contain

```text
assay	trait1	trait2	rho
X	B	A	0.5
X	A	C	0.2
X	B	C	0.7
Y	A	B	0.3
Y	A	C	NA
Y	C	B	0.6
```

```sh
java -jar omicsmatic.jar ldsc-tools rg-expression --traits A,B,C \
  --correlations correlations.tsv --expression expression.tsv --out comparison
```

Assay X has Spearman’s ρ of 0.5. Y is missing A–C. By default, Y and both aggregate estimates are undefined. For an alternative analysis with varying assay counts, add `--missing available` and choose a fresh output path.

| Option | Default (`complete`) | Explicit `available` |
|---|---|---|
| `--missing` | Each pair needs all assays to enter the mean and median. | Calculate both across finite assays for each pair. Each pair still needs at least one assay. |
| `--assay-pairs` | Each individual assay needs every genetic pair. | Compute the assay’s coefficient using the observed pairs if at least three remain. |

No missing value is imputed. Each aggregate needs all requested trait pairs. Apply the two options independently. When denominators differ, interpret the ordering of assays with care.

## Results and recovery

- `observations.tsv` shows every expected assay–pair combination with the signed genetic estimate and the expression value or an explicit absent or undefined status.
- `pairs.tsv` gives counts and the arithmetic mean and median of the expression coefficients for each pair. These summaries are calculated **before** ranking.
- `concordance.tsv` reports the two aggregate comparisons followed by assays in decreasing order of concordance. `pairs_used` counts finite matches, including those available for a comparison that cannot be reported. `manifest.yaml` records SHA-256 digests, the trait panel and both missing-data policies.
- **NO_RESULT** means the comparison lacks the required pairs or has constant ranks. Restore missing values where possible. A constant rank vector has no defined correlation. Exit code 0 can include these rows.
- **SKIP3** means an input was unavailable. Restore the file or correct its path and retry with a fresh output directory.
- **FAIL2** means validation or execution failed. Check the named cause, including repeated pairs, identifier mismatches, nonfinite genetic estimates and asymmetric matrices. Correct the inputs and retry with a fresh output directory.

## P024 and Figure 5

[Lee et al. in Nature](https://pmc.ncbi.nlm.nih.gov/articles/PMC13600946/#Fig5) compare 15 genetic correlations across AD, DLBD, PD, FTD, SCZ and BD with transcriptomic similarities from 27 subclasses. The [published LDSC commands](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/8_genetics/ldsc.sh) and [expression heatmap code](https://github.com/DiseaseNeuroGenomics/PsychADxD/blob/168c2435f9ed026b2fd38ad34681bca41853d884/5_cross-disorder_expression/PsychAD_cross-disorder_dreamlet.r) do not provide a final executable comparison for panels 5f–g. The heatmap’s treatment of shared genes is specific to that analysis. The final comparison’s gene filter and handling of incomplete pairs cannot be inferred from the heatmap.

**The caption and the plotted result differ.** The text refers to an average. The panel 5f caption refers to a median. In the [versioned PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13600946.1/PMC13600946.1.pdf), panel 5e has 743 identifiable vector markers across 28 pairs, including 400 of 405 possible observations for the six-trait comparison. Five pairs involving PD have 26 observations each. All other selected pairs have 27.

| Reconstruction using the 15 selected pairs | Spearman’s ρ |
|---|---:|
| Rank order of the markers in panel 5f | 0.603571 |
| Mean over available panel 5e markers, compared with panel 5d | 0.603571 |
| Median over those markers, compared with panel 5d | 0.564286 |

The mean reproduces all 15 plotted ranks and rounds to the reported 0.604. The maximum absolute position difference after axis calibration is about 0.0000222 expression correlation units. Two genetic values are extremely close. Rounding the points before ranking can change the result. The coordinate checks are independent of the original fit and participant data.

**Subclass comparison remains uncertain.** Panel 5e does not label the individual markers. As an exploratory check, the verifier assumes the within-pair drawing order follows the bars in panel 5g, with EN_L5_ET missing for pairs involving PD. The absence of PD estimates for this subclass is consistent with Supplementary Table 4. With that ordering and exact trait joins, the inferred subclass coefficients differ from all 27 digitized bars by more than 0.0001. A diagnostic on copies tested each of 210 single substitutions. Assigning the DLBD–FTD expression values to BD–FTD brought all bars within 0.000052 of the digitized values. This observation cannot establish the original ordering, inputs or cause. The Java command always joins each pair to its own observations. Do not reassign pairs.

The [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC13600946.1/41586_2025_9573_MOESM3_ESM.zip) supplies aggregate expression effects at limited precision. The optional table check uses the six relevant sheets of `PsychAD_SupplementaryTable4.xlsx`. It tests all common genes, common nonshared genes, FDR below 0.05 in either or both traits, and four additional rules combining that FDR threshold with a signed or absolute estimate of at least 0.5 in either or both traits. These are sensitivity analyses. The workbook alone does not establish that its estimate has the log2 fold-change scale described in the methods. For example, across 1,529,477 rows from six sheets, using all common genes gives 400 finite similarities, with ρ of 0.628571 for the mean and 0.614286 for the median. None of the eight filters reproduces the plotted 0.603571 exactly. When a pair has no finite estimates, the corresponding aggregate comparison remains undefined.

## Verify independently

Only these checks need Python. Use Python 3.11 or later with NumPy, SciPy, pandas and pypdf. If an optional dependency or study file is unavailable, skip its comparison. Obtain the PDF and workbook from the links above. Both scripts check the SHA-256 digests of the original files. Run from the repository root and point `--jar` to your built JAR. Use a fresh output filename for each run.

```sh
python docs/literature/ldsc-expression/verify.py --jar omicsmatic.jar --out synthetic.json
python docs/literature/ldsc-expression/figure5.py --jar omicsmatic.jar --pdf PMC13600946.1.pdf --out figure.json
python docs/literature/ldsc-expression/table4.py --jar omicsmatic.jar --pdf PMC13600946.1.pdf \
  --table4 PsychAD_SupplementaryTable4.xlsx --out table4.json
```

The [synthetic check](ldsc-expression/verify.py) starts with six simulated GWAS tables and four expression assays. It runs both upstream Java commands, verifies 60 individual values and checks missing, malformed and undefined inputs. The [figure check](ldsc-expression/figure5.py) uses the published PDF geometry. The [workbook check](ldsc-expression/table4.py) starts from the original supplementary estimates. Neither study check repeats participant analysis or refits the original GWAS.
