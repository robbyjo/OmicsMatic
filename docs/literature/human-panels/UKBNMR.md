# NMR biomarker correction and ratios with ukbnmr

Use `ukbnmr prepare-rap` to convert Research Analysis Platform headers, then `correct-original` on the **full export**. Earlier extraction of concentrations drops technical covariates the correction needs. For already corrected concentrations with the [ukbnmr 2.2](https://cran.r-project.org/src/contrib/Archive/ukbnmr/ukbnmr_2.2.tar.gz) short names, run `ratios` directly.

**Check which algorithm ran.** Read `runtime.tsv`, `WARNINGS.md` and any `original-warnings.txt`. Algorithm 2 can switch to algorithm 1 if a shipment plate cannot be mapped to a processing batch. In our comparison the original robust regression reached its 20-step limit on the algorithm 1 and fallback examples. Exact reproduction of those results includes the warning. Before interpreting a fit, review the inferred batch assignments, regression convergence and the processing fields.

**SKIP3 means the required analysis did not run.** Check the input path, `--rscript` executable and `--r-library` directory. If installation is allowed, use an isolated library with the tested dependencies below. If installation is unavailable, report the skipped correction. The three native commands run independently.

**FAIL2 means the analysis failed.** Read `analysis-status.json` and the diagnostic, check the field names, timestamps, missing values and column counts, then retry with a new output path. The tested failures and skips returned no scientific product.

## Choose the command

| Command | Input and output |
| --- | --- |
| `prepare-rap` · Java | Converts `p23400_i0` to `f.23400.0.0` using the [R010 authors’ rule](https://github.com/comp-med/ukb-mgwas/blob/9f1f1fb7c73433dfce264715d7bd7ff1657ddea6/01_preprocess/QC/runQC.R#L9-L14). Check any remaining suffixes. Sample, QC and processing fields stay in `raw.tsv`. |
| `correct-original` · R adapter | Runs `ukbnmr::remove_technical_variation`. Returns `biomarkers.tsv`, `sample_processing.tsv`, `log_offset.tsv`, `outlier_plate_detection.tsv` and, by default, `biomarker_qc_flags.tsv`. See [the correction method](https://doi.org/10.1038/s41597-023-01949-y). |
| `extract-biomarkers` · Java | Reshapes ukbconv (`23400-0.0`), ukbtools (`cholesterol_f23400_0_0`) or R-ready (`f.23400.0.0`) columns into `biomarkers.tsv` with `eid` and `visit_index`. This is useful for inspecting raw concentrations. |
| `ratios` · Java | Computes eligible ratios in `ratios.tsv`. Check each action, operand and multiplier in `formulae.tsv`. |

Use UTF-8 tab-separated input, optionally gzip-compressed, with a header. For correction provide shipment plate 23649, spectrometer 23650, measured and prepared timestamps 23658 and 23659, and well position 23660. Include processing batch 20282 where available. The default algorithm 2 uses batch-specific row and column adjustments and spectrometer time bins. Use `--remove-outlier-plates false` to keep flagged plate values. Use `--skip-biomarker-qc-flags true` only when omitting the original flag computation is appropriate. [Processing field catalog](https://biobank.ndph.ox.ac.uk/crystal/label.cgi?id=222)

Set `JAR` to the executable package. Set `RSCRIPT` and `RLIB` to the tested R executable and its library. Each output path must be new.

```sh
java -jar "$JAR" ukbnmr prepare-rap --input rap.tsv.gz --out prepared
java -jar "$JAR" ukbnmr correct-original --input prepared/raw.tsv --algorithm 2 \
  --rscript "$RSCRIPT" --r-library "$RLIB" --out corrected
java -jar "$JAR" ukbnmr extract-biomarkers --input prepared/raw.tsv --out raw-concentrations
java -jar "$JAR" ukbnmr ratios --input corrected/biomarkers.tsv --out ratios
```

**Ratio semantics.** Supply comparable concentration units for each pair of operands. For example, `Omega_3_pct_PUFA` is 100 × (Omega_3 / PUFA), while `Total_FC_by_CE` is Total_FC / Total_CE. If any of the 81 standard ratio columns already exists, the entire standard group is left alone. Each of the 76 extensions is recomputed when both operands exist. An existing extension without its required operands is removed. Use `NA` for missing values. The arithmetic distinguishes `NA`, `NaN` and signed infinities. A missing constituent and a measured zero have different meanings. [Release wrapper](https://github.com/cran/ukbnmr/blob/b2d0eee1e9f42df57e37b344bd48fe65793088fb/R/compute_biomarkers_user.R) · [Formula source](https://github.com/cran/ukbnmr/blob/b2d0eee1e9f42df57e37b344bd48fe65793088fb/R/compute_biomarkers_internal.R)

## Which study steps were verified?

The screen of 250 article bodies identified three explicit uses. [R034](https://doi.org/10.1038/s41586-024-07148-y) cited the correction method without naming a particular implementation. We checked the three released workbooks against the original 2.2 dictionary. It lists 251 primary fields including `Corrected_Ala` and `Glucose_Lactate`. The 249-trait study panels omit these two entries.

| Paper | Authors’ processing | Recomputed from released tables |
| --- | --- | --- |
| [R010 · Zoodsma et al.](https://doi.org/10.1038/s41588-025-02355-3) | Converted RAP names and used correction algorithm 2 under ukbnmr 2.2. Sample exclusions and imputation were separate steps. | [Tables 1–2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12513840.1/41588_2025_2355_MOESM4_ESM.xlsx) list 249 traits and 29,824 sentinel associations across 753 regions. |
| [R040 · Namba et al.](https://doi.org/10.1038/s41586-025-10054-6) | Removed technical variation and calculated 76 additional ratios. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM2_ESM.pdf) lists 2.2. The algorithm argument is unspecified. | [Table S28](https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx) contains the same 325 distinct identifiers in each of BBJ1 and UKB1, covering all 249 primary and 76 additional traits. |
| [R042 · Tambets et al.](https://doi.org/10.1038/s41586-026-10532-5) | Corrected Estonian and UK biobank measurements for technical effects, including spectrometer and batch. The version and algorithm are unspecified. | [Tables S1–S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13391353.1/41586_2026_10532_MOESM3_ESM.xlsx) list 249 traits, 56 marked representative. The median cross-biobank genetic correlation was 0.9101. |

**Cohort corrections remain unverified.** Individual measurements, processing metadata and the corresponding authorized data access would be needed. The workbooks check panel membership and reported summaries. Their association counts and genetic correlations cannot quantify correction accuracy.

## Numerical checks

[Aggregate results and executable hashes](UKBNMR-RESULTS.json) cover the public and cumulative JARs. Both ran the same comparisons against ukbnmr 2.2.

* **Correction** matched 22 of 23 direct R tables byte for byte. In the plate calibration, 132 isoleucine values differed by at most 1.12 × 10⁻¹⁶, within the prespecified tolerance of 10⁻¹² × max(1, |reference value|). Both builds returned identical outputs. The five comparisons cover both QC algorithms, retaining outlier plate values, omitting flags, gzip input, batch inference and fallback. The package supplies an independently randomized 10-row example. A separate calibration uses all 3,189 observed plate mappings across 19 batches with eight constructed rows per plate. The controlled concentrations do not represent participants.
* **RAP conversion and extraction** used the 39-field package example expressed in RAP form. Header conversion followed by correction matched five R tables. The ratio command read the quoted `biomarkers.tsv` directly and matched all 144 output cells. Six extraction controls included a 251-field dictionary case. Four layouts of the measured donor matrix each matched all 10,128 cells and the original order.
* **Formula coverage** included all 157 names, operands, multipliers and their original order. All 20,220 outputs matched `compute_extended_ratios`, including missing values and signed infinities. Four profiles from [119 UK Biobank field summaries](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=23400) provided 628 comparisons. Each profile combines marginal field statistics and cannot describe individual observations.
* **Plasma fatty acids** from [CDC NHANES](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2003/DataFiles/SSFA_C.htm) supplied 1,778 observations. Molar sums of 24 measured fatty acids provided a separate check of the arithmetic. Of 19,558 ratio outputs, 2,986 were missing. Gas chromatography and mass spectrometry used different assay definitions from Nightingale NMR.

### Independent plasma observations

[University of Florence, ST001785](https://doi.org/10.21228/M8470J) provided a Bruker NMR panel from 844 donors. The preparation script converts cholesterol from mg/dL to mmol/L using 10/386.65 and apolipoproteins to g/L using 0.01. An independent calculation uses the original mass units, whose common conversion factors cancel. The sensitivity analysis derives esterified cholesterol as total minus free cholesterol in four lipoprotein classes. It reuses the five original ratios.

| Input | Ratios per donor | Values checked | Matching missing cells | Largest finite Java–R difference |
| --- | ---: | ---: | ---: | ---: |
| Ten measured concentrations | 5 | 4,220 | 176 | 4.55 × 10⁻¹² |
| Above plus four derived complements | 13 | 10,972 | 528 | 4.55 × 10⁻¹² |

**Review implausible percentages.** The measured panel yielded 99 percentages outside 0–100. Including the complements yielded 198. The checks preserve these values without clipping. Compare the underlying assay definitions before interpreting them.

The [source publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC8158518/) allows a separate check of blank values. Omitting blanks reproduced 20 of 42 group means and 10 of 21 AUCs within the printed precision. Assigning zero to every blank produced 38 and 21 matches, respectively. The four unresolved means differed by up to 0.0966 mg/dL. Only this sensitivity analysis assigned zero. All ratio analyses kept blanks missing.

## Reproduce the checks

The tested environment used Linux, Java 21, Python 3.12, openpyxl 3.1.5, R 4.3.2, ukbnmr 2.2, data.table 1.14.8, bit 4.0.5, bit64 4.0.5, MASS 7.3-60 and foreign 0.8-85. Set `R_LIBS_USER` so `"$RSCRIPT" --vanilla` loads these versions. With R 4.6.2 and data.table 1.18.99, subtraction of dates returned `difftime`, incompatible with this release’s regression. The adapter detected this and skipped correction.

Use the [comparison driver](../../../tools/literature/human_panels/ukbnmr_check.py) from the repository root. Set `SHA` to the trusted SHA-256 for the chosen JAR. Use a new private directory per run. Keep the study sources, intermediate tables and sample-level results in an authorized environment.

```sh
set -eu
umask 077
export R_LIBS_USER="$RLIB"
CHECK=tools/literature/human_panels/ukbnmr_check.py
python3 "$CHECK" --part correction --rscript "$RSCRIPT" --jar "$JAR" \
  --sha256 "$SHA" --work correction-check
```

For the other checks, obtain the public inputs at the [recorded URLs and SHA-256 digests](../../../tools/literature/human_panels/ukbnmr_sources.json). Save each input under its listed relative path in `$SOURCES`. The driver checks the digests before reading. If a website now serves different bytes, restore the recorded edition or run an independent part.

| `--part` | Files relative to `$SOURCES` |
| --- | --- |
| `correction` | Uses the installed ukbnmr 2.2 package and its example data. |
| `studies` | `study/R010.xlsx`, `study/R040.xlsx` and `study/R042.xlsx` |
| `donors` | `study/control-wb` (the original mwTab JSON) and `study/donor.xml` |
| `profiles` | `ukbnmr_2.2.tar.gz`, `native/refs/SSFA_C.xpt` and the 119 `native/refs/field-<ID>.html` files |
| `all` | All of the above |

```sh
python3 "$CHECK" --part all --rscript "$RSCRIPT" --jar "$JAR" \
  --sha256 "$SHA" --sources "$SOURCES" --work complete-check
```

Read `summary.json` and the warning files in the private output. Five diagnostic cases run by default. To repeat the sixth, pass `--incompatible-library DIR` on a Linux test machine where `/usr/bin/Rscript` uses the incompatible data.table release and `DIR` contains an isolated copy of ukbnmr 2.2. The driver checks that each diagnostic leaves no `biomarkers.tsv`. The published record contains aggregates only.
