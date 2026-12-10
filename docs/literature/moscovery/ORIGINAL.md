# Original MosCoverY v1

`moscovery normalize-original` runs the authors’ R script on one sample. `moscovery estimate-original` executes the two analysis blocks from the cohort notebook. The paper links the GitHub repository. The archived v1 release identifies commit `9244f6760b0a3200ad45389a65798217a05a49dc`; all 22 files in its Zenodo archive match that commit. The source uses the GNU GPL, version 3. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12696490/) · [Zenodo release](https://doi.org/10.5281/zenodo.14205915) · [Git source](https://github.com/ValeraKus/mLOY_Exomes/tree/9244f6760b0a3200ad45389a65798217a05a49dc)

## Install

The release names R and tidyverse without version numbers. The normalization script loads dplyr; the numerical notebook blocks use base R and stats. The qualified environment uses R 4.6.2 and dplyr 1.2.1. The installer compiles dplyr into a private library and reuses version-matched dependencies. Add `--all-dependencies` to compile all 15 packages. An R toolchain and C++ compiler are needed.

```sh
python3 tools/literature/moscovery/runtime_install.py --prefix "$PWD/moscovery-v1" --download
export MOSCOVERY_SOURCE_DIR="$PWD/moscovery-v1/source"
export R_LIBS_USER="$PWD/moscovery-v1/lib"
```

For an offline install, restore `MosCoverY-v1.zip` and `r-dependencies-v1.zip` with the generation-bound commands in ORIGINAL-REFERENCES.json and replace `--download` with `--source-zip MosCoverY-v1.zip --dependency-bundle r-dependencies-v1.zip`. Outside the checkout, add `--references /path/to/ORIGINAL-REFERENCES.json`. A personal installation can be selected with `--source-dir`, `--rscript` and `--r-library`. An exploratory build of dplyr 1.1.4 failed under R 4.6.2 because it referenced removed R C APIs. [Reference manifest](ORIGINAL-REFERENCES.json) · [Installer](../../../tools/literature/moscovery/runtime_install.py)

## Individual normalization

```sh
omicsmatic moscovery normalize-original --id HG002 --regions sample.regions.bed.gz \
  --groups exome_capture_matched_intervals.groups.bed --out sample-score
```

Supply the median depth at each interval from mosdepth 0.3.3. The regions file has four headerless columns giving chromosome, start, end and median depth. The matching file has five headerless columns giving chromosome, start, end, a 0/1 Y indicator and matching subclass. Use the matching reference build and capture panel. The source joins on all three coordinate fields, retaining repeated matches. It groups control depths (`chrY == 0`) by subclass, divides each Y target depth (`CHR == "chrY"`) by its matched median, then takes the median of these ratios. The two filters refer to different columns.

`score.tsv` contains `id` and `chrY_norm` separated by tabs. It preserves the supplied ID and the score text from the source. The original headerless result is available as `normYcov.N.txt`. The script extracts a 32-bit integer from the input basename. The adapter supplies a numeric basename in its private working directory and records `source_eid` in `settings.tsv`. A nonnumeric display label uses surrogate 1. A missing control group, an empty Y intersection or a zero denominator can produce `NA` or `Inf`. Those original outcomes are preserved with a warning.

## Cohort estimation

Combine sample scores into one TSV headed `id` and `chrY_norm`, with one row per observation. Repeated labels remain separate observations and generate a warning. A header-only cohort yields an empty estimates table and undefined cohort statistics. The paper reports differences among capture panels, so the selected cohort determines the rescaling and threshold. The public reference-sample benchmark assesses implementation behavior.

```sh
omicsmatic moscovery estimate-original --scores cohort-scores.tsv --out cohort-estimates
```

The notebook leaves its data path blank. The adapter supplies the cohort table and executes its original rescaling, threshold, strict cutoff and three cell-fraction assignments. `cohort.tsv` gives the raw median, scaled quartiles, IQR and cutoff. `estimates.tsv` contains scaled coverage and the binary call for each input sample. The source subtracts the cohort median from raw coverage and adds 0.5. Its cutoff is Q1 minus 1.5 times the IQR using R type-7 quartiles. A sample on the cutoff receives zero.

- `mLOY_CF_script` records the final value in the released notebook. The final assignment returns zero for scaled coverage at least 0.5 and otherwise returns scaled coverage itself. It overwrites the earlier linear transformation and can produce a negative value.
- `mLOY_CF_equation` independently applies the paper’s bounded fraction, `max(0, min(1, 1 - 2 × scaled_coverage))`.

The numerical operation leaves the notebook’s ggplot2 and ggExtra display chunks unexecuted. A missing normalized value can make the original cohort `quantile` call fail. Inspect the corresponding interval and matching data before deciding which cohort supports the analysis.

## Diagnostics and verification

Exit 3 identifies an unavailable R interpreter, dplyr library or authenticated source. Run the installer or correct the configured paths. Exit 2 covers invalid inputs and upstream analysis failures. `original.log` retains source diagnostics and `WARNINGS.md` gives the recovery action. The SHA-256 of the actual script or notebook is checked before execution.

The measured control uses the public NIST HG002 HiFi alignment and the first complete published xGen subclass, containing one Y exon and 100 autosomal controls. Original mosdepth 0.3.3 produces a normalized score of 0.490196078431373 after the released R normalization. A separate cohort oracle uses knitr to extract the notebook’s R script, then evaluates its six model assignments independently. [HG002 source and recipe](../mosdepth/STUDIES.md) · [R oracle](../../../tools/literature/moscovery/runtime_reference.R) · [Qualification driver](../../../tools/literature/moscovery/runtime_qualify.py)

On the final packaged application, all eight normalization comparisons matched the raw original output byte-for-byte. Five cohort runs matched the separately parsed source assignments, and six invalid or unavailable-input cases produced the expected diagnostics. The nine-row boundary panel produced four differences between the notebook’s final cell-fraction value and the paper equation. Both source-download and offline installs reproduced the measured score, including an isolated rebuild of all 15 dependencies. [Scientific results](ORIGINAL-QUALIFICATION.json) · [Fresh-install results](ORIGINAL-INSTALLER.json)
