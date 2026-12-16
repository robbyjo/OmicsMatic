# Verifying SelectSim

Use the [user guide](../../selectsim.md) for analysis options. The [comparison record](comparison.json) records checksums and results for both tested builds. [Matched comparison rules](matched.md) describe differences between the article and notebook.

## Install and run

Use an isolated R library with the provider dependencies declared in the corresponding DESCRIPTION. Keep the versions in separate libraries. The historical archive identifies itself as 0.0.1.3. Its repository tag is version_0.1.3. The direct reference and adapter must resolve the same library. We used R 4.6.2 on Linux for that source build and R 4.6.1 on Windows for 0.1.6.

* [Historical source and dependencies](https://github.com/CSOgroup/SelectSim/blob/2e4dd3b15ca265c2b17ea8a0ddb5e99fdc5dc0ca/DESCRIPTION). Install the listed imports and linking dependencies, including RcppArmadillo, Rfast and tictoc. With an R C++ toolchain available, use `remotes::install_github("CSOgroup/SelectSim@2e4dd3b15ca265c2b17ea8a0ddb5e99fdc5dc0ca", upgrade="never")`.
* [SelectSim 0.1.6](https://github.com/CSOgroup/SelectSim/tree/v0.1.6). Install the corresponding CRAN release and check `packageVersion("SelectSim")` before running.

From this directory use Python 3.11 or newer with assertions enabled. Set JAVA, JAR and RSCRIPT to absolute paths and VERSION to the chosen release number. Use private, fresh work directories. Scripts rely on the Python standard library. Keep the outputs and the public-input tests separate from individual research analyses.

```sh
python verify.py --java "$JAVA" --jar "$JAR" --rscript "$RSCRIPT" --version "$VERSION" \
  --work "$PWD/test" --receipt "$PWD/test.json"
python table7.py --java "$JAVA" --jar "$JAR" --work "$PWD/published" --receipt "$PWD/published.json"
python thyroid.py --java "$JAVA" --jar "$JAR" --rscript "$RSCRIPT" --version "$VERSION" \
  --work "$PWD/thyroid" --receipt "$PWD/thyroid.json"
```

The last two scripts verify the SHA-256 of each public download before use. For offline checks pass `--xlsx` with the original Supplementary Tables workbook or `--tar` with supplementary_data_2.tar, respectively. Do not deserialize untrusted R objects.

## Controlled comparisons

[reference.R](reference.R) simulates 280 samples in two subtypes. A pair has identical profiles, another has disjoint alterations, and one gene has no alterations. The input burden file is reversed to detect positional joins. Each package was compared to its own direct fit across 465 pairs and 7,905 numerical fields. The 100 simulations retained 89 null matrices in the historical fit and 85 in the newer fit. Separate results are essential. The small simulation settings here are for tests.

[verify.py](verify.py) also checks all four panel and tumor combinations, 40 matched runs, sample counts, three dependency and error exits, and a repeated-results control. [matched-reference.R](matched-reference.R) calculates matched effect differences and both classification rules from the returned pair tables. The three-cohort counting control deliberately reuses the same synthetic results. It tests software logic only.

## Published data checks

[table7.py](table7.py) compares both parts of [Supplementary Table 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447111.1/41588_2026_2661_MOESM4_ESM.xlsx). It uses the authors’ mapped classes, keeps individual TCGA source strata distinct and counts each cohort once. Part 1 contains only significant rows. It cannot test the exclusion of panel-specific hits after a nonsignificant combined-panel result. That rule has separate Java tests.

All 4,839 detailed rows gave 747 of the 892 entries in part 2 and no additional entries. These include all 329 pan-cancer entries and 418 tumor-class entries. The other 145 have no corresponding detailed row. They comprise 106 endometrial, 15 melanoma, 15 pancreatic, three ovarian, three prostate and three thyroid entries. Treat this gap as unavailable evidence.

[thyroid.py](thyroid.py) and [thyroid.R](thyroid.R) independently fit the [authors’ public input matrices](https://doi.org/10.5281/zenodo.13752870) for the three thyroid runs absent from the detailed table. The direct calls use the released R objects. Only the adapter input files substitute sequential sample identifiers. We checked the published THPA mapping in Supplementary Table 6. We used the MSK and DFCI combined primary panels and TCGA THPA, with 1,000 simulations, seed 42 and one worker. No new alteration calls or annotations enter these fits.

The comparison covers 333 MSK samples, 323 DFCI samples and 480 TCGA samples. The three matrices produced 3,160, 3,240 and 1,326 tested pairs respectively. The adapter checks every field against the corresponding direct result with an absolute numerical tolerance of 1e-9. R startup locale and package build warnings were retained during testing. Use the version-specific counts of retained simulations in the comparison record.

Both provider versions recovered the three thyroid entries from Supplementary Table 7 part 2. BRAF paired with HRAS, KRAS and NRAS in the mutual-exclusivity direction. This is a separate, input-based check of three of the 145 previously unassessable entries. The other 142 entries were not checked by refitting.

The study also ran individual panels. The thyroid exercise checks three prepared matrices only. It does not repeat the paper’s entire panel selection, all other tumor classes or every matched cohort analysis.
