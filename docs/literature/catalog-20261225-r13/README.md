# Omics and GWAS catalog, 25 December 2026, revision 13

Search **4,405 reported uses** across **250 papers**, **3,980 distinct paper–tool pairs** and **1,064 tool labels**. The publication window runs from 25 December 2023 through 25 December 2026. The [papers](papers.tsv) include 102 in Nature Genetics, 85 in the American Journal of Human Genetics and 63 in Nature.

**Check `skipped.tsv` and `WARNINGS.md` before starting an analysis.** Twenty labels affect 64 observations across 52 papers. Nine lack an implementation, eight require review and three Cell Ranger labels are excluded. Skip any affected analysis when a required license, input, runtime or approved installation is unavailable. Follow the action for each tool. Searching exports [reported uses](tool-uses.tsv) and [implementation status](implementation-status.tsv) without running any model.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog
java -jar omicsmatic.jar omics-catalog search --paper P128 --id review-mass --out ordered
java -jar omicsmatic.jar omics-catalog search --paper P128 --id gamm4 --release 0.2-6 --out trajectories
java -jar omicsmatic.jar omics-catalog search --paper P128 --id ggeffects --out predictions
java -jar omicsmatic.jar omics-catalog search --snapshot 20261225-r12 --out previous
```

## Three additional uses in P128

The [study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13553296/#Sec34) distinguish ordinal neuropathological outcomes from longitudinal cognitive scores. Read the [model guide](../ordered-trajectories.md) and the [source records](tool-uses.tsv#L4404-L4406) before choosing a model. Replaying the original cohort analysis requires access to the original participants’ data and model specifications.

| Tool | Reported use | OmicsMatic operation |
|---|---|---|
| MASS 7.3-60 | Paragraph 56 describes ordinal logistic regression with `polr` for outcomes including neuropathological staging. | Use `study-regression polr` with explicit outcome ordering. Review the proportional odds assumption. The four nominal AT classes have a [separate VGAM model](../study-regression.md). |
| gamm4 0.2-6 | Paragraph 57 describes cognitive change over ages 60–80 among people with at least two assessments. The model includes a smooth function of median-centered age by polygenic risk score (PRS) group and individual random intercepts and slopes. | Use `study-regression trajectory` with the required R packages and verify the model specification below. |
| ggeffects 2.0.0 | Paragraph 57 reports marginal predictions and 95% confidence intervals. The public example calls `ggpredict` on the GAM component at half-year intervals. | Check the prediction grid and covariate values in `study-regression trajectory`. |

**The paper and the released example differ.** The paper specifies five basis functions (`k=5`) and adjusts for ancestry. The [released example](https://zenodo.org/records/20818015/files/README.md) uses `k=4` and omits ancestry. Lines 453–475 show the covariates, PRS quantiles, spline and prediction grid. Choose the intended specification explicitly and keep the results separate. If R or the required packages are unavailable, skip the trajectory analysis.

The [three secondary citations](version-evidence.tsv#L166-L168) corroborate versions given directly in the paper. Lines 47–49 of the README list MASS, gamm4 and the spelling `ggeffect`. Line 434 loads `ggeffects`, consistent with the name in the article. The released example supplies model details for the trajectories. Its dependency list alone does not establish a `polr` call.

## Verify the edition

The [review](review.json) pins the [previous edition](../catalog-20261225-r12/README.md), [P128.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553296.1/PMC13553296.1.xml) and [README.md](https://zenodo.org/records/20818015/files/README.md). Save both sources under those filenames in one directory. Run from the project root.

```sh
python -B tools/literature/roll_catalog.py --edition 20261225-r13 --sources SOURCES
```

The verifier checks both file hashes, the numbered paragraphs, the example formula, package names, versions and observation links. It reads the example without executing it. Omitting `--sources` checks the catalog tables only.
