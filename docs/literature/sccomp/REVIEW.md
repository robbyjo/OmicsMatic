# Posterior predictions and observed residuals

`sccomp predict` reconstructs fitted proportions from the expanded composition coefficients of a sccomp 2.0.0 posterior. It applies the same design-matrix multiplication and within-sample softmax as the original Stan generated-quantities program. Supply a model matrix that uses the original factor levels, transformations and contrasts. The upstream R package can construct the matrix from a formula and fit the model. [sccomp](https://bioconductor.org/packages/sccomp/) · [Method publication](https://doi.org/10.1073/pnas.2203828120)

```sh
java -jar omicsmatic.jar sccomp predict \
  --coefficients coefficients.tsv.gz --design design.tsv \
  --observed observed.tsv --draw-output true --out new-prediction
```

| Input | Tab-separated columns |
|---|---|
| `--coefficients` | `chain, draw, parameter, cell_group, beta`, or `cell_group, parameter, component, draw, value` with optional `chain`. The long layout selects `composition`. Supply the expanded fitted `beta` on the original design axis for every group and selected term. |
| `--design` | `sample` followed by one or more uniquely named numeric design columns. Include the actual intercept column when needed. Match column names literally to fitted parameter names. |
| `--observed` | Optional `sample, cell_group, count`. Include a row for every fitted sample and cell group. Use explicit zeros for measured zeroes. Nonnegative count or proportion input follows the same residual arithmetic. |

A draw is identified by its chain and draw ID. If the original export has empty or absent chain labels throughout, the program preserves an unlabelled draw namespace and issues a warning. Draw IDs must then identify the posterior states globally. Mixed blank and named chain IDs, conflicting keys, incomplete grids and missing observations produce a diagnostic. Excluded design terms produce a subdesign warning. For new samples, assign numeric values using the original training design. The caller supplies the expanded design if it includes an averaged intercept or transformed random-effect contributions. The standard `beta` export by itself represents the fixed effects. The numerical validations below cover full and reduced fixed-effect designs.

`predictions.tsv` gives the posterior mean and type-7 2.5%/97.5% quantiles per sample and cell group. `--draw-output true` also writes every fitted proportion to `prediction-draws.tsv`. A supplied observation table adds `residuals.tsv` with observed fraction minus posterior mean and the total observed sample exposure. A zero exposure gives `NaN` residuals and a warning. These quantities describe uncertainty in modelled proportions. Sampling future cell counts uses the original model's additional beta-binomial variation.

## Comparing fixed-effect predictions with sccomp 2.0.0

Use the fitted model’s expanded `beta` draws and composition model matrix. The source computes a softmax across cell groups for each sample and posterior draw. It then reports the mean and interval for each sample and group. Retain each draw through the inverse link. A softmax of mean coefficients gives a different quantity.

`sccomp_predict` takes a selected subset of fitted draws. Version 2.0.0 obtains its draw count from `get_output_samples`. For its CmdStanMCMC path this can return the per-chain iteration count. A comparison with the original summaries must use the identical selected draw IDs. The residual helper makes its own call to `sccomp_predict`. Fix the RNG seed for each original comparison and verify the selected coefficients. The release’s generated-quantities helper can return blank chain labels. Original draw IDs must be globally unique in that case. [Bioconductor sccomp sources](https://bioconductor.org/packages/3.21/bioc/html/sccomp.html)

The software comparison uses the open Tabula Muris FACS spleen measurements. The count/outlier and continuous-proportion fits were each evaluated under their full sex design and an intercept-only design. Native Java reproduced all 36,000 Stan probabilities within the source CSV precision, all 216 reported mean or interval endpoints, and the original residuals and exposures under the two full designs. [Mouse numerical comparison](REVIEW-MOUSE.json) · [Source fit and data](ORIGINAL-MOUSE.json) [Tabula Muris dataset and code](https://github.com/czbiohub/tabula-muris)
