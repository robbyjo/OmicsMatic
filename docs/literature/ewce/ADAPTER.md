# Original EWCE bootstrap enrichment

`ewce run` runs `EWCE::bootstrap_enrichment_test` from EWCE 1.16.0 against a cell-type expression reference and a gene list. It produces a result for each cell type at one annotation level. The packaged adapter verifies the installed R package version and passes the inputs to the original function. [EWCE 1.16.0 source](https://bioconductor.posit.co/packages/3.21/bioc/src/contrib/EWCE_1.16.0.tar.gz) · [Reference archive and restore instructions](../magma-celltyping/ORIGINAL-REFERENCES.json)

```sh
java -jar omicsmatic-0.4.1.jar ewce run \
  --ctd reference.rds --hits input-genes.txt --background background-genes.txt \
  --genes-species human --ctd-species human --level 1 \
  --reps 10000 --seed 1234 --cores 1 --out enrichment
```

Supply a readable RDS of the original EWCE CellTypeDataset, including its annotation levels. The gene files contain one symbol per nonempty line, without a header. An explicit background should include the hit genes that can be selected in the analysis. Omit `--background` to let the original package construct its background. For the mouse cortex vignette with a human gene list, use `--genes-species human --ctd-species mouse`. Use one core and a fixed seed when comparing bootstrap draws across runs.

| Option | Behavior |
|---|---|
| `--level`, `--reps`, `--seed`, `--cores` | Defaults to level 1, 100 replicates, an unset R seed and one core. For an empirical tail of order 0.0001, 100 draws are insufficient. |
| `--genes-species`, `--ctd-species`, `--ctd-origin-species`, `--output-species` | The default gene, CTD and output species are human. The original CTD species defaults to the supplied CTD species. Give the original species explicitly when the reference has already been mapped. |
| `--method` | Selects `homologene` (default), `babelgene` or `gprofiler` for upstream gene mapping. External annotation services may require connectivity. |
| `--gene-size-control true` | Runs the upstream length/GC-matched bootstrap with a human gene list and the EWCE transcript length/GC annotation. |
| `--controlled-celltype NAME` | Runs a bootstrap conditional on one cell type at the selected reference level. Specify its exact name. Requesting both controls emits a warning because EWCE's sampling code prioritizes the length/GC network. |
| `--mtc-method` | Defaults to `BH`. Accepts the R adjustment methods `BH`, `BY`, `holm`, `hochberg`, `hommel`, `bonferroni`, `fdr` and `none`. `null` omits the adjusted column. |
| `--standardise-ctd`, `--standardise-hits`, `--sort-results`, `--store-gene-data` | Boolean options default to true, false, true and true respectively. Consider disabling stored gene-level information for large bootstrap runs. |
| `--rscript`, `--r-library`, `--local-hub`, `--timeout-seconds` | Select Rscript and the user R library carrying version 1.16.0 with its dependencies. An existing ExperimentHub cache can be selected through `EXPERIMENT_HUB_CACHE` and `--local-hub true`. The timeout defaults to 86,400 seconds. |

`results.tsv` contains the original cell labels, annotation level, empirical P, fold change, standardized difference and the requested adjustment. For each cell type, the original P value is the fraction of bootstrap sums greater than or equal to the observed specificity sum. Fold change divides the observed sum by the bootstrap mean. The standardized difference uses the sample standard deviation across draws. A zero P value means that none of the draws reached the observed sum. Report how many draws produced that zero. P035 used 100,000 draws and applied FDR within dataset and brain region. The default single-run BH adjustment covers the cells included in that run. To adjust across gene lists, pass raw cell-type P values and their study grouping to `ewce adjust-study --input study.tsv --out adjusted`. It applies BH across cell types and factors in each stage/dataset/region family. Its `adjusted.tsv` can be supplied to `magma-celltyping combine-results`. [Native commands and input formats](NATIVE.md) · [P035 methods](https://doi.org/10.1038/s41586-025-09820-3)

`original/ewce.rds` retains the unmodified R object, including the hit sums and full bootstrap matrix. `runtime-versions.txt` and `runtime.log` record the original environment and messages. The manifest records the command, input hashes, and analysis status. Read `WARNINGS.md` for gene losses, empirical zeros, source warnings or non-finite values.

| Exit | What to do |
|---|---|
| 0 | Read the result table and any warnings. Review the effective hit count and null distribution before interpreting a cell type with an undefined estimate. |
| 3 · skipped | Restore the named file, use a matching EWCE release, or restore the named external annotation and point the command at its cache. Use one core for Windows execution. Start again with a new output directory. |
| 2 · failed | Inspect the stated error and `runtime.log`, if generated. Correct malformed lists, insufficient eligible genes, invalid levels, controls or other original R errors. A partial R object, when available, lives under `diagnostic-original/`. A failed run publishes no enrichment table. |
