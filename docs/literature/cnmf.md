# cNMF gene programs and the R046 intestinal atlas

[Oliver et al., Nature, Methods, cNMF analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) compared expression programs within diseased small intestine and across intestinal regions in health and disease. `cnmf fit` uses [cNMF 1.3.4](https://pypi.org/project/cnmf/1.3.4/) to fit selected cells. `cnmf report` reads existing results in Java. It needs no Python.

## Warnings and required actions

- **SKIP3 (exit 3)** means a required file, interpreter or provider is unavailable. Restore the file or install the pinned dependencies in a permitted environment. If installation is unavailable, skip fitting. Existing results can still be reviewed.
- **FAIL2 (exit 2)** means invalid data, settings or a failed calculation. Inspect stderr and `WARNINGS.md`, check the data and retry with a fresh output path. Inspect `analysis-status.json` before consuming results.
- **Successful runs can have warnings.** Check `provider.log` for convergence or numerical warnings. Inspect stability, error, retained spectra and gene exclusions. Compare programs by their genes across runs. A factor number is local to a fit.
- The released scores contain genes with every score blank. The PanGI reader lists these genes in `unscored.tsv` and leaves them out of ranking. Partly missing scores, duplicate identifiers, negative usages and zero total usage fail.

## Fit selected cells

Use a dedicated Python 3.11 environment. The tested pins are in [requirements.txt](cnmf/requirements.txt). Run the following inside that environment. Adapt the executable paths to your installation.

```sh
python -m pip install -r docs/literature/cnmf/requirements.txt
java -jar omicsmatic-0.4.1.jar cnmf fit --counts counts.tsv --k 44 --grid 5:80:1 --python python --out disease-fit
```

The tab-separated input has a first column named `cell`, then one column per gene. Use unique cell and gene IDs and nonnegative integer raw counts with no all-zero cell or gene. The bridge uses temporary ordinal IDs to preserve numeric strings and restores original labels. Counts are stored as floating-point values for Scanpy's in-place scaling. Even with sparse factorization, the provider materializes dense matrices for refitting and gene scoring. Budget RAM and disk for the selected matrix, all replicates and the distance matrix. The adapter runs one worker. Use `--timeout` in seconds to change the 86,400-second default.

The defaults are 2,000 highly variable genes (`--genes`), 100 independent fits (`--replicates`), seed 14 (`--seed`) and density threshold 0.3 (`--density`). The engine uses mean distances to the nearest floor(0.3 × replicates) spectra, excluding self. It retains distances strictly below the threshold. Inspect the observed exclusions in `density.tsv`. The reported 6% for the diseased sample is an observation. No fixed fraction is dropped.

The optional inclusive grid `FIRST:LAST:STEP` must contain the selected K. Without a grid, only that K is fitted. Changing the grid changes replicate seeds. The grid produces prefilter stability and prediction error for inspection. The selected K is explicit.

| Study subset | Script and grid | Selected K |
| --- | --- | ---: |
| Diseased small intestine | [First script](https://github.com/Teichlab/PanGIAtlas/blob/4e51a2164c0c3fc645c0f303e28d05835e468b49/scripts/shscript/runcNMF_1.sh), `5:80:1` | 44 |
| Healthy and diseased small and large intestine | [Second script](https://github.com/Teichlab/PanGIAtlas/blob/4e51a2164c0c3fc645c0f303e28d05835e468b49/scripts/shscript/runcNMF_2.sh), `10:80:2` | 64 |

Select the study populations and apply any sampling before fitting. The combined analysis capped cells at 200 per donor and cell type. Its released script mentions a fork for sparse zero-count indexing. The bridge checks the original PyPI module SHA-256, uses the unmodified 1.3.4 wheel and requires adequate counts among the selected genes. On platforms with 32-bit C long, NumPy cannot draw the provider's replicate seeds with its default integer width. The bridge temporarily requests int64 for that specific draw in its child process, restores the sampler before factorization, and records a warning.

`grid.tsv`, `consensus.tsv`, `density.tsv` and `selected-genes.tsv` document fitting. The bridge writes normalized cell-by-program `usage.tsv`, gene-by-program regression coefficients in `spectra.tsv`, gene weights in `tpm.tsv` and versions in `provider.tsv`. These coefficients can be negative. Use `--top` to change the default 100 genes per program.

## Review existing results

```sh
java -jar omicsmatic-0.4.1.jar cnmf report --spectra disease-fit/spectra.tsv --usage disease-fit/usage.tsv --out report
java -jar omicsmatic-0.4.1.jar cnmf report --layout pangi --spectra cNMF_k44_spectra.csv --usage cNMF_k44_usage.csv --out atlas-report
```

The default TSV format starts with `gene` or `cell`, followed by consecutive headers from 1 to K. The PanGI CSV format has an unnamed gene column and numbered score columns. Usage starts with `index` and `level_3_annot`, followed by `cNMF_1` through `cNMF_K`. Supply tables from the same fit. Both commands rank signed scores in descending order with input order for ties (`top-genes.tsv`). They normalize each usage row to unit sum before averaging, giving each cell equal weight. `mean-usage.tsv` summarizes all cells for TSV or each annotation for PanGI. These descriptive means do not account for donor dependence.

## Reproduce the checks

Save the two ZIP files from the [pinned author results directory](https://github.com/Teichlab/PanGIAtlas/tree/4e51a2164c0c3fc645c0f303e28d05835e468b49/notebooks/5_disease_analysis/8_cNMF_analysis/results) in the same local directory. The [verifier](cnmf/verify.py) checks SHA-256 before reading the files. Use a fresh temporary work path and retain the aggregate receipt. The temporary work directory includes cell-level tables.

```sh
python -I -B docs/literature/cnmf/verify.py --java /path/to/java --jar /path/to/omicsmatic-0.4.1.jar --work fresh-dir --archives /path/to/archives --receipt comparison.json
```

The fit test compares all six numeric outputs on a seeded 93-cell, 48-gene matrix against direct cNMF calls with independently drawn replicate seeds. The following checks use the released results, without repeating factorization on the original cells.

| Author release | Cells | Programs | Genes without scores out of 18,485 | Matched top-100 positions | Mean usages checked against pandas |
| --- | ---: | ---: | ---: | ---: | ---: |
| diseaseSI_k44.zip | 99,465 | 44 | 383 | 4,400 | 3,256 |
| healthyANDdisease_SI_LI_k64.zip | 313,879 | 64 | 44 | 6,400 | 5,760 |
