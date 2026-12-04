# Cell composition with crumblr

Use `crumblr` to transform sample-by-population nucleus counts, estimate the precision of each observation, and fit a covariate-adjusted model for each population. Choose the version used in the study. The human lifespan atlas specifies 0.99.6. The cross-disorder study describes its model and leaves the software version unspecified. [Lifespan atlas](https://doi.org/10.1038/s41586-026-10271-7) · [Cross-disorder study](https://doi.org/10.1038/s41586-025-09573-z)

## Run

Provide a TSV or CSV with `sample` in the first column, one column per population and nonnegative integer counts. Use the same populations and cohort as the study. Each output matrix has populations in rows and sample IDs in columns. The native Java transform works without R.

```sh
java -jar omicsmatic.jar crumblr --method transform --version 0.99.6 \
  --counts counts.tsv --out transformed
```

Both versions use a pseudocount of 0.5 and fixed dispersion of 1 by default. The 0.99.6 profile returns centered log ratios, inverse sampling variances and studentized values. The 1.4.5 profile rescales each population's weights by their fifth percentile and caps the resulting weights at five. Use `--quantile` and `--max-ratio` to change those modern multiclass defaults. The modern `--transform clr_2class` compares each population against the pooled remaining counts. Use `--pseudocount` and positive `--tau` for fixed parameter analyses supported by the selected profile. [Historical implementation](https://github.com/DiseaseNeuroGenomics/crumblr/tree/7aea7ac1d8e0f280e10d64f59e4faf1fb755c5eb) · [Modern implementation](https://github.com/DiseaseNeuroGenomics/crumblr/tree/e2af7a6728fe96dc403c7a5f7554a75bf1f8ef00)

The model command accepts a metadata table keyed by `sample`, an R formula and a coefficient name. The lifespan example uses the coefficient spelling produced by R. To reproduce the authors' age-trend code, use `--formula '~Sex + Source + scale(PMI)' --coefficient Sexmale --age-column Age` when the input contains those labels. This also exports the linear and log-age BIC, the log-age slope and its raw and BH-adjusted p-values. For a categorical disease contrast, set the baseline explicitly with `--reference diagnosis=CTRL`. [Authors' analysis](https://github.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/blob/cf7eb72b1391ce8ad53cc0da62203d14df56d629/nuclei_composition/nc_lifespan_trends.R)

```sh
java -jar omicsmatic.jar crumblr --method model --version 0.99.6 \
  --counts counts.tsv --samples donors.tsv --formula '~log2(Age+1) + Sex + scale(PMI) + Source' \
  --coefficient 'log2(Age + 1)' --out age-model
```

Model fits use the original variancePartition and limma R runtimes. Use variancePartition 1.33.11 with 0.99.6 and 1.36.3 with 1.4.5. Set `R_LIBS_USER` to the matching library paths or supply `--r-library DIRECTORY` and optionally `--rscript EXECUTABLE`. The qualification runner records the library layout used on the project host. Results include the native matrices, residuals, moderated effect table, the fitted R object and the R session. [Qualification runner](../tools/literature/crumblr/qualify.sh)

## Warnings and required actions

- **Exit 3 means the model was skipped.** Install or select the matching runtime and retry into a new output directory. The native transform is available independently.
- **Exit 2 means the analysis failed.** Review the terminal message, `WARNINGS.md` and model `R.log` when present. Correct the input, design or coefficient and retry. A failed fit publishes no partial results.
- Review any zero-count sample and any population with a missing test before interpretation. For missing model covariates, select and document the complete-case cohort before transforming counts. The modern weight distribution depends on which samples are included.
- The numerical checks cover transformed counts, fixed-effect models and age trends. The published internal-node hierarchy, MERFISH replication, mediation and subtype-level analyses need their own inputs and verification. Published effect differences are reported by cohort and contrast. [Qualification](literature/crumblr/QUALIFICATION.json)

## Replay the public human-study comparison

The public annotations matched all 284 lifespan donor IDs and 1,307,674 nuclei. The inclusion threshold retained 26 cell subclasses. The log-age model had a lower BIC than the linear-age model in 21 of them. The whole-lifespan effect estimates correlated at 0.922 with the paper's Supplementary Table 3A. Seventeen subclasses met 5% FDR in the recalculation, all among the paper's 24. In the second study, the ten case/control fits matched the published direction for 229 of 270 subclass effects. Keep the publication and upstream comparisons distinct when interpreting these runs. [Per-contrast results](literature/crumblr/QUALIFICATION.json)

Recover the listed GCS generations and verify the SHA-256 values before use. Extract `public-counts.tar.gz` and run `python3 prepare_studies.py study` with the two supplementary archives in the working directory. The script checks donor IDs, bank and sex, counts all nuclei before filtering and applies the 500-nucleus threshold for the lifespan paper. To regenerate the aggregate from CELLxGENE, use `python3 atlas_counts.py collection.json aggregate` with h5py and NumPy. It reads annotation ranges from the three versioned H5AD assets. [Reference checksums and restore commands](literature/crumblr/REFERENCE-GCS.json) · [CELLxGENE collection](https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f)

Place the JAR, `qualify.sh` and `qualify.R` beside the `study` directory. Run `bash qualify.sh 0.99.6 lifespan fit run-all` and `bash qualify.sh 0.99.6 lifespan trend run-trends`. Repeat the fit for `lifespan-development`, `lifespan-young`, `lifespan-middle` and `lifespan-late`. Use `bash qualify.sh 1.4.5 disorder fit run-disorder` for the multilevel diagnostic factor. For the secondary case/control analysis, run `Rscript --vanilla disorder_contrasts.R OUTPUT_DIRECTORY` in the modern environment. Each study comparison matches populations by name and retains both the computed and published values.
