# Predict MRI features with BrainXcan weights

[Study R024](https://pmc.ncbi.nlm.nih.gov/articles/PMC13087401/) imputed brain features using downloaded prediction models. Use `brainxcan score` for individual predictions. The independent `calibrate` command starts from existing association Z scores. Neither operation fits new MRI models or runs a summary-statistic association scan.

## Score individuals

```sh
java -Xmx2300m -jar omicsmatic-0.4.1.jar brainxcan score \
  --bgen panel.bgen --weights original.t1.parquet --out t1
```

Download the [published models](https://doi.org/10.5281/zenodo.4895174) and extract the elastic-net members listed in [reference.json](literature/brainxcan/reference.json). Use a separate output directory for `original.dmri.parquet`. Parquet input uses the bundled DuckDB driver. A tab-separated alternative has the same initial columns `snpid`, `a0`, `a1`, `chr`, followed by one numeric weight column per feature. Select columns with `--features` and a comma-separated list of exact names. Omit it for all features.

Supply one autosomal, biallelic, diploid Layout 2 BGEN file with embedded sample IDs or add `--sample panel.sample`. An Oxford sample file starts with `ID_1`, then a types row starting with `0`. Both ID lists, if present, must agree in order. Check genome build and chromosome coverage before interpreting results. Each run uses only the supplied file.

The match key is chromosome plus the BGEN **rsID** field. The separate variant identifier can differ. As in the [individual prediction code](https://github.com/liangyy/ukb_idp_genetic_arch/blob/f1802ebcbc0209b4f168078c2b69842fe155413c/methods/prediction/run_prs.py), the score sums signed weights times second-allele dosages. An allele swap reverses the weight sign without adding an intercept. Complementary matches are allowed. Strand-ambiguous, non-SNP and incompatible pairs are excluded. Missing dosage uses the observed mean for that SNP.

**Review coverage before use.** In `coverage.tsv`, compare matched and total nonzero weights for each feature. Low coverage can change the score substantially. A feature without any contributing weights has `NA` in `predictions.tsv`. Review directions, exclusions and imputation counts in `variants.tsv` and the warnings. The run fails if no feature has a usable weight, a matched key repeats or an aligned SNP has no observed dosages.

## Apply variance control to existing Z scores

```sh
java -jar omicsmatic-0.4.1.jar brainxcan calibrate \
  --input stats.tsv --phi idps-phi.txt --n 73173 --h2 0.7261 --out adjusted
```

These numbers are specific to the [published example](https://github.com/hakyimlab/brainxcan-docs/blob/c77bef72500815a93e8b388cb51b9481cd10ce37/external_resources/example_run/brainxcan_test.yaml). Use your own sample size, trait heritability fraction and model-specific factors. The statistics TSV needs `IDP` and `z_brainxcan`, the factor TSV needs `IDP` and `phi`. Use one row per IDP. The command divides Z by the square root of `1 + phi × N × h²` and reports a two-sided normal P value in `results.tsv`. Missing factors give `NA` with a warning. No shared identifiers is an error.

**SKIP3** indicates that a prerequisite is unavailable. Restore the file or leave the run skipped. **FAIL2** indicates an input or analysis error. Inspect the diagnostic, fix identifiers, allele alignment or file format and rerun into a new directory.

## Reproduce the comparisons

Put the two extracted model members and three documents listed in the manifest in one flat directory. Save the pinned raw `run_prs.py` separately. The [verifier](literature/brainxcan/verify.py) checks SHA-256 before importing it. Use Java on PATH and Python with NumPy, pandas and PyArrow. The comparison used Python 3.14, NumPy 2.5.5, pandas 2.3.3 and PyArrow 26.0.1.

```sh
python -B docs/literature/brainxcan/verify.py references run_prs.py build/cli/omicsmatic-0.4.1.jar
```

The verifier writes synthetic BGEN files for 20 people and 2,300 variants per modality, including strong markers, swaps, complements, exclusions and missing calls. It imports the original direction function and independently computes the chunked NumPy product from known dosages. Java accumulates in double precision. The [comparison](literature/brainxcan/comparison.json) covers 9,280 predictions across 159 T1 and 305 diffusion features with maximum absolute difference below 3.2 × 10⁻⁸. It also compares 327 published example rows for variance control. The original cohort reader, participant data and study associations were outside this test.
