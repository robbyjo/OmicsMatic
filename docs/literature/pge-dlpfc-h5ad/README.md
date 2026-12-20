# Select variable genes in the P021 prefrontal cortex workflow

The [study script](https://github.com/DiseaseNeuroGenomics/DLPFC_Lifespan_Atlas/blob/cf7eb72b1391ce8ad53cc0da62203d14df56d629/visualizations/calculate_UMAP.py#L47-L80) keeps every observation, filters gene annotations and selects highly variable genes by source. Its [Nature paper](https://www.nature.com/articles/s41586-026-10271-7) describes access to the original data. The workflow below independently implements these two operations. It requires an input you are authorized to use.

## Run the selection

Supply a new directory and a Python interpreter with AnnData, h5py, NumPy, SciPy and pandas. The packaged command does the statistical analysis in Java. Scanpy is only needed to run the independent comparison.

```sh
java -jar omicsmatic.jar pge-dlpfc --input atlas.h5ad --python /path/to/python --out selected
```

**Check the input scale first.** Supply finite nonnegative log expression in CSR `X`. The command uses the supplied values directly. Counts in `raw.X` are retained when present. They do not enter the fit. Use a separate output directory for every attempt.

* Use unique observation and variable IDs and a nonmissing string or categorical `obs.Source` for every row. A batch needs enough observations and expressed genes for a dispersion fit. Check the per-batch warnings.
* Supply `var.gene_type` and `var.gene_chrom`. The filter keeps `protein_coding` genes outside the literal labels `MT`, `X` and `Y`. Labels such as `chrX` are not translated. Check chromosome naming and annotation completeness before running. Conflicting `protein_coding` flags stop selection.
* If supplied, CSR `raw.X` must have exactly the same variable names and order as `X`. The command checks this before applying the mask. For ordinary slicing that **preserves every raw feature**, use `anndata subset-original --p021-autosomal` instead.
* The AnnData worker streams up to 500,000 observations per block. Use a smaller value such as `--chunk-size 1024` for large or dense sections. All annotations must fit in memory. Set `--expected-version 0.9.2` to require the tested AnnData version. The worker timeout defaults to 3,600 seconds and can be changed with `--timeout`.

## Interpret the output

- `subset.h5ad` contains the filtered feature axis, with all observations. The same positional mask is applied to aligned raw features. The command retains the input storage precision where possible. The [public helper](https://github.com/hoondy/SCTools/blob/7ef5f12c21fd2c74ee2807fa38eec3c6d111bcda/pge.py#L960-L1089) initializes float32 output. The comparison uses float32 for both matrices.
- `genes.tsv` records means, dispersions, normalized dispersions, batch counts, intersection and selection flags in feature order. The [reported settings](https://github.com/hoondy/SCTools/blob/7ef5f12c21fd2c74ee2807fa38eec3c6d111bcda/pge.py#L246-L280) use the Scanpy `cell_ranger` dispersion method. This statistical method requires no 10x executable. With a target of 6,000, the mean bounds 0.0125 and 3 and minimum dispersion 0.5 do not impose a second filter.
- `AGING_hvg6k.txt` lists the selected IDs in input order. The 1.9.3 profile ranks genes by the number of batches selecting them, then normalized dispersion, with the profile's original tie rule. Java streams the filtered CSR twice and checks that both passes agree. It holds statistics for at most four million batch–gene combinations. Other limits include ten million observations, one million genes and ten thousand batches. Do not split the fit into independent gene panels to bypass those limits.
- **Read `WARNINGS.md` and `analysis-status.json` before using a result.** Exit 0 retains a profile warning because the study did not identify the exact PGE and Scanpy revisions for this step. **SKIP3** means restore the missing input, interpreter or dependencies. **FAIL2** means inspect the named problem, including raw alignment, duplicate IDs, invalid CSR values or undefined dispersions. Failed and skipped jobs withhold the filtered file and gene tables.

## Repeat the independent comparison

Use [compare.py](../../../tools/literature/pge-dlpfc-h5ad/compare.py) from the repository root. The script pins the three source URLs, byte counts and SHA-256 digests. Put the two [spatialLIBD](https://github.com/LieberInstitute/spatialLIBD) sections [151673](https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/151673_filtered_feature_bc_matrix.h5) and [151674](https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/151674_filtered_feature_bc_matrix.h5) and the [GENCODE v32 gene annotation](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.annotation.gtf.gz) in `control` under their original names.

The tested stack used Python 3.11.9, AnnData 0.9.2, h5py 3.11.0, pandas 1.5.3, NumPy 1.23.5, SciPy 1.10.1, Scanpy 1.9.3, numba 0.57.1 and statsmodels 0.13.5. Run the following with that Python environment active.

```sh
python tools/literature/pge-dlpfc-h5ad/compare.py prepare control
java -jar omicsmatic.jar pge-dlpfc --input control/input.h5ad --python python --out tested
python tools/literature/pge-dlpfc-h5ad/compare.py verify control tested
```

The control uses the sections as two Source batches, saves counts in raw, scales each spot to 10,000 and applies log1p **before** the command. This is a validation design for public spatial spots. The protected P021 nuclei in Synapse syn62147251, original PGE execution, dispersion plot and subsequent UMAP remain unverified.

| Check | Observed result |
| --- | --- |
| Input | 7,312 spots and 33,538 variables, including 258 without a GENCODE match |
| Retained features | 18,898 in both matrices, with 30,493,100 retained raw counts |
| Comparison to in-memory slices | No differing expression or raw values across 16,831,610 nonzeros per matrix |
| Scanpy comparison | All 18,898 rows agreed on order, batch counts, flags and all three numerical columns |
| Gene list | All 6,000 IDs matched in order, SHA-256 with LF endings `64c2252f246926525ba20f227f3fa74ac54541cdcf949315663a408f18c0de13` |
| Sensitivity to inputs | Pooling expressed genes retained 5,344 of the 6,000 selected IDs. Running on counts retained 2,284. |
