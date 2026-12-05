# isoTWAS transcript associations

`isotwas burden` tests a supplied transcript-expression model against GWAS summary statistics using a labeled LD matrix. `isotwas stagewise` screens genes and confirms individual transcripts using their association statistics. Both commands run in Java 21. The burden command also includes the original isoTWAS 1.0.0 R function. [Original software release](https://doi.org/10.5281/zenodo.8322994) · [Paper](https://doi.org/10.1038/s41588-023-01560-2) · [Study scripts](https://doi.org/10.5281/zenodo.8323002)

```sh
java -jar omicsmatic.jar isotwas burden --model weights.tsv.gz --ld ld.tsv.gz --gwas gwas.tsv.gz --gene ENSG00000070831 --out cdc42-burden --alpha 0.001 --seed 1
java -jar omicsmatic.jar isotwas stagewise --input adult-schizophrenia.tsv.gz --workflow p108-fdr --out adult-schizophrenia-stagewise
```

## Burden inputs

Use UTF-8 tab-separated tables, plain or gzip-compressed. Supply the weights and LD for one gene. Include any number of transcripts in the model. Each invocation seeds its permutation generator once and processes those transcripts in order of first appearance.

| Input | Required fields | Interpretation |
|---|---|---|
| Model | `Feature`, `SNP`, `Weight`, `R2`, `ALT`, `REF` | One row per transcript and SNP. The first R² for that transcript controls inclusion. The default requires R² strictly greater than 0.01. |
| GWAS | `SNP`, `A1`, `A2`, and either `Z` or `Beta` plus `SE` | Supply effects relative to the declared first GWAS allele. The command uses `Z` when present and otherwise calculates `Beta/SE`. |
| LD | First header cell `SNP` or empty, then SNP labels | Supply a square numeric matrix. Rows start with SNP labels. Rows and columns may appear in different orders. Every matched SNP needs both a row and a column. |

With `--use-pos true`, supply `Chromosome` and `Position` in both model and GWAS files. Label LD rows and columns with the same `Chromosome:Position` string. Chromosome prefixes and coordinate spellings must match across files.

## Effect direction and empirical P values

The release compares only the first GWAS and model alleles for the sign. It keeps Z when they match and reverses it otherwise. The other alleles help identify inconsistent pairs in `WARNINGS.md`. Check the build, strand and allele definition whenever that warning appears. The default model allele columns are `ALT`, `REF`. Set `--model-a1 REF --model-a2 ALT` only when the source data support that convention. GWAS allele-column names can be supplied through `--gwas-a1` and `--gwas-a2`. [Original burden function](https://github.com/bhattacharya-a-bt/isotwas/blob/f9563cd9018129f1e1c5548570968d1d18066977/R/burdenTest.R)

**P108 has two published allele conventions.** For the ten released adult-cortex transcripts, default ALT-first settings reproduce the signed Z values in the authors’ schizophrenia vignette. REF-first settings reproduce all ten signed Z values in adult Supplementary Data 11. The nominal P values and top SNPs agree in both orientations. The archived analysis script creates a REF-first pair of columns and calls the burden function without selecting those columns explicitly. Record the chosen orientation when interpreting the direction of association. [Released vignette](https://github.com/bhattacharya-a-bt/isotwas/blob/f9563cd9018129f1e1c5548570968d1d18066977/vignettes/stageassoc.Rmd) · [Adult association script](https://github.com/bhattacharya-a-bt/isotwas_manu_scripts/blob/c0e9da9da1ac5a26ccccfd5839245c8ab05e2e8c/Real%20Data/Association%20Testing/runAdultNominalAssociations.R) · [Original comparison](ORIGINAL-COMPARISON.json)

The observed statistic is the weighted sum of signed SNP Z scores divided by the square root of the LD variance. The empirical test permutes the weights when nominal P is at or below `--alpha` and counts permutations whose absolute statistic strictly exceeds the observed reference. With B draws and k exceedances it reports (k + 1)/(B + 1). Its defaults are `--alpha 2.5e-6` and `--nperms 1000`. P108 used 0.001 for this trigger. A value of one in `permute.P` can represent a transcript above the trigger. The default OmicsMatic seed is 1. A seed alone cannot reconstruct an unknown RNG state in the middle of a historical analysis.

## Results and warnings

`results.tsv` lists the gene, transcript, signed burden Z, nominal P, permutation P, top SNP and top-SNP P. `status.tsv` covers every supplied transcript, including those below the R² threshold or without matching SNPs. `manifest.yaml` records inputs, digests, effective allele and permutation settings and the chosen engine.

| Command outcome | Action |
|---|---|
| Exit 0 with skipped transcripts | Read `status.tsv` and `WARNINGS.md`. Check model R² and SNP identifiers against the GWAS. If no transcripts qualify, the results table contains only its header. |
| Exit 3, analysis skipped | Supply readable inputs. If the original engine was requested or automatically selected for duplicate matched keys, install R with the `boot` package and point `--rscript` to its executable. Rerun into a new directory. |
| Exit 2, analysis failed | Read the diagnostic and, for R, `original.log`. Check the table headers, LD labels, numeric values and allele fields. A forced native run with repeated matched SNPs requires `--engine auto` or `--engine original`. Rerun into a new directory. |

Set `--engine original` for an explicit comparison with the unchanged R source. Duplicate matched keys select that engine automatically because R's many-to-many join determines the ordering passed to permutations. For borderline permutations in which floating-point ties affect the strict comparison, use the original engine with the intended R and BLAS environment. [Stage-wise inputs and correction](STAGEWISE.md) · [Paper-specific use and available data](STUDY-ROLES.md)
