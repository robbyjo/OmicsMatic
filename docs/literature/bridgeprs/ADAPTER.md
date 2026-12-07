# Run the original BridgePRS two-population workflow

`bridgeprs run` runs the original Bash and R workflow. The default version is 0.1, the Zenodo release cited in the article’s Code availability section. The November 13, 2023 revision is available with `--release 2023-11-13` for historical comparison. The driver performs PLINK clumping, estimates locus effects for each population, transfers the discovery-population prior, chooses parameters in the test samples and combines target scores with ridge regression. [Article](https://doi.org/10.1038/s41588-023-01583-9) · [Publication software v0.1](https://doi.org/10.5281/zenodo.8385983) · [November driver and examples](https://github.com/clivehoggart/BridgePRS/tree/e441bccdc5b831b9e32796933ade05acd3c55e99)

## Inputs

Write a UTF-8 TSV with the following header. Supply the discovery population first and the target population second. Paths may be absolute or relative to the manifest. The last field can be blank or `NA` for a population without validation phenotypes.

```text
population	sumstats	qc_snplist	bfile	ld_bfile	ld_ids	test_data	valid_data
EUR	data/sumstats/eur.chr	data/sumstats/qc_snplist3.txt	data/bfiles/chr	data/bfiles/chr	data/eur_ids.txt	data/eur_test.dat	NA
AFR	data/sumstats/afr.chr	data/sumstats/qc_snplist3.txt	data/bfiles/chr	data/bfiles/chr	data/afr_ids.txt	data/afr_test.dat	data/afr_valid.dat
```

The default file layout reads PLINK 1 BED/BIM/FAM triplets and summary files for chromosomes 1 through 22. Each chromosome number follows its prefix, before the extension. To use a genome-wide PLINK file, set `--ld-layout combined` or `--genotype-layout combined` as appropriate. With a genome-wide summary file, give its filename under `sumstats` and use `--summary-suffix combined`. For split summaries, set the suffix after the chromosome number, such as `.glm.linear.gz`. Test and validation phenotype files use the authors’ FID, IID and phenotype columns. LD IDs and QC SNPs follow the PLINK `--keep` and `--extract` conventions. [Original example command](https://github.com/clivehoggart/BridgePRS/blob/fc7eb56a30aaee2d45c4fc3f0a8e5ee45105576b/bridgeExampleRun.sh)

```sh
java -jar omicsmatic.jar bridgeprs run --populations populations.tsv --phenotype y \
  --runtime-dir "$HOME/.local/opt/omicsmatic/bridgeprs/0.1" \
  --trait continuous --fst 0.15 --cores 2 --seed 25176 --out bridge-continuous
```

For a binary phenotype, use `--trait binary --phenotype y.binary`. Set `--covariates AGE,PC1,PC2` when those columns are present. The default summary-statistic columns are `ID P BETA ALT REF OBS_CT SE A1_FREQ`. Override them individually with `--snp-column`, `--p-column`, `--beta-column`, `--effect-allele-column`, `--other-allele-column`, `--sample-size-column`, `--se-column` and `--frequency-column`. Optional `--thinned-snplist FILE --max-locus-snps N` invokes original locus thinning. The default `--strand-check true` matches the distributed example.

## Runtime and outputs

Use Linux with Bash, GNU getopt and gzip, PLINK 1.9 and Rscript. The runtime folder contains the unchanged historical `src/Bash/BridgePRS.sh` and five matching R files. The adapter checks all six source digests. The default install location is `~/.local/opt/omicsmatic/bridgeprs/0.1` for the publication release and `~/.local/opt/omicsmatic/bridgeprs/e441bccd` for the dated revision. A temporary Rscript launcher resolves v0.1’s hardcoded script paths to the selected installation. An installed `bin/plink` and `Rlib` there are selected automatically. Override them with `--plink FILE --r-library DIR`, or specify `--rscript FILE`. Dependencies include BEDMatrix, MASS, data.table, optparse, parallel, boot, glmnet and doMC. The R and PLINK preflight logs identify the deployed versions. [Original installation and restoration](ORIGINAL.md)

The original `original/` output tree contains the fitted models and score files. For example, the AFR target produces `AFR_weighted_combined_snp_weights.dat`. Held-out AFR validation data also produce `AFR_weighted_combined_preds.dat` and `AFR_weighted_combined_var_explained.txt`. The adapter checks all three fitted stages and the final weights. It records sample and variant row counts in `manifest.yaml` and preserves the original output formatting. Without a supplied seed the original cross-validation and bootstrap steps use R’s own random state. With `--seed`, each original R stage starts at that seed. The adapter limits BLAS and OpenMP to one thread per R process. Compare runs with the same R environment and worker count.

**Exit 3 — skipped.** Restore the named source, population file or PLINK chromosome triplet, or install the missing R packages on the selected Linux host. Choose the corrected runtime and a fresh output directory.

**Exit 2 — failed.** Read `WARNINGS.md`, `runtime.log` and the two runtime preflight logs. Check the selected revision, file and column names, fit warnings and sample overlap. If a timeout occurred, increase `--timeout-seconds`. A driver that printed an earlier R error can still exit successfully. The adapter checks the full log and expected results. When execution fails after producing files, `diagnostic-original/` holds those partial outputs for investigation. No final model is admitted. [Original numerical comparison](ORIGINAL-COMPARISON.json)

The Linux diagnostics exercised six skipped analyses and seven failed analyses. The missing-SNP-column case ran the publication driver and retained its partial files. Each case checked the exit code, visible warning, saved status and absence of an admitted model. [Packaged diagnostic results](ADAPTER-DIAGNOSTICS.json) · [Reproducible diagnostic runner](../../../tools/literature/bridgeprs/adapter_diagnostics.py)
