# Run clusterProfiler 4.10.1 GSEA

Use `enrichment-tools gsea-410` to analyze a descending list of gene statistics or to repeat the **analysis step** used in P032 with your own complete inputs. Java validates the input and audits reported rows. The original R packages perform inference.

**P032 has input gaps.** The [paper's Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) specify clusterProfiler 4.10.1 and all human msigdbr 7.5.1 sets. [Script 10 and S18](https://zenodo.org/records/13924126) specify the ranking, two GSEA calls and a filtered output. Neither of the checked archives contains `20230119_DESeq2_output_independent_comparisons.csv`. Script 10 gives no RNG seed. The publication's filtered S6 and S18 tables cannot restore the complete rankings or memberships. **Skip an original-study replay** until those inputs are available. A new seed gives a new stochastic analysis.

## Provision once on Windows x64

Use a trusted [R 4.3.3 installation](https://cran.r-project.org/bin/windows/base/old/4.3.3/) and Python 3.11 or later. The setup tool requires permission to install, internet access or a local archive cache, and an unused library path. Run from the repository root. Adjust the paths for your installation.

```powershell
$r = 'C:\Program Files\R\R-4.3.3\bin\x64\Rscript.exe'
$lib = Join-Path $PWD 'build\cp410-lib'
$jar = 'build\cli\omicsmatic-0.4.1.jar'
py -3 tools/literature/clusterprofiler410/setup.py --rscript $r --library $lib --allow-install
```

To install offline, append `--cache DIR` with all 109 archives named as in [packages.json](../../tools/literature/clusterprofiler410/packages.json). The installer verifies each size and SHA-256, checks the additional annotation MD5s, loads the packages, checks versions and records file hashes. It uses the Bioconductor 3.18 archive and the CRAN Windows 4.3 repository. The dependency selection is a tested combination. The authors did not publish a complete environment lock.

**SKIP3 means no analysis result.** If installation is forbidden, skip this step and obtain a verified private profile from your administrator. For missing or changed software, check the console, `WARNINGS.md`, and any `engine/dependency-error.txt`. Preserve the incomplete profile and retry with a new library. The analysis command never installs software. Its environment options are `JLINALG_CP410_RSCRIPT` and `JLINALG_CP410_R_LIBRARY`.

## Supply a ranking or both study conditions

For one ranking use UTF-8 TSV with exactly `gene` and `statistic` in that order. Sort by decreasing finite statistic first. Use a UTF-8 membership TSV with `term` and `gene`, or `gs_name` and `gene_symbol`. The native msigdbr human export is supported. Both inputs may be gzip compressed. Use the same identifier system, no missing identifiers and no slash in gene identifiers. Identifiers are case sensitive.

```powershell
java -jar $jar enrichment-tools gsea-410 --ranking ranked.tsv --memberships sets.tsv --seed 4819 --rscript $r --r-library $lib --out single --no-config
```

For the two-condition mode supply the **unfiltered** DESeq2 CSV and every human set from an eligible copy of msigdbr 7.5.1. The caller is responsible for checking that the inputs cover the complete study population of genes and sets.

```powershell
java -jar $jar enrichment-tools gsea-410 --p032 20230119_DESeq2_output_independent_comparisons.csv --memberships human-7.5.1.tsv --seed 4819 --rscript $r --r-library $lib --out paired --no-config
```

Java selects `KO=MED12`, `cell_type=Teff` and `stimulation` equal to Resting or Stimulated. It names statistics by `gene_name`, omits missing `log2FoldChange` and sorts each group in descending order. Equal statistics retain their input order. There is no significance filter on ranked genes. Duplicate names are retained with a warning. Examine repeated identifiers and ties before interpreting results. The two fits run in order, Resting first, with a single seed and a serial BiocParallel backend. Supply an integer seed from 0 through 2147483647. Optional `--timeout` limits the original engine in seconds (default 3600).

## Interpret the output

- **Exit 0** admits `results.tsv` after checks. Read `inputs.tsv`, `analysis-status.json`, `manifest.yaml` and any `WARNINGS.md`. A header-only table is a valid filtered empty result. An original NULL result fails the analysis.
- **FAIL2** indicates an input, engine or validation error. Review the supplied headers, identifier overlap, `engine/upstream.log` and warnings. Retry into a new output directory. With either failure code, files under `engine` are diagnostics only.
- Each successful fit includes the original `engine/<condition>.rds`, its result slot as TSV and the canonical input files. These contain user data. Keep them private. The combined table adds `condition` and normalizes empty-result headers.
- [clusterProfiler 4.10.1](https://bioconductor.uib.no/packages/3.18/bioc/src/contrib/clusterProfiler_4.10.1.tar.gz) calls [DOSE 3.28.2](https://bioconductor.uib.no/packages/3.18/bioc/src/contrib/DOSE_3.28.2.tar.gz) and [fgsea 1.28.0](https://bioconductor.uib.no/packages/3.18/bioc/src/contrib/fgsea_1.28.0.tar.gz) with archived defaults. The exponent is 1, sizes are 10 through 500 and below ranking length, and the multilevel P-value floor is 1e-10. The returned rows satisfy both raw and BH-adjusted P ≤ 0.05. Adjustment precedes filtering. Do not assign a P-value to omitted terms or refit BH on this table.
- Java checks set sizes and unscaled scores using the first occurrence of each ranked name. It checks DOSE ranks and leading edges separately using all occurrences. NES, P-values and q-values depend on the R inference and complete hypothesis family. Java checks their consistency where possible. It does not independently recompute the permutation tests.

For the general engine and native scoring options see [enrichment workflows](omics-2023-2026/ENRICHMENT_WORKFLOWS.md). See also [GSEA plotting](gseaplot.md).

## Check the packaged command

```powershell
py -3 tools/literature/clusterprofiler410/verify.py --jar $jar --rscript $r --library $lib --work build/cp410-check
```

The [comparison record](clusterprofiler410.json) covers generated controls and an independent direct R run. The study audit separately checked 376 resting and 197 stimulated rows in S18, including 11 rows with repeated core tokens. These counts describe the reported table. No donor-level analysis or plot replication is claimed.
