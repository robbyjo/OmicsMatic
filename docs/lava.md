# LAVA local genetic correlation

The `lava` command runs the original LAVA 0.1.0 R package to estimate local SNP heritability and bivariate genetic correlation. It accepts the package’s native GWAS statistics, sample overlap matrix, PLINK reference and locus definitions. [Original versioned manual](https://github.com/josefin-werme/LAVA/tree/6f993a3ca3a3708e6237bd2835449282ee65b901) · [LAVA methods paper](https://doi.org/10.1038/s41588-022-01017-y)

```sh
java -jar omicsmatic.jar lava --no-config \
  --input-info input.info.txt --ref-prefix reference/genotypes \
  --loci loci.txt --sample-overlap ldsc_intercepts.txt \
  --phenotypes trait1,trait2 --mode screened --univ-threshold 0.05 \
  --seed 42 --rscript /path/to/Rscript --out new-analysis
```

Supply the LD reference as a common prefix for a PLINK 1 BED/BIM/FAM trio. LAVA reads summary statistic paths from the `filename` column in the input-info file, which also specifies `phenotype`, `cases` and `controls`. LAVA 0.1.0 resolves paths under its native `input.dir` rules. Without `--input-dir`, relative paths are interpreted from the directory where you invoke the command. The historical vignette’s input table, for example, names files under `vignettes/data/`. Omit `--phenotypes` to use the phenotypes in the input table. Use a locus file accepted by the original function `read.loci`, with `LOC CHR START STOP` or `LOC SNPS`. The package handles allele alignment, local reference PCs and phenotype-specific data processing.

**Sample overlap must be specified.** Give the original named matrix when samples overlap, or choose `--sample-overlap none` for independent studies. P035 supplied bivariate LDSC intercepts to account for overlap.

| Analysis mode | Original operations |
| --- | --- |
| `screened` (default) | Runs `run.univ.bivar`. For a pair to pass, LAVA requires both returned univariate P values to be strictly below the threshold. The package’s default is 0.05. |
| `all` | Runs `run.univ` and then `run.bivar` on all retained traits when there are at least two. |
| `univariate` | Runs `run.univ` for local heritabilities alone. |

The driver uses the package’s default adaptive simulation settings for bivariate tests and intervals. `--adaptive none` passes `adap.thresh=NULL`. Use this only when that loss of low-P-value precision is acceptable. The driver sets the R random seed before processing inputs and uses one BLAS/OpenMP thread. `--seed` defaults to 42. An optional `--timeout-seconds` limits the worker run. Changing locus order, trait selection, reference inputs or the screening rule can change the simulation sequence.

## Results

`results/univariate.tsv` and `results/bivariate.tsv` retain the original estimates, P values, intervals and undefined values. The first six columns record the locus, chromosome, start, stop, retained SNP count and PC count. `results/loci.tsv` records the outcome and row counts for every requested locus, including loci with no usable data or no eligible trait pair. A header-only bivariate table is a valid outcome when no pairs pass. The program checks each table’s width and total rows against the locus records.

The runtime receipt and exact selected summary-statistic filenames are under `results/`. The manifest records input SHA-256 values, parameters, table counts and output hashes. Consult `WARNINGS.md` and `lava.log` for skipped loci, warnings from the R package, undefined estimates or locus errors. If one locus raises an error, the job exits 2 and retains completed rows and statuses from the other loci. A missing Rscript or missing LAVA 0.1.0 package exits 3 with the setup action. An input or run failure exits 2. A failed run that produced partial diagnostics retains them under `diagnostics/`.

The wrapper uses a private original installation. Select its Rscript with `--rscript` or `LAVA_RSCRIPT` and optionally provide the R library directory with `--lava-library`. The package’s historical DESCRIPTION identifies version 0.1.0 and states “All rights reserved.” The upstream README describes installation. This project supplies an independent R interface to the installed package. If the installed package records a GitHub source revision in its DESCRIPTION, the driver checks it against the study-pinned revision. [Historical DESCRIPTION](https://github.com/josefin-werme/LAVA/blob/6f993a3ca3a3708e6237bd2835449282ee65b901/DESCRIPTION)

## Study scope

P035 explicitly named LAVA 0.1.0. The authors screened 1,093 loci for local heritability and reported testing 24,273 pairs of regional signals. Those counts describe the paper’s study design. A new run uses the supplied loci, data and threshold. P183 used local genetic correlations among age at menarche, neuroticism and cognitive performance at the C1QTNF4-AS1 locus and did not report an edition. For the separate downstream P035 hotspot calculation, use `lava hotspots --help`. [P035](https://doi.org/10.1038/s41586-025-09820-3) · [P183](https://doi.org/10.1016/j.ajhg.2025.11.012)

The native hotspot command reproduced the hit counts and minimum P values in all ten published P035 hotspot tables. [P035 hotspot command and results](literature/lava/P035-HOTSPOTS.md)
