# SIGNALS allele-specific copy number

[R007 in Nature Genetics](https://www.nature.com/articles/s41588-024-01988-0) analyzed single-cell copy number in human breast tissue. The methods identify SIGNALS 0.10.0 and a minimum of four cells for phasing. The [Figure 3 script](https://github.com/marcjwilliams1/normal_brca_scdna/blob/0a73a8f0a763667bdeeb1621e5305120fb1ab643/scripts/Figure3.Rmd) uses processed calls, summarizes chromosome arms and plots homolog profiles. The commands below start with prepared hg19 bin counts. Raw sequencing, calling the original bins, selecting study cells and reproducing the published figure are outside this validation.

## Choose the input stage

- Use `signals call` when the two alleles in each block still need to be phased across cells. This runs the [original R functions](https://github.com/shahcompbio/signals/tree/73f877382562b0a981e9418f3371163f6bf46a9f/R), fits the two-pass model, computes per-cell QC and chromosome-arm estimates, and plots one cell.
- Use `signals phased` for an already phased matrix when only the binomial hidden Markov model is needed. This is native Java. It has no R dependency. It omits phasing, model fitting, automatic likelihood choice, smoothing, gap filling and plotting.

**Check `WARNINGS.md` before using any calls.** Exit 3 (`SKIP3`) means a file, pinned source tree, R executable or R package is unavailable. Restore the listed prerequisite, then choose a new output directory. Exit 2 (`FAIL2`) means invalid data or settings, a source hash mismatch, a timeout or a backend failure. Check the reported error, confirm allele totals and coordinates, and verify that the data support phasing. Neither condition publishes partial calls. On success with warnings, read `signals.log`, inspect `runtime.txt` for the inferred likelihood and overdispersion and review `qc.tsv`. A successful exit alone does not establish that a model converged.

## Run the full model

Prepare two tab-separated files with these headers in order.

```text
cell_id	chr	start	end	state	copy
```

```text
cell_id	chr	start	end	hap_label	allele0	allele1	totalcounts
```

Use the same cell and bin keys in both files. Coordinates are 1-based inclusive hg19 intervals in nonoverlapping, normally 500 kb bins. Chromosomes are 1 through 22, X or Y without a `chr` prefix. Cell IDs and block labels use letters, digits, period, underscore or hyphen. Use the same block label across cells for a given block. Supply one row per cell and bin for the copy calls and one row per cell, bin and block for allele counts. `state` is the nonnegative integer total copy call (up to 100), `copy` is the nonnegative continuous estimate and each `totalcounts` is the sum of the two nonnegative integer allele counts. Do not supply blank or missing fields.

```sh
java -jar omicsmatic.jar signals call --bins bins.tsv --haplotypes hap.tsv \
  --cell c01 --source /path/to/signals --rscript /path/to/Rscript \
  --seed 1729 --timeout 3600 --out new-signals
```

`mincells=4` controls the clustering step. Other upstream defaults apply, including filtering for bin coverage and a 20-neighbor clustering step. A four-cell table alone is insufficient for testing the full workflow. Use a cohort with enough coverage and informative imbalances. The adapter runs one core and binds the supplied R reference functions `viterbiR` and `logspace_add` in place of the package's compiled helpers. The R sources remain unmodified. The run manifest records hashes, seed and cell. The profile uses `plotCNprofileBAF` with homologs, `tickwidth=20` and `maxCN=4` across the selected cell. The plotting limit does not truncate calls in the tables.

| File | Contents |
| --- | --- |
| `calls.tsv` | Allele counts, B-allele fraction, inferred A and B copy numbers, phased and unphased state, loss of heterozygosity and phase per retained bin |
| `phase.tsv` | Haplotype block orientations |
| `arms.tsv` | Original `per_chrarm_cn` summaries using bundled hg19 arm coordinates |
| `qc.tsv`, `model.tsv` | Per-cell diagnostics, fitted LOH error and probability floor |
| `profile.pdf` | Selected cell's homolog copy-number and B-allele profile |
| `signals.R`, `signals.log`, `runtime.txt` | Driver, upstream output, likelihood diagnostics, QC summary and runtime versions |

### Private runtime setup

Use an existing R environment or a private library where package installation is permitted. Set `R_LIBS_USER` to that library before starting R or Java. If installation is unavailable, skip `call` and restore these prerequisites before trying it. OmicsMatic does not install or download anything during an analysis.

```r
install.packages(c("BiocManager","data.table","magrittr","dplyr","gtools","tidyr",
                   "dbscan","uwot","ape","VGAM","ggplot2","cowplot","scales",
                   "forcats","circlize","RColorBrewer"))
BiocManager::install(c("GenomicRanges","GenomeInfoDb","S4Vectors"), update=FALSE)
```

Use the byte-exact [MIT-licensed 0.10.0 source](https://github.com/shahcompbio/signals/tree/73f877382562b0a981e9418f3371163f6bf46a9f). Point `--source` at its root with `R/` and `data/`. Do not convert line endings. The local adapter checks SHA-256 for every upstream script and bundled package dataset it loads. No package build, Rtools or remote host is needed for this path.

```sh
git -c core.autocrlf=false clone --no-checkout https://github.com/shahcompbio/signals.git signals
git -C signals -c core.autocrlf=false checkout --detach 73f877382562b0a981e9418f3371163f6bf46a9f
```

## Run the native binomial model

```text
cell_id	chr	start	end	state	copy	alleleA	alleleB	totalcounts
```

```sh
java -jar omicsmatic.jar signals phased --input phased.tsv --out new-phased \
  --loh-error 0.02 --self 0.95
```

Use positive depth equal to `alleleA + alleleB`. Keep each cell and chromosome together with at least two bins ordered by start. Use at least one positive copy state across the table. A and B must already follow the same phase along each chromosome. `calls.tsv` contains the original bin columns plus the inferred states. A and B indicate homologs, so B need not be the lesser copy number.

Java uses states 0 through the largest supplied state, a binomial log likelihood, an additive probability floor of 1e-12 and no A bias. A zero copy bin uses a denominator of one for emissions. Copy estimates are then constrained to the observed total. `--self 0` requests uniform transitions. Other values must be between 0 and 1 exclusive. `--loh-error` is in [0, 0.5). For compatibility with [viterbi.R](https://github.com/shahcompbio/signals/blob/73f877382562b0a981e9418f3371163f6bf46a9f/R/viterbi.R), each step reports the predecessor of the current best state, with first-index tie breaking. The last two bins use the same predecessor before clamping. This detail matters at a terminal reversal.

## Validation

Use a scratch directory containing `up/` with the source tree and `lib/` with the R packages. Set `OMICSMATIC_TEST_RSCRIPT` if Rscript is outside PATH. The verifier needs only standard-library Python.

```sh
python docs/literature/signals/verify.py --source /path/to/scratch \
  --java /path/to/java --jar /path/to/omicsmatic.jar --out new-verification.json
```

The synthetic comparison runs the pinned R functions directly as well as through the command. It checks all 19 fields in 5,850 native bin assignments against `.callHaplotypeSpecificCN_` under two transition settings. It compares 4,320 full-model calls (36 cells, two chromosomes), 120 block orientations, 72 arm estimates, 36 cell QC rows and the fitted model table byte for byte. It compares PDF bytes after normalizing the creation and modification timestamps. It also exercises missing input, bad schema, missing upstream source and malformed count tables. The report includes the executable JAR hash, individual source pins, versions, diagnostics and output checksums.

The local test used R 4.6.1, VGAM 1.1.15 and Bioconductor 3.24. With the dispersed synthetic counts, the upstream run reported R build-version differences, a tidyselect deprecation and coercion of nonnumeric clustering tree labels. The latter can introduce missing tree labels. The adapter does not export a clustering tree. A separate low-dispersion fixture produced VGAM weight and convergence warnings. Interpret such fits cautiously. These checks establish agreement with the pinned R path on synthetic counts only. The compiled C++ path and the original patient samples were not compared.
