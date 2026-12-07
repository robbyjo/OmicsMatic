# Original EWCE 1.16.0 qualification

EWCE tests whether genes in a list have more cell-type-specific expression than randomly sampled genes. P035 used version 1.16.0. Its original `bootstrap_enrichment_test` function and the packaged `ewce run` command returned identical cell-level results, observed sums, labelled bootstrap matrices and per-gene columns in seven analyses. The comparison covered 89 result rows, 78,200 bootstrap values and 22,585 per-gene rows. The seven analyses exercise the method with public data. P035's own psychiatric factor analyses have separate study evidence. [P035](https://doi.org/10.1038/s41586-025-09820-3) · [Complete comparisons](ORIGINAL-COMPARISON.json)

## Benchmarks

All runs used one core, seed 1234, human output symbols and BH correction. The ordinary published example uses 22 Alzheimer's GWAS candidate symbols with the mouse cortex and hippocampus CellTypeDataset (EH5376). Both rendered vignettes in the release print the same seven-cell table. Its cell identities and 28 numerical fields matched at their published precision. The other comparisons use the original package's live output as the reference. [Bioconductor source archive, including both rendered vignettes](https://bioconductor.posit.co/packages/3.21/bioc/src/contrib/EWCE_1.16.0.tar.gz) · [Comparison records](ORIGINAL-COMPARISON.json)

| Original analysis | Eligible hits | Cell types | Bootstrap replicates | Observed result |
|---|---:|---:|---:|---|
| Alzheimer's candidates, mouse level 1 | 17 of 22 | 7 | 100 | Microglia fold 1.966, empirical P = 0 |
| Same input, larger sample of draws | 17 of 22 | 7 | 10,000 | Microglia fold 2.046, P = 0.0015, BH q = 0.0105 |
| Matched for gene length and GC content | 17 of 22 | 7 | 100 | Microglia fold 2.110, P = 0 |
| Controlled for microglial specificity | 17 of 22 | 7 | 100 | Microglia fold 0.9994, P = 0.67 |
| Controlled for astrocyte/ependymal specificity | 17 of 22 | 7 | 100 | Microglia fold 1.500, P = 0 |
| Alzheimer's candidates, human AIBS cortex | 17 of 22 | 6 | 100 | Microglia fold 2.235, P = 0 |
| Schizophrenia list, mouse level 2 | 456 of 535 | 48 | 100 | Interneuron class Int15 fold 1.232, P = 0 |

The human example uses the full 12,756-gene AIBS background. For all seven cases, a separate calculation took the observed and randomized sums returned by R, counted inclusive empirical exceedances, calculated fold changes and sample-standard-deviation scores, and applied BH to the unsorted raw probabilities. The largest difference from the returned fields was 5.33 × 10⁻¹⁵. [AIBS reference](https://github.com/neurogenomics/MAGMA_Celltyping/releases/download/v2.0.8/ctd_AIBS.rds) · [Independent comparison](../../../tools/literature/ewce/original_compare.R)

## Native Java parity

The original human AIBS observed values and all 600 original null sums matched an independent reconstruction in R exactly. From this same 12,756 × 6 matrix, `ewce enrich` independently sampled 100 sets of 17 genes using seed 1234. A second run read the 100 gene sets drawn by R. In both comparisons, every raw and BH-adjusted probability matched exactly. The largest absolute differences were 5.33 × 10⁻¹⁵ for a bootstrap sum and 4.89 × 10⁻¹⁵ for a standardized effect. These benchmarks apply to unconditioned human enrichment using a prepared matrix. The original R adapter handled species conversion, matched-gene sampling and cell-type conditioning in the tests above. [Native comparisons and input digests](ORIGINAL-NATIVE.json) · [Native command](NATIVE.md)

## Warnings and interpretation

- **A zero empirical P means zero exceedances in the requested number of draws.** Report the replicate count. In the published example, the result changed from 0 at 100 to 0.0015 at 10,000. Choose enough replicates for the resolution the analysis requires.
- **Gene matching changes the tested list.** Inspect the submitted identifiers, species, expression matrix and background when retained counts differ. The fixture preserves the authors' original symbols, including `EOGA1`. The packaged reports show 17/22 retained for the Alzheimer's list and 456/535 for the schizophrenia list.
- **Original per-gene output contains missing count fields.** In the ordinary vignette, `count`, `reps` and `proportion_reps` are each missing on 84 of 119 rows. The complete R object preserves these fields. Treat them as missing when reusing the per-gene tables. The cell-level results in the benchmark were finite. [Per-case counts and command statuses](ORIGINAL-COMPARISON.json)
- **For the offline length/GC analysis, restore ExperimentHub accession EH5366.** Its 217,589 transcript rows and three fields matched the public ewceData object. Point `EXPERIMENT_HUB_CACHE` to a cache populated using the code below. If the runtime, annotation or required inputs are unavailable, inspect `WARNINGS.md` and `analysis-status.json` and retry in a new output directory. [Runtime verification](ORIGINAL-RUNTIME.json) · [Command and exit codes](ADAPTER.md)

## Restore and replay

The tested original archive has SHA-256 `bd2869452e42d1401c2a8e56ede3aa72eecfeeeb88a6c9832dae1232aa916b45`. It is the GPL-3 Bioconductor 3.21 release, commit `fe732b5` of April 15, 2025. A clean installation on Ubuntu 24.04.5 with R 4.6.2 matched all 104 installed R functions in the reusable runtime by formal arguments and function body. The runtime receipt also records all 105 R source-file checksums and the dependency versions used. [Source archive](https://bioconductor.posit.co/packages/3.21/bioc/src/contrib/EWCE_1.16.0.tar.gz) · [Runtime and source hashes](ORIGINAL-RUNTIME.json)

Restore the nine objects with the generation-specific `restore` commands in the reference record, then verify their SHA-256 digests. Place the mouse `ctd-EH5376.rda` into `reference/ctd.rda`. Place `ctd_AIBS.rds` and the three ewceData annotation/gene-list RDA files under `reference/`. Restore the three orthogene dictionaries to the orthogene cache (`~/.cache/R/orthogene/` on the tested host). Keep the original EWCE archive in the working directory and extract it there to expose its rendered vignette tables. [Verified sources, generations and restore commands](ORIGINAL-REFERENCES.json)

Run the following in a fresh working directory after restoring the data. Set `scripts` to the repository's absolute `tools/literature/ewce` path and `jar` to the packaged project JAR. On the authorized Linux host the durable original R library and ExperimentHub cache are in the locations shown.

```sh
export R_LIBS_USER="$HOME/.local/opt/omicsmatic/magma-celltyping/2.0.15/Rlib"
export EXPERIMENT_HUB_CACHE="$HOME/.local/opt/omicsmatic/ewce/1.16.0/ExperimentHub"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
tar -xzf EWCE_1.16.0.tar.gz
# To populate a new cache while online, run this before selecting localHub.
Rscript --vanilla -e 'invisible(ewceData::ensembl_transcript_lengths_GCcontent())'
for case in vignette vignette-10k gc microglia astrocytes human schizophrenia-level2
do
  Rscript --vanilla "$scripts/original_run.R" "$case" reference "output/$case" || exit 1
done
python3 "$scripts/original_packaged.py" --jar "$jar" --r-library "$R_LIBS_USER" \
  --hub-cache "$EXPERIMENT_HUB_CACHE" --original output --out packaged
python3 "$scripts/original_compare.py" --scratch . --jar "$jar" --packaged packaged --out comparison.json
Rscript --vanilla "$scripts/original_native_inputs.R" output/human native-input
python3 "$scripts/original_native_compare.py" --jar "$jar" --inputs native-input --out native-comparison
```

The published validation JAR has SHA-256 `1f9b4ae9222b1a4022baa34560e6dfa96fdc497d2b2bf02a235ca020ea7f48e3`. For a fresh installation comparison, install the restored archive into a new `fresh-Rlib` directory using `R CMD INSTALL --library=fresh-Rlib EWCE_1.16.0.tar.gz`, then run `Rscript --vanilla "$scripts/original_runtime.R" . "$R_LIBS_USER" runtime.json`. [Original runner](../../../tools/literature/ewce/original_run.R) · [Project runner](../../../tools/literature/ewce/original_packaged.py)
