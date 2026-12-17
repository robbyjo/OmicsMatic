# Native HMMcopy for single-cell integer copy number

[R007, Williams and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC11631757/) inferred integer copy-number states at 500 kb resolution in human breast epithelial cells. The study links the [single-cell pipeline](https://github.com/shahcompbio/single_cell_pipeline). Its [environment](https://github.com/shahcompbio/single_cell_pipeline/blob/f0e6a6f540aa12637fe24fc2dfc7945ab9a79fa1/docker/hmmcopy/conda_requirements.yml#L162) specifies the single-cell package built from [Bioconductor HMMcopy 1.32.0](https://github.com/shahcompbio/conda-recipes/blob/4e16cda7d33bce6d5a7c2e85fe347aebcce36e2f/hmmcopy_single_cell/meta.yaml). The paper gives no run-specific version or configuration. We used the pinned pipeline defaults.

## Input and command

```sh
java -jar omicsmatic-0.4.1.jar hmmcopy fit --input corrected.tsv --out cell-result
```

Use the prepared, GC-corrected coverage for **one cell**. The Java command requires no R installation. Supply a TSV with the following columns.

| Column | Meaning |
| --- | --- |
| `cell_id` | One identifier shared by every row |
| `chr` | 1 to 22, X or Y without a prefix |
| `start`, `end` | One-based inclusive coordinates on the 500,000-base grid. Include consecutive bins, with at least two per chromosome. A chromosome's final bin may be shorter. |
| `cor_gc` | Nonnegative corrected coverage on the original linear scale, usually near 1 in the modal state. Use `NA` only for nonideal bins. |
| `ideal` | `TRUE` or `FALSE` from upstream coverage correction |

Supply the genome-wide profile, including nonideal bins. Do not drop internal bins or combine separately normalized cells. The upstream model uses autosomes to estimate emission parameters, resetting transitions at chromosome boundaries. At least two ideal autosomal observations are required. Each initial fit needs a state with over 200 ideal bins for recalibration.

## Interpreting the outputs

The [12-state configuration](https://github.com/shahcompbio/single_cell_pipeline/blob/f0e6a6f540aa12637fe24fc2dfc7945ab9a79fa1/single_cell/config/pipeline_config.py#L48-L68) uses Student-t emissions and fits the state means, precisions and transition probabilities. Viterbi decoding assigns states from 0 to 11. The [study pipeline's fitting script](https://github.com/shahcompbio/single_cell_pipeline/blob/f0e6a6f540aa12637fe24fc2dfc7945ab9a79fa1/single_cell/workflows/hmmcopy/scripts/hmmcopy_single_cell.R#L161-L289) masks nonideal bins on its first pass. It recalibrates coverage from states with over 200 ideal bins and reuses all available coverage on the second pass. Missing coverage supplies neutral emission evidence.

- `candidates.tsv` records multipliers 1 through 6, recalibrated scale, reported log likelihood, segment count and the scaled halfiness penalty. The first minimum penalty wins. The original assigns infinite penalty when over 70% of ideal bins have state 1.
- `bins.tsv` gives corrected coverage times the selected scale and the integer state. Retain the ideal flag when examining uncertain regions.
- `segments.tsv` lists consecutive runs within chromosomes and their median scaled coverage.

**Check `analysis-status.json` and any `WARNINGS.md` before use.** SKIP3 means restore the missing input. For FAIL2 check the coordinate grid, input scale, ideal coverage and candidate calibration. All-infinite penalties fail because there is no supported choice. Use a fresh output directory. Review any zero calibration, ties or EM iteration limits before interpreting ploidy.

This command covers statistical inference from prepared profiles. Modal regression, cell-quality scoring, mappability and artifact filtering, allele-specific inference and downstream analyses are separate. The comparison uses synthetic profiles only. No patient samples, diagnostic accuracy or cohort effects were evaluated.

## Reproduce the reference check

The [verifier](hmmcopy/verify.py) requires Python 3.11+ and an R environment with data.table, plyr and reshape2. Comparison used R 4.6.1, data.table 1.18.6.1, plyr 1.8.9 and reshape2 1.4.5. Build reference code in a private directory.

1. Download the [HMMcopy 1.32.0 archive](https://bioconductor.org/packages/3.12/bioc/src/contrib/HMMcopy_1.32.0.tar.gz) with SHA-256 `4b128a0fb77a076f955f9069704e4492a7f91d514af876655fc641494cd50374`. Extract `R/segmentation.R` and the four `src` files named below without changing line endings.
2. In the extracted `src` directory run `R CMD SHLIB -o HMMcopy.so forward_backward.c viterbi.c register.c` with the matching R toolchain. Use `HMMcopy.dll` on Windows. For the Windows comparison we used Zig 0.13.0 as the C compiler with the R headers and R.dll. Put the resulting library in the reference directory. Copy the five source files into it as `bio-segmentation.R`, `bio-forward_backward.c`, `bio-viterbi.c`, `bio-register.c` and `bio-hmmcopy.h`.
3. Save the [original pipeline script](https://raw.githubusercontent.com/shahcompbio/single_cell_pipeline/f0e6a6f540aa12637fe24fc2dfc7945ab9a79fa1/single_cell/workflows/hmmcopy/scripts/hmmcopy_single_cell.R) as `sc.R` in the same directory. The verifier checks source hashes. Build the library yourself from those files, as its binary hash varies by platform.

```sh
python docs/literature/hmmcopy/verify.py --java java --jar omicsmatic-0.4.1.jar --rscript Rscript --source reference --work new-check --receipt comparison.json
```

The [R comparison](hmmcopy/reference.R) loads the original functions and compiled C kernels, bypassing top-level option parsing. It explicitly uses reshape2 for data-frame melt dispatch with modern data.table. HMMcopy emits a chromosome-to-factor conversion warning. The selected multipliers were 2 and 3 for two generated profiles. The checks compare all 2,442 selected bin states, 15 segment boundaries and states, scaled coverage, medians, and all 12 candidates' reported likelihoods, segment counts, penalties and scales. They also verify exits 2 and 3 with no partial result tables.
