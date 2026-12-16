# Full-sibling IBD with snipar

The [R023 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7619614/) used genetic map length shared by siblings in the Mexico City Prospective Study. Its [IBD script](https://github.com/mcps-analysts/Within-family-effect-of-ancestry-on-complex-traits-in-a-Mexican-population/blob/6f101ccdd399794e86182d4acc3deec99e542fa8/2.%20Estimation%20of%20IBD.sh) runs snipar on PLINK hard calls and KING full siblings for autosomes 1–22. The authors pass 0.00045 as the fixed genotyping error probability. This command implements that step in Java. [snipar 0.0.25](https://pypi.org/project/snipar/0.0.25/) is the comparison version. The script does not pin a version or an LD seed.

```sh
omicsmatic snipar ibd --bed chr@ --chromosomes all --king king.kin0 --out sibling-ibd
omicsmatic snipar ibd --bed merged --king king.kin0 --seed 1 --states yes --out sibling-review
```

## Inputs and assumptions

- Provide a variant-major BED prefix with matching BIM and FAM. For separate prefixes use `@` and a comma-separated chromosome list or `all`. Keep chromosomes in ascending numerical order, with positive bp in column 4 and nonnegative, nondecreasing genetic positions **in cM** in column 3. Supply a genetic map for the correct genome build. The command never guesses a map or build. Each chromosome needs at least two retained SNPs with positive genetic and physical span.
- Supply a whitespace-separated KING file with a header including `ID1 ID2 InfType`. Only `FS` rows enter the model. IIDs must be globally unique within each FAM. Pairs missing either sibling are excluded with a warning. Complete pairs must agree across chromosomes. Duplicate unordered pairs and self-pairs fail. A sibling occurring in several different pairs contributes once per appearance to the SNP frequencies, missingness and LD sample, matching the upstream BED reader.
- The default `--qc r023` screens **all FAM rows** before selecting siblings. It retains MAF ≥ 0.05, exact autosomal HWE P ≥ 0.0001 and missingness ≤ 1%. The paper gives cutoffs and leaves the screening sample and exact test unspecified. Use `--qc prefiltered` for previously screened files. Both modes then apply the upstream strict sibling filters of MAF > 0.01 and missingness < 5%.
- `--p-error` accepts a constant from 0 inclusive to 0.01 exclusive. `--min-length` defaults to 0.01 cM. The [upstream tutorial](https://snipar.readthedocs.io/en/latest/tutorial.html) describes additional workflows. Pedigree reconstruction, parent-based error estimation, BGEN, genotype imputation and effect estimation are outside this command.

## Calculation and outputs

The Java model draws at most 1,000 pair-member rows with replacement in FAM order using a NumPy-compatible legacy random stream (`--seed` defaults to 1, unsigned 32-bit). Chromosomes consume successive draws in numeric order. Each LD score adds bias-corrected, pairwise complete squared correlations within strictly less than 1 cM to one. Reciprocal LD scores weight log emissions. Missing calls contribute no emission. Each chromosome starts a fresh three-state Viterbi path with priors ¼, ½ and ¼. The smoothing pass retains the upstream terminal slice convention. A short final run of multiple markers keeps its last marker. A short terminal singleton is replaced.

| File | Interpretation |
| --- | --- |
| `segments.tsv` | One row per smoothed IBD0, IBD1 or IBD2 run with inclusive marker endpoints and cM length. |
| `sharing.tsv` | Per pair and chromosome, plus `ALL` across the supplied autosomes. Each row gives joint calls, lengths by state, span and coverage in cM and bp. |
| `markers.tsv` | Retained marker positions, pair-member A1 frequency, LD score and weight. |
| `qc.tsv` | Screening counts and sample sizes per chromosome. |
| `states.tsv` | Optional `--states yes` adds raw and smoothed states for each pair and retained SNP. This can be large. |

For genetic and physical sharing, this project sums endpoint differences by state and reports (L₂ + L₁/2)/(L₀ + L₁ + L₂). `ALL` pools lengths before division. A transition gap between adjacent segments is unassigned. Compare `COVERED_CM` with `SPAN_CM` and their bp counterparts to judge how much is covered. The study does not publish its gap convention. The physical result is a sensitivity measure. Only complete 22-autosome coverage supports a genome-wide interpretation.

## Warnings and recovery

**SKIP3** means an input file or nonconstant genetic map is missing. Restore the named input and rerun in a new output directory.

**FAIL2** indicates invalid IDs, ordering, marker QC, model parameters or a non-estimable comparison. Check `WARNINGS.md` and stderr. For undefined LD, verify calls and map units and use more genotyped siblings or additional marker QC. Undefined correlations and nonpositive LD scores stop the analysis. No segment or sharing tables are published on failure. For memory limits, raise the Java heap or use a smaller panel. The implementation holds one chromosome of selected calls in memory.

**Completed with warnings** can indicate incomplete pairs or fewer than 22 chromosomes. Inspect `analysis-status.json`, `WARNINGS.md` and the manifest before using the estimate.

See the [public-source comparison](literature/snipar/README.md) for tests and their scope.
