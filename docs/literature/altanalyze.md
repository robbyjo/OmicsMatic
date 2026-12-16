# AltAnalyze marker selection and placement on a reference map

[The human AML study, R006](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) used MarkerFinder on normalized log2 measurements and took those features into PCA. Separately, the authors plotted cells already assigned to healthy reference populations. See [the supplement, PDF pages 12–13](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=12).

## Warnings and required actions

- **Use the map for display only.** Random placements within supplied groups cannot establish cell similarity, lineage or a transition. Choose a profile and seed explicitly. [The original study script, syn53237568 v1](https://www.synapse.org/Synapse:syn53237568.1), requires download access. Neither profile establishes the historical offsets.
- **Check the experimental design.** Supply previously normalized expression with complete sample labels. Both operations are native Java. Neither infers ancestry, runs cellHarmony, normalizes counts, adjusts batches or refits a UMAP.
- **Exit 3 (SKIP3)** means a file is missing. Restore it. **Exit 2 (FAIL2)** means an input, setting or calculation failed. Correct the reported condition. Use a fresh output directory on retry. Check stderr, `analysis-status.json` and `WARNINGS.md`. A successful run can report exclusions or fewer PCs than requested.

## MarkerFinder and principal components

```sh
java -jar omicsmatic-0.4.1.jar altanalyze markers --expression log2.tsv --groups groups.tsv --out markers
```

Use headered tab-separated tables. In the expression file, start with `gene` (unique feature ID) and `symbol`, followed by one column per sample. Repeat symbols only for features that should compete. The group table has `sample` and `group`, with each sample once. The order may differ. Supply at least three samples across two or more groups.

The comparator is [MarkerFinder in AltAnalyze 2.1.4.4](https://github.com/nsalomonis/altanalyze/blob/64f77a77fb3c947bd5eaaaf759bfac2ab0a1b498/markerFinder.py#L857-L888). The study reports 2.1.4. This operation starts at the positive replicate templates with all genes supplied. It assumes no additional RNA-seq abundance cutoff or log conversion. Check any upstream filtering independently.

- `correlations.tsv` reports Pearson r and two-sided p for each gene against every one-versus-rest indicator. Constant rows have undefined correlation and cannot qualify.
- `markers.tsv` uses the source's all-gene mode (p < 1), descending order of r, p and feature ID, one feature per symbol per group, then the first `--top` 60 by default. The final source filters require r > 0.01 and p < 0.1. These are screening thresholds. They do not control false discovery rate.
- `selected.tsv` contains the union in original feature order, when nonempty. [The SVD path](https://github.com/nsalomonis/altanalyze/blob/64f77a77fb3c947bd5eaaaf759bfac2ab0a1b498/visualization_scripts/clustering.py#L3237-L3240) yields sample coordinates from the right singular vectors and fractions from squared singular values. `pca.tsv` and `fractions.tsv` contain up to `--pcs 3` components by default, limited by numerical rank. Set `--pcs 0` to skip PCA. The default standardizes each selected row with its population standard deviation. Use `--zscore false` for uncentered values. Component signs are arbitrary. The program holds the selected matrix in memory for PCA.

## Project previously assigned cells

```sh
java -jar omicsmatic-0.4.1.jar altanalyze project --reference atlas.tsv --query assigned.tsv --profile study --seed 42 --jitter 0.05 --out display
```

Use `cell group x y` in the reference TSV and `cell group` in the query TSV. Use unique cell IDs within each input and exact group labels. Preserve row order for replay. Coordinates are single precision. Groups follow first occurrence in the reference. Each group draws representatives before its offsets. Use a seed from 0 to 2147483647. `--jitter` is an absolute half-width in map units, drawn uniformly on each axis. Zero disables offsets.

| Profile | Interpretation |
| --- | --- |
| `study` | One random representative of the assigned population with replacement. The paper describes random placement. The uniform offset, default half-width of 0.05 and NumPy-compatible PCG64 stream are explicit implementation choices based on the public successor. |
| `altanalyze3` | [Public successor](https://github.com/SalomonisLab/altanalyze3/blob/7eb69f0d3e370fa8a733da41729238e515120e25/altanalyze3/components/visualization/approximate_umap.py#L630-L752) with numeric float32 coordinates, plain group labels and one requested reference. Exclude references outside 1.5 IQR fences on either axis, falling back to the original pool if empty. Above four queries per eligible reference, average two draws without replacement when possible and clip the jittered result to the bounds. |

Inspect eligible counts and density decisions in `groups.tsv`. In `projection.tsv`, review the reference IDs, offsets before clipping and final x and y in query order. Color metadata, lineage reordering, plotting and file conversion are outside this operation.

## Reproduce the numerical checks

Fetch the original raw files at the linked source revisions without newline conversion. [The verifier](altanalyze/verify.py) checks each SHA-256 before running the numerical blocks of MarkerFinder and PCA and importing the complete public projection module. It adapts one Python 2 diagnostic print for Python 3. It uses a separate NumPy calculation for the study rule. The checks use synthetic values only.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 anndata h5py matplotlib
python -B docs/literature/altanalyze/verify.py --java /path/to/java --jar /path/to/omicsmatic-0.4.1.jar --marker markerFinder.py --clustering clustering.py --projection approximate_umap.py --work fresh-directory --receipt comparison.json
```

The fixture checks 172 features across 24 samples, 120 selected markers and three PCs up to sign. It compares reference identities and coordinates of 38 query cells across both profiles and three seeds, including a singleton group, density transitions, an outlier, zero jitter and clipping. It also checks missing and incompatible inputs.
