# Genes2Genes trajectory alignment

Use `genes2genes align` to compare two human cell trajectories gene by gene. [R046](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/) compared a diseased ileal INFLARE lineage with healthy duodenal, diseased enterocyte and diseased goblet lineages. Prepare and run each comparison separately with an explicit direction. The [authors' reference/query example](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/notebooks/5_disease_analysis/7_Trajectory_analysis/Genes2Genes_alignment_analysis_RQ1-v2.ipynb#L1501-L1508) puts healthy duodenal cells first. The sign of the fold change depends on this order.

**Runtime required.** Install [Teichlab Genes2Genes v0.1.0](https://github.com/Teichlab/Genes2Genes/tree/2c4e71a1ff13d23a3ecc986da0c8aa9843fe4efa) in a dedicated Python environment using the [tested setup](literature/genes2genes/README.md). The paper does not pin the exact source revision. This tag implements the notebook's API. Version 0.2.0 changed the interpolation interface. Keep the historical environment separate from the newer optional OptBinning solver.

## Prepare inputs

Use tab-separated files with headers. Estimate pseudotime, choose cells and lineages and specify the gene set upstream. Verify that increasing time has the same biological interpretation in each trajectory.

* Each time file has `cell` and `pseudotime`. Use [OptBinning](optbinning.md) to prepare `cells.tsv` and `grid.tsv`. Each trajectory needs at least three unique cells spanning normalized time 0 to 1. Supply the complete cells file from this fit.
* Each expression matrix contains a `cell` column and one column per gene. Use exact cell IDs within each trajectory. The two matrices can have different numbers of cells and different row or column order. Include the entire measured library in counts mode.
* The selection TSV has a `gene` column with unique names in the desired output order. The notebook examined both a transcription factor intersection and a smaller named list. Supply a list after checking detection in each lineage. An unavailable selected gene fails the comparison.
* The default `--scale counts` accepts nonnegative integer counts. In each cohort separately Java retains genes detected in at least three cells, normalizes each cell to 10,000 using **all** retained features, then exports the selected genes. The provider applies natural log1p in NumPy to preserve the original numerical behavior. Check any zero-depth cell after filtering. The command requires you to address that cell and rebuild matching inputs. With `--scale log`, supply previously normalized nonnegative log1p expression. The same three-cell detection rule applies to selected genes.

```sh
java -jar omicsmatic-0.4.1.jar optbinning pseudotime \
  --reference healthy-time.tsv --query disease-time.tsv --points 14 --out bins
java -jar omicsmatic-0.4.1.jar genes2genes align \
  --reference healthy.tsv --query disease.tsv --genes genes.tsv \
  --cells bins/cells.tsv --grid bins/grid.tsv --python /path/to/venv/bin/python --out comparison
```

**Choose the grid explicitly.** The study's initial OptBinning fits informed the point count. The notebook constructs its interpolation arrays with `optimal_binning=False` in the visualization helper. It passes those uniform arrays to the aligner with `optimal_binning=True`. This command verifies the uniform grid, then regenerates it using NumPy linspace for the provider. Use 14 points for the illustrated comparison. A later notebook cell changes the constructor to 13 while reusing the existing arrays. Here the constructor and arrays always use the same length. Do not substitute adaptive split positions for the grid.

## Read the outputs

The original serial aligner uses density weighting, a 0.1 window and transition parameters 0.99, 0.1 and 0.7. Its interpolation code sets the Torch seed to 1. Java checks that the five-state alignment traverses both grids.

* `alignments.tsv` gives each path, similarity as a fraction, optimal cost, and `l2fc` as log2 of the ratio of the reference and query means **on the input log-expression scale**. The similarity counts M, W and V states using the original percentage rounding. The `r046_selected` flag applies the illustrated similarity ≤ 0.5 and cost ≥ 30 rule. It is a screening flag with no inferential significance attached.
* `trends.tsv` reports cell density and the provider's fitted interpolation mean and standard deviation at each point. These are the parameters used to generate the simulated series.
* `aggregate.tsv` gives the deterministic consensus path from the provider's joint alignment landscape and the unrounded fraction of M, W and V states. M advances both trajectories. W and D advance the reference. V and I advance the query. D and I represent unmatched steps.
* Review `manifest.yaml`, `versions.tsv` and `provider.log`. Runtime and memory grow with the selected genes and grid size. The default timeout is 3,600 seconds. Override it with `--timeout SECONDS`.

**SKIP3** indicates a missing input, interpreter or compatible provider. Restore the indicated file or install the tested environment where permitted. **FAIL2** indicates invalid data, an unexpected provider result or failed execution. Read `WARNINGS.md`, correct the inputs or environment and retry in a fresh output directory. Checks on synthetic trajectories do not validate cohort selection, biological conclusions or downstream pathway enrichment.
