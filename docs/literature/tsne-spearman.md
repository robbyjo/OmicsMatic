# Spearman t-SNE for expression profiles

Use `cell-embed --method tsne` to embed samples in two dimensions with native Java. The existing Euclidean default is unchanged. This command does not run ComBat. Supply corrected expression when the design calls for it.

## What R006 reports

[Stiff et al., Nature Genetics](https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/) describe their workflow in the [supplementary methods, page 8](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM1_ESM.pdf#page=8). They used batch-adjusted log2 CPM, accounting for the main driver lesion, and selected 400 variable genes with sex-specific genes excluded. They report Spearman distance, perplexity 10 and at most 1,000 iterations.

**Study reconstruction remains pending.** We could not verify their exact corrected expression table, ordered panel, exclusion IDs, distance conversion or optimizer settings. The raw median absolute deviation (MAD) option follows the variable-gene criterion in the [related Lasry et al. study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9986885/). Its exclusions are specific to that study. To compare against R006, obtain the corrected matrix, panel and settings from the authors. Check identifier versions and sample order.

## Run a public control

Download the [GSE216738 VOOM log2 CPM table](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216738/suppl/GSE216738_VOOM_LOG2_CPM_Abnormal-AML-50bp.txt.gz) into a directory called `reference`. Verify SHA-256 `23d512d588f2c96a7053ca086fad3e437d6380c5cef52445d91d1b93f8a70811`. Use a fresh output path for each run. This control uses 506 samples and all 58,395 gene rows without any additional batch correction or gene exclusions. Expect a warning about missing exclusions.

```sh
java -jar omicsmatic.jar cell-embed --method tsne --matrix reference/GSE216738_VOOM_LOG2_CPM_Abnormal-AML-50bp.txt.gz --gene-annotations gene_name,gene_biotype --metric spearman --top-mad 400 --perplexity 10 --iterations 1000 --seed 1 --out ranked --no-config
```

For an exact replay of the same selection, save the second column of `ranked/features.tsv`, including the header, as `genes.tsv`. The list controls feature order.

```sh
java -jar omicsmatic.jar cell-embed --method tsne --matrix reference/GSE216738_VOOM_LOG2_CPM_Abnormal-AML-50bp.txt.gz --gene-annotations gene_name,gene_biotype --metric spearman --gene-list genes.tsv --perplexity 10 --iterations 1000 --seed 1 --out replay --no-config
```

For a sensitivity analysis, apply chord distance with the same panel.

```sh
java -jar omicsmatic.jar cell-embed --method tsne --matrix reference/GSE216738_VOOM_LOG2_CPM_Abnormal-AML-50bp.txt.gz --gene-annotations gene_name,gene_biotype --metric spearman-chord --gene-list genes.tsv --perplexity 10 --iterations 1000 --seed 1 --out chord --no-config
```

## Inputs and interpretation

* Use a numeric table with `obs_id` in the first column for supplied observation vectors. This input has a 64 MiB limit. For gene selection, supply a plain or gzip-compressed TSV starting with `gene_id` and one column per sample. Declare any consecutive annotation columns immediately following `gene_id` by name in order. Every sample value must be finite, even on excluded rows.
* Choose `--gene-list FILE` for an exact panel or `--top-mad N` for the N largest unscaled median absolute deviations across samples. With MAD, optionally use `--exclude-genes FILE` before ranking. Both files need a single `gene_id` column. Matches are exact. Absent panel genes stop the run. Absent exclusions and cutoff ties produce warnings. Ties sort by ascending Java string order.
* Spearman correlation ρ uses average ranks within each sample across the selected features. The Gaussian kernel receives squared distance. For `spearman` this is (1 − ρ)². For `spearman-chord` it is 2(1 − ρ). These are explicit choices and can give different embeddings. The Java API accepts `Tsne.Metric` in `fit` and `jointProbabilities`.
* Use 3 to 2,000 samples and at most 10,000 selected features. Spearman limits the number of distinct sample pairs times features to 200 million. Euclidean uses N² times features. The exact optimizer has quadratic cost per iteration.
* Check `session.yaml`, `diagnostics.tsv` and any `WARNINGS.md` before using `results.tsv`. Gene selection adds `features.tsv` with index, ID and raw MAD. Coordinates depend on initialization and optimization. Verify stability across seeds and choices of distance before interpreting structure. P003 uses a separate scikit-learn workflow.

**If the analysis stops**, exit 3 indicates a missing input. Supply the named matrix and list files. For exit 2, inspect the warning and fix the options or data. Check for duplicate IDs, constant sample profiles, unattainable perplexity from tied distances or failure to improve KL. For invalid command flags inspect stderr. Retry in a new directory.

## Verify independently

From the repository root run the [comparison script](../../tools/literature/rank_tsne/verify.py) with Python 3.11 or later, a JDK 17 or later and base R. Java alone suffices for the analysis. If R is unavailable, skip this comparison and report the missing prerequisite.

```sh
python tools/literature/rank_tsne/verify.py --jar omicsmatic.jar --matrix reference/GSE216738_VOOM_LOG2_CPM_Abnormal-AML-50bp.txt.gz --out comparison.json
```

R recomputes the 400 genes and MAD values, then solves each sample's entropy equation with `uniroot`. It checks all 256,036 joint probabilities per metric against the Java API and recomputes final KL from the coordinates. The verifier requires the fixed-panel replay to match the original feature, diagnostic and coordinate tables byte for byte. Only aggregate measurements and file hashes go into the report.
