# scAutoQC for PanGIAtlas

`scautoqc classify` runs the [original sctk v0.1.1 QC functions](https://github.com/Teichlab/sctk/blob/0bd4b25317072d5b9bddaa03a00b2d57faaa8cee/sctk/_pipeline.py#L88-L378) on a prepared table of eight metrics. It follows the per-sample parameters in the [R046 analysis script](https://github.com/Teichlab/PanGIAtlas/blob/55e0f463eafb240c5b65f49c89c028c5de9b3287/scripts/pyscript/qc.py#L85-L148) and the [study's Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/). The article used fixed ten-component fits. Newer automatic selection by BIC can produce different classifications.

## Run

```sh
java -jar omicsmatic-0.4.1.jar scautoqc classify --input metrics.tsv \
  --python /path/to/venv/bin/python --out qc
```

Use a new output directory. The default timeout is 3,600 seconds across all samples. To extend it, supply `--timeout SECONDS`. Supply an absolute Python executable path. On Windows select the interpreter under `Scripts`.

**SKIP3** means restore the missing input or the required software before retrying. **FAIL2** means check the printed metric, provider or runtime error. Neither outcome admits classification tables. Inspect `analysis-status.json`, `WARNINGS.md` when present and the run manifest. Even with exit 0, inspect `sctk.log` for distribution bounds and upstream fallback messages.

## Prepare the UTF-8 tab-separated input

One row represents one droplet. Identifiers are case sensitive. The same barcode may recur in different samples. Keep each sample intact with at least ten rows. Supply finite measurements and unlogged counts. The command derives both log1p fields.

| Column | Measurement |
|---|---|
| sample, cell | Sample identifier and unique within-sample cell identifier |
| n_counts, n_genes | Positive post-correction total count and number of genes detected |
| percent_mito, percent_ribo, percent_hb | Percentage of counts assigned to each gene class |
| percent_top50 | Percentage of counts contributed by the top 50 genes in that droplet |
| percent_soup | 100 times one minus the ratio of corrected to raw counts |
| percent_spliced | 100 times spliced divided by the sum of spliced and unspliced counts |

Percentages must be in [0,100]. Check the gene definitions and upstream count matrices before using them. An input with constant or poorly sampled metrics can give unreliable fits. The CLI accepts prepared measurements and performs no raw matrix processing, ambient correction or CellTypist inference.

The upstream software clusters the eight metrics separately per sample at Leiden resolution 0.2. It then applies Gaussian-mixture gates to counts, genes, mitochondrial percentage and spliced percentage. Its search windows start at 1,000 counts and 100 genes, use mitochondrial limits of 20, 50 and 80 percent with lower bound 0.1, and use 50–97.5 percent spliced. These guide model fitting. The actual gates can differ. The upstream fallback can apply simpler thresholds when there are too few observations for a mixture or no initial passing cells.

## Interpret the results

* `cells.tsv` retains input order with QC cluster IDs, two UMAP coordinates, six cell and cluster indicators for the three settings and two tier columns. Each tier is the lowest passing mitochondrial setting. **100 means none passed.** Each cluster is evaluated within its sample. A cell and its cluster can disagree.
* `clusters.tsv` gives sizes, passing counts, fractions and decisions for each setting. Java independently checks every upstream cluster decision against the rule that at least half the cells pass. Cluster IDs and coordinates cannot be compared across samples.
* `runtime.tsv` records the actual software versions. No input cell is silently removed.

## Review failed droplets

[Supplementary Note 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC11578898.1/41586_2024_7571_MOESM1_ESM.pdf) re-examined failed droplets using CellTypist to find candidate neutrophils. Supply a table with one `sample`, `cell`, `celltypist` label per input droplet, including passed droplets. The command checks exact alignment by both identifiers and uses the selected cluster decision directly.

```sh
java -jar omicsmatic-0.4.1.jar scautoqc review --cells qc/cells.tsv \
  --labels labels.tsv --limit 20 --out inspected
```

Choose 20, 50 or 80 for the mitochondrial setting under review. The example uses 20. Inspect `failed.tsv` for individual assignments and `labels.tsv` for counts by CellTypist label. The review preserves the original QC decisions. It does not automatically reinstate cells, infer labels or reproduce any downstream biological selection.

## Installation and comparison

Where permitted, create a dedicated Python 3.10 virtual environment. Run the following with its interpreter. The study used sctk v0.1.1, which was available as a [GitHub tag](https://github.com/Teichlab/sctk/releases/tag/v0.1.1). The adapter requires the matching distribution version and SHA-256 of its `sctk/_pipeline.py` source, `7c69b914c92da02014a6208cc21a9baa53b8946f04362be7857933e6e5e065df`. Install these packages in an isolated analysis environment because modern environments may require different versions.

```sh
python -m pip install -r docs/literature/scautoqc/requirements.txt
python -m pip install --no-deps https://codeload.github.com/Teichlab/sctk/zip/0bd4b25317072d5b9bddaa03a00b2d57faaa8cee
```

The verified environment uses pandas 1.4.4 and Scanpy 1.9.1. The original cluster vote failed with pandas 1.5.3 (`KeyError: 1`), and newer Scanpy dropped an import required by this release. These compatibility checks keep the original implementation intact. The study did not pin every dependency to the versions used for the [synthetic comparison](literature/scautoqc/README.md).
