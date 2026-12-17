# SCimilarity expression embedding and integration benchmarks

**Check the checkpoint, gene space and metric choices before interpreting results.** [R027](https://pmc.ncbi.nlm.nih.gov/articles/PMC11864978/) compared SCimilarity with Harmony, Scanorama, scVI and scArches across human test studies. The article gives no exact SCimilarity version for this comparison. The Java encoder targets the [0.3.0 release](https://github.com/Genentech/scimilarity/tree/349544ff606d3ae293c76283fb83245cf6539d0a), published 19 November 2024. The benchmark compares embeddings on the same labeled cells, with an independent cluster assignment for each method.

**If an analysis stops**, read `WARNINGS.md` and `analysis-status.json`. SKIP3 means restore the indicated input or model, then retry with a fresh output directory. If installation or model access is unavailable, skip embedding. Benchmarking can still use prepared coordinates. FAIL2 means fix the input, conversion or metric settings before rerunning. Existing output directories are protected.

## One-time checkpoint conversion

Use a trusted local 0.3.0-compatible checkpoint. The [authors’ model archive](https://zenodo.org/records/10685499) is about 30 GB and includes reference data beyond the encoder. Check the source, checksum and terms before use. The conversion only needs `encoder.ckpt` and `gene_order.tsv` in one directory. Keep the files from the same model together. Use a maintained PyTorch and NumPy in a private Python environment. The [converter](scimilarity/verify.py) loads tensor weights on CPU, checks dimensions and writes a new binary. Never enable arbitrary pickle loading for an untrusted checkpoint.

```sh
python docs/literature/scimilarity/verify.py --export model_v1.1 --out encoder.bin
```

The binary contains the gene order and float32 parameters of the [non-residual Encoder](https://github.com/Genentech/scimilarity/blob/349544ff606d3ae293c76283fb83245cf6539d0a/src/scimilarity/nn_models.py). The `SCIE030` marker and zero byte precede big-endian 32-bit gene and layer counts, UTF-8 gene names with 16-bit byte lengths, then each layer's output width, row-major matrix and bias. Hidden layers add batch normalization weight, bias, running mean, running variance and one PReLU slope. Record the converter's SHA-256 and check it against the embedding manifest.

## Native Java inference

```sh
java -jar omicsmatic-<version>.jar scimilarity embed --counts counts.tsv --model encoder.bin --out embedded
```

Provide tab-separated integer UMI counts, one row per human cell. Name the first column `cell` and the remaining columns with exact gene symbols. Cell IDs and gene symbols must each be unique. To match [align_dataset and lognorm_counts](https://github.com/Genentech/scimilarity/blob/349544ff606d3ae293c76283fb83245cf6539d0a/src/scimilarity/utils.py), the command removes extra genes, fills absent genes with zeros and normalizes each aligned library to 10,000 counts before applying natural log1p. It orders genes explicitly by the model file. The overlap threshold is 5,000 symbols by default. Lowering `--min-overlap` requires independent justification. Invalid or nonfinite raw counts are rejected.

The Java encoder uses inference-mode batch normalization with epsilon 1e-5, PReLU, and L2 normalization with a 1e-12 norm floor. It accumulates with double precision and processes cells in input order. `embedding.tsv` contains coordinates. `cells.tsv` gives aligned and ignored counts and pre-normalization latent norm. A zero aligned library still passes through the encoder as a zero input. Remove uninformative cells before analysis. Keep the same cells and gene identifiers across methods.

## Native integration metrics

```sh
java -jar omicsmatic-<version>.jar scimilarity benchmark --embedding embedded/embedding.tsv --labels labels.tsv --ontology edges.tsv --distance cosine --between printed --out benchmark
```

* Coordinates need a unique `cell` followed by finite numeric columns. The command accepts other methods’ coordinates in the same layout. For cosine distance, all rows must have nonzero norm.
* Supply one row per embedded cell with `cell`, `study`, `type` and `cluster` in labels.tsv. Use author annotations for type. Obtain cluster labels separately from the corresponding embedding with consistent clustering settings. The command matches by ID and rejects duplicate, missing and extra cells.
* Supply `child` and `parent` in edges.tsv. Use matching Cell Ontology identifiers with a reviewed hierarchy, including intermediate terms. Multiple parents are allowed. Cycles are rejected. A header-only file treats types as unrelated.

The paper’s equations 12 and 13 group a type with its descendants and exclude ancestors from competing types. For each cell the command averages distances to other members of its group and takes the minimum competing group distance. The signed silhouette is (nearest minus within) divided by the larger distance. Coincident groups with both distances zero contribute zero. The article prints a denominator of group size minus one for competing groups, while the prose describes a mean. Choose `--between printed` to follow that equation, or `--between mean` to divide by the full competing group size. The printed option omits singleton competitors. The article does not fix every implementation choice for the metrics. Record which option and distance were used.

`silhouettes.tsv` gives the within-group and nearest distances, cell type and ordinary study silhouettes. Rows with no peers or no eligible competing group have undefined widths. `benchmark.tsv` reports each mean over finite widths with the corresponding cell count. Inspect exclusions before comparing means. Higher cell type ASW indicates greater cell type coherence. Study ASW, adjusted Rand index and arithmetic-normalized mutual information quantify batch separation or study association with clusters. Interpret these alongside cell composition and negative controls.

Cosine distance uses group sums of unit vectors without allocating a cell-by-cell matrix. The Euclidean option computes exact pairwise distances with quadratic time. Either option requires the embedding to fit in memory. Training, clustering, graph connectivity, atlas search and label transfer lie outside these commands.

## Independent checks

The [verifier](scimilarity/verify.py) checks the pinned hashes of `nn_models.py`, [cell_embedding.py](https://github.com/Genentech/scimilarity/blob/349544ff606d3ae293c76283fb83245cf6539d0a/src/scimilarity/cell_embedding.py) and `utils.py`. Put these three files from the linked release in one directory. Verification used Python 3.11.8 with CPU PyTorch 2.5.1, NumPy 1.26.4, SciPy 1.13.1, pandas 2.2.3, anndata 0.10.9, Scanpy 1.10.3, zarr 2.18.4, numcodecs 0.15.1 and scikit-learn 1.5.2. The test creates its own deterministic checkpoint locally.

```sh
python docs/literature/scimilarity/verify.py --source pinned-source --jar omicsmatic-<version>.jar --out comparison.json
```

The native encoder matched all 864 coordinates from the original Python workflow within 2.3e-7 on 72 synthetic cells with 5,003 overlapping genes out of 5,031. The benchmark compares against scikit-learn and a separate pairwise implementation of the ontology equations for both distances and denominators. Across all four runs, 12 root-type cells lacked an eligible competitor and remained undefined. Defined per-cell widths agreed within 1.3e-15. These checks do not evaluate the pretrained atlas or reproduce the 15-study rankings.
