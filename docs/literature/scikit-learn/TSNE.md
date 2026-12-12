# scikit-learn t-SNE in OmicsMatic

`sklearn tsne` embeds rows of a dense numeric matrix in two dimensions. Java implements Euclidean Barnes–Hut t-SNE. You can run the original scikit-learn estimator with either Barnes–Hut or exact pairwise distances by supplying a Python interpreter containing the selected release. The older `cell-embed --method tsne` command continues to provide its own seeded exact optimizer for up to 2,000 observations.

## Running the human 4D nucleome comparison

Prepare a tab-separated file with `sample` in the first header cell, six feature names on the same line, and one distinctly labelled genomic region per row. Supply the unscaled measurements in the order RAD, LAF, TransAB, RG, SpD and ICP. Files with the `.gz` suffix are read as gzip. The public source and preparation script are listed in the [study record](P003-STUDY.md).

```text
java -jar omicsmatic.jar sklearn tsne --matrix HFFc6-features-cli.tsv --standardize zscore --perplexity 80 --iterations 300 --seed 123 --reference-version 1.7.1 --out hffc6-java
```

For a release-specific upstream fit, use the same arguments, add `--python /path/to/venv/bin/python`, and choose a fresh output directory. To compare the two published-default regimes, repeat with `--reference-version 1.1.3` and an interpreter with that release installed. Release 1.3.2 is also supported. The study specifies the seed, perplexity, iteration count and feature scaling. Its methods leave the scikit-learn release, learning rate and initialization unspecified. [Study methods](https://www.nature.com/articles/s41586-025-09890-3)

| Reference | Default initialization | Default learning rate | Native explicit PCA initialization |
| --- | --- | --- | --- |
| 1.1.3 | Random | 200 | Sample-oriented, unscaled |
| 1.3.2 | PCA | Greater of 50 and sample count divided by four times early exaggeration | Sample-oriented, rescaled |
| 1.7.1 | PCA | Same automatic rule | Feature-oriented, rescaled |

The default command selects 1.7.1 and seed 0. The native random initializer uses the scalar-seeded NumPy MT19937 Gaussian sequence. Native PCA uses full SVD and applies the selected release's orientation and scaling. The upstream estimator uses its randomized SVD implementation. For tied axes, differing floating-point arithmetic or higher-dimensional inputs, initial coordinates can differ. Use `--init` and `--learning-rate` to set explicit values. For z-scores the CLI uses the population standard deviation for each feature across all supplied rows. Leave standardization at `none` for an already scaled matrix.

The native fit uses exact sparse nearest neighbors, a two-dimensional quadtree approximation for distant forces, and the two-phase learning schedule. The original exact estimator allocates quadratic-size arrays. Select it with `--method exact --python /path/to/python` and use a sample size appropriate for the host's memory.

## Reading a fit

`embedding.tsv` preserves the input row labels. `fit.tsv` reports sample and feature counts, terminal KL divergence, the estimator's zero-based iteration index and effective learning rate. The reported loss is evaluated before the last coordinate update. See `manifest.yaml` for input digest, engine and parameter settings. An original fit additionally writes `runtime.json` with package versions. Set `--verbose 1` to save `progress.log`. The native log reports the terminal fit. The upstream log contains the original estimator's progress messages.

**Warnings and required actions**

- **SKIP3** means an input or exact upstream release is unavailable. Restore the matrix or supply a compatible interpreter with the indicated scikit-learn version. Retry in a fresh output directory.
- **FAIL2** identifies invalid data or settings. Check the named sample or feature, ensure all values are finite and sample IDs unique, and set perplexity below the number of samples. A PCA start requires at least two features and a varying column.
- A fit ending at iteration 250 may have no evaluated post-exaggeration KL loss. Increase the iteration cap before interpreting convergence. The 300-iteration paper comparison uses only 50 iterations after the ordinary exaggeration phase. Examine local neighborhoods and record parameter sensitivity when interpreting the output.
- Axes may rotate, reflect, or move between fits. Interpret neighbors and report the comparison release, seed and preprocessing.

## What the published figures show

Figure 4f compares TSS-containing regions of highly expressed HFFc6 genes in the genome-wide upper and lower quartiles of speckle association frequency (SAF). The panels label 2,275 and 659 genes, respectively, including 846 and 123 housekeeping genes. Extended Data Fig. 6m labels 6,097 highly expressed genes (1,707 housekeeping) and 6,084 lowly expressed genes (zero housekeeping), alongside a panel for gene-less regions. Several genes can map to a single 200-kb region. The paper displays densities and gives gene counts, without a coordinate table in those figure panels. [Figure 4 and Extended Data Fig. 6](https://www.nature.com/articles/s41586-025-09890-3)

## Results on the released HFFc6 data

Java and three independent upstream refits used all **15,453 distinct 200-kb regions**. The packaged upstream adapter reproduced every sample label, all 92,718 coordinate values, and the final KL divergence and iteration index for each matching release. All full fits reached iteration index 299. [Original-estimator comparisons](TSNE-ORIGINAL-P003.json)

| Scikit-learn reference | Native Java KL | Original KL | Java/original overlap of 30 nearest mapped neighbors | Java trustworthiness at 30 |
| --- | ---: | ---: | ---: | ---: |
| 1.1.3 | 2.674842 | 2.674846 | 99.26% | 0.9636 |
| 1.3.2 | 2.485402 | 2.485402 | 99.95% | 0.9709 |
| 1.7.1 | 2.485394 | 2.485396 | 99.81% | 0.9709 |

The neighborhood metrics use 512 prespecified random query regions. Each query is ranked against all other regions. Java recovered 29.0–32.7% of the exact 30 nearest neighbors from the original six-dimensional data. Trustworthiness weights newly introduced neighbors by their rank in that input space. These two measures describe different aspects of the projection. [Native comparisons and all neighborhood sizes](P003-NATIVE-COMPARISON.json)

The choice of defaults made a larger difference than the Java implementation. The original 1.1.3 and 1.7.1 fits shared 61.3% of their 30 nearest mapped neighbors. Input selection also mattered. Refitting Java 1.7.1 on only the 13,896 domain-labelled regions gave 60.4% overlap with the genome-wide fit, after both were restricted to the same regions for scoring. The published figure does not identify the original row order or mask. [Input preparation](P003-STUDY.md)

**Figure 4f gene counts could not be reproduced.** Using the reconstructed expression and genome-wide SAF thresholds yielded 3,866 high-SAF and 182 low-SAF genes, compared with 2,275 and 659 in print. Across the six full refits, 99.40–99.71% of the 30 nearest labelled loci for high-SAF genes shared their class. For low-SAF genes the range was 94.07–94.40%. Each query's own locus was excluded even when multiple genes occupied it. These percentages describe the reconstructed classes. The six input features include distance to the nearest speckle, which is related to the SAF label. A separate check of the authors' companion script recovered all four published Extended Data Fig. 7f housekeeping-gene group counts. [Gene-level comparison](P003-GENE-EMBEDDING.json) · [Eligibility, alternative thresholds and published counts](P003-STUDY-GENE-COMPARISON.json)

[Standalone CLI checks](P003-LOCAL.json) · [Original runtime and controls](TSNE-ORIGINAL.md) · [Public source data and checksums](P003-STUDY-REFERENCES.json) · [Native results archive verification](P003-NATIVE-ARCHIVE.json)
