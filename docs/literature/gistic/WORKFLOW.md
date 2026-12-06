# GISTIC copy-number analysis

Use the executable OmicsMatic JAR with Java 21. Each command writes to a new directory and records the supplied inputs, SHA-256 checksums, status and output checksums in `manifest.yaml`. Native operations accept plain text or gzip-compressed inputs with a `.gz` extension.

## Inspect a GISTIC result

```shell
java -jar omicsmatic.jar gistic report --lesions all_lesions.conf_99.txt --amp-genes amp_genes.conf_99.txt --del-genes del_genes.conf_99.txt --scores scores.gistic --broad broad_significance_results.txt --genome-build hg19 --out breast-report
```

Supply any of the source tables. The report preserves the wide peak, peak and region coordinates, source marker indices, peak q-values and residual q-values. Lesion numbers refer to the original chromosome-ordered result. The amp/del gene files can number their columns differently. The reader joins their wide boundaries and retains nearest genes, which the original enclosed in brackets, as a separate relationship. With only gene files, peak IDs refer to the source gene columns.

`sample-values.tsv` retains every source call together with its sample, section and threshold legend. `cohort-summary.tsv` gives per-peak denominators, missing counts, nonzero fractions and magnitudes separately for thresholded, actual and broad calls. Low (1) and high (2) counts apply to the thresholded section. The unrounded signed values in the actual section use the scale supplied by the upstream file. `thresholded-matrix.tsv` retains the sample columns for downstream analyses. In the arm report, the default criterion is strictly q < 0.25. Set `--q-cutoff` to change it. Counts in `arm-summary.tsv` include the individual gain and loss totals, their overlap, and the number of distinct significant arms.

The breast cancer authors released a separate, partial matrix. Its high-amplification total was calculated across their wider cohort. To read this extract, use `gistic report --threshold-matrix df_gistic.tsv --out breast-subset`. The output preserves each original total alongside the number of visible samples and high calls in that row. [Breast cancer authors’ example](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Example_data/df_gistic.tsv)

## Compare cohorts and draw scores

```shell
java -jar omicsmatic.jar gistic compare --reference breast-report --observed second-report --scope wide --out peak-comparison
java -jar omicsmatic.jar gistic plot --scores scores.gistic --out genomic-scores
java -jar omicsmatic.jar gistic plot --scores lymphoma-figure-3b.tsv --plot-q 0.01 --max-neg-log10-q 8 --out lymphoma-scores
```

For each direction and chromosome, comparison reports **every** overlap using 1-based closed intervals. Select `wide`, `peak` or `region`. Intersection and union lengths, Jaccard and both reciprocal fractions are included. A single-base intersection counts as one base. Q-value differences are observed minus reference. Gene counts use contained genes in the original wide peaks. A blank indicates missing gene information. Unmatched peaks and shared genes have their own tables. Supply the assembly identifier when creating each report. A mismatch blocks comparison and a missing assembly generates a warning.

The SVG plots reported G-scores and −log₁₀(q), with gains above zero and losses below. The source table retains original magnitudes. Original interval scores use concatenated observed chromosome extents. The lymphoma Figure 3 source also supplies cumulative genome positions, chromosome lengths and labeled gene positions. The renderer uses those published coordinates and preserves the source annotations. Its default q reference line is 0.01. Use `--max-neg-log10-q` to match a figure’s printed axis. A warning identifies clipped values. [Lymphoma study](https://doi.org/10.1038/s41588-023-01561-1)

## Calculate marker frequencies from segments

```shell
java -jar omicsmatic.jar gistic marker-profile --segments segments.tsv --markers markers.tsv --unit copy-change --amp-threshold 0.1 --del-threshold 0.1 --denominator covered --out marker-counts
```

Provide six tab-separated SEG columns (sample, chromosome, start, end, number of markers, segment value) and three marker columns (marker ID, chromosome, position). Standard headers are optional. Segment boundaries are inclusive. A sample may have adjacent disjoint segments and gaps. Overlapping segments for one sample on one chromosome are ambiguous and produce an error. Distinct marker rows at an identical position are retained in input order.

Specify `copy-change` for absolute copies minus two, or `log2` for log₂ copy ratio. Values and thresholds must already use the same scale. Select the same upstream centering, transformation, cap and filtered marker set when matching a published analysis. A gain requires a value strictly above the amplification threshold. A loss requires a value strictly below the negative deletion threshold. The means use event magnitudes among altered samples of the respective direction. Frequencies divide counts by samples covering that base by default. Use `--denominator cohort` for the total number of distinct samples present in the SEG input. Coverage is still reported for every row. An empty field denotes an undefined mean or frequency. Multiplying frequency by mean amplitude does not reconstruct the original G-score.

## Fit a model with a registered GISTIC installation

```shell
java -jar omicsmatic.jar gistic run --executable /opt/GISTIC/gistic2 --segments input.seg --refgene hg19.mat --markers markers.tsv --confidence 0.99 --broad-analysis true --gene-gistic true --out fitted-model
```

This adapter accepts a registered local installation via `--executable` or `GISTIC_EXECUTABLE`. The original executable performs event deconstruction, significance estimation, peak discovery and confidence-boundary estimation. Use the release, reference gene model, marker set and parameters specified for your study. `--mcr-root` configures the matching Linux MATLAB runtime for a direct compiled binary. Inspect `gistic --help` for supported study options. The package preserves the original command, logs, exit code and original result tables. The available independent validation covers the native operations and the adapter interface. Fitting with the registered historical binary remains pending. [Broad documentation](https://broadinstitute.github.io/gistic2/) · [GISTIC2 methods](https://doi.org/10.1186/gb-2011-12-4-r41)

The lymphoma authors’ script specifies hg38 with miRNA annotation, gain and loss thresholds of 0.4, q < 0.01 and confidence 0.99. To pass its switches to the registered binary, supply `--remove-x true --gene-gistic true --save-gene true --save-data false --save-seg false --amp-threshold 0.4 --del-threshold 0.4 --q-cutoff 0.01 --confidence 0.99`. The authors released separate original results for nine follicular lymphoma profiles and eight double-hit lymphoma profiles. [Authors’ GISTIC inputs and results](https://github.com/ForceField17/WatchDHL/tree/0c2acf16705d189007f140e2b210c2b900994892/CNV_calling/CNVkit/GISTIC)

**SKIP3 — required input or original runtime unavailable.** Read `WARNINGS.md`, supply the identified file or your registered executable and matching MATLAB runtime, then rerun in a new directory. The native operations above work directly with deposited results.

**FAIL2 — invalid input, incompatible assembly, or an upstream failure.** Check the message in `WARNINGS.md` or stderr. For upstream execution, inspect both GISTIC logs, correct the input, platform or parameter and choose a new output directory. An existing output directory is protected.
